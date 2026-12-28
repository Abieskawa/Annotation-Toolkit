#!/usr/bin/env python3
"""
STAR ⟩ StringTie versatile RNA seq pipeline

Outputs (you may request any combination):
  --transcript-fpkm    per-sample transcript FPKM values
  --gene-fpkm          per-sample gene FPKM values
  --gene-tpm           per-sample gene TPM values
  --transcript-counts  transcript count matrix via prepDE.py per sample
  --gene-counts        gene count matrix via prepDE.py per sample
  --map-only           perform mapping and filtering only; skip StringTie and prepDE
  --merge-expression   merge and process per-mode tables into a single expression table (FPKM/TPM/counts)
Each output mode writes into its own directory under --out-dir; per-sample count matrices are placed at --out-dir.
"""
import argparse, subprocess, glob, os, sys, math, re, resource
import csv, gzip, shlex, tempfile
from lncRNA_filter_evaluate import merge_count_matrices

# ---------- helpers ----------

def compute_genomeSAindex_nbases(fasta):
    total = 0
    with open(fasta) as fh:
        for ln in fh:
            if ln.startswith('>'): continue
            total += len(ln.strip())
    val = int(math.log2(total) / 2 - 1)
    return val if val < 14 else 14


def run(cmd, *, cwd=None, use_shell=False, **kw):
    if use_shell:
        print(cmd, flush=True)
        subprocess.run('set -eo pipefail; ' + cmd, shell=True, check=True, cwd=cwd,
                       executable='/bin/bash', **kw)
    else:
        print(' '.join(cmd), flush=True)
        subprocess.run(cmd, check=True, cwd=cwd, **kw)


def run_version(cmd):
    print('#', ' '.join(cmd), flush=True)
    subprocess.run(cmd, check=False)


def read_length_table(path):
    """Accept sample/mean_read_length TSV or the whole-library seqkit summary."""
    lengths = {}
    with open(path) as fh:
        reader = csv.DictReader(fh, delimiter='\t')
        for row in reader:
            sample = row['sample']
            mean = float(row.get('mean_read_length') or row.get('avg_len', 'nan'))
            if sample in lengths or not math.isfinite(mean) or mean < 1:
                raise ValueError(f'Invalid or duplicate read length for {sample} in {path}')
            if 'pair_check' in row and row['pair_check'] != 'OK':
                raise ValueError(f'Unverified read pairing for {sample} in {path}')
            lengths[sample] = mean
    return lengths


def mean_read_length(paths):
    """Measure every input record; never use a prefix sample of the library."""
    reads = bases = 0
    for path in paths:
        opener = gzip.open if path.endswith('.gz') else open
        with opener(path, 'rt') as fh:
            first = fh.readline()
            if first.startswith('>'):
                reads += 1
                for line in fh:
                    if line.startswith('>'):
                        reads += 1
                    else:
                        bases += len(line.strip())
            elif first.startswith('@'):
                while first:
                    sequence, plus, quality = fh.readline().strip(), fh.readline(), fh.readline().strip()
                    if not first.startswith('@') or not plus.startswith('+') or len(sequence) != len(quality) or not sequence:
                        raise ValueError(f'Malformed four-line FASTQ record in {path}')
                    reads += 1
                    bases += len(sequence)
                    first = fh.readline()
            else:
                raise ValueError(f'Empty or unrecognized FASTA/FASTQ: {path}')
    if not reads or bases < reads:
        raise ValueError('Cannot measure read length from empty reads')
    return bases / reads


def run_prepde(samples, stringtie_dir, lengths, mode_dirs, out_dir):
    """Run unchanged prepDE separately per length, then merge its count estimates."""
    prepde = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'prepDE.py')
    matrices = {'gene_counts': [], 'transcript_counts': []}
    guide = None
    with tempfile.TemporaryDirectory(prefix='prepDE_', dir=out_dir) as temp:
        with open(os.path.join(temp, 'read_lengths.tsv'), 'w') as provenance:
            provenance.write('sample\tmean_read_length\tprepDE_length\tgtf\n')
            for i, sample in enumerate(samples):
                gtf = os.path.abspath(os.path.join(stringtie_dir, sample, 'stringtie.gtf'))
                with open(gtf) as fh:
                    command = shlex.split(fh.readline().lstrip('# '))
                if '-e' not in command or '-G' not in command:
                    raise ValueError(f'StringTie GTF must have been generated with -e -G: {gtf}')
                current_guide = command[command.index('-G') + 1]
                if guide is not None and guide != current_guide:
                    raise ValueError('Cannot combine StringTie GTFs generated with different -G guides')
                guide = current_guide
                length = int(math.floor(lengths[sample] + 0.5))
                provenance.write(f'{sample}\t{lengths[sample]}\t{length}\t{gtf}\n')
                mapping = os.path.join(temp, f'{i}.txt')
                with open(mapping, 'w') as fh:
                    fh.write(f'{sample}\t{gtf}\n')
                gene, transcript = [os.path.join(temp, f'{i}.{kind}.csv') for kind in ('gene', 'transcript')]
                run([sys.executable, '-W', 'ignore::SyntaxWarning', prepde, '-i', mapping,
                     '-l', str(length), '-g', gene, '-t', transcript])
                matrices['gene_counts'].append(gene)
                matrices['transcript_counts'].append(transcript)
        # Complete all calls/merges before replacing any requested matrix.
        for kind in mode_dirs.keys() & matrices.keys():
            merge_count_matrices(matrices[kind], os.path.join(temp, kind + '.csv'))
        for kind in mode_dirs.keys() & matrices.keys():
            stem = 'gene' if kind == 'gene_counts' else 'transcript'
            target = os.path.join(mode_dirs[kind], stem + '_count_matrix.csv')
            os.replace(os.path.join(temp, kind + '.csv'), target)
        os.replace(os.path.join(temp, 'read_lengths.tsv'), os.path.join(out_dir, 'prepDE_read_lengths.tsv'))

# ---------- main ----------

def main():
    ap = argparse.ArgumentParser(description='STAR → StringTie multi-mode pipeline')
    ap.add_argument('--reads-dir', required=True)
    ap.add_argument('--genome-fasta', required=True)
    ap.add_argument('--annotation', required=True,
                    help='GTF annotation file (GFF input is deprecated)')
    ap.add_argument('--out-dir', required=True)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--map-only', action='store_true',
                    help='Only perform mapping and filtering; skip StringTie and prepDE')
    ap.add_argument('--transcript-fpkm',   action='store_true')
    ap.add_argument('--gene-fpkm',         action='store_true')
    ap.add_argument('--gene-tpm',          action='store_true')
    ap.add_argument('--transcript-counts', action='store_true')
    ap.add_argument('--gene-counts',       action='store_true')
    ap.add_argument('--merge-expression',  action='store_true')

    # Minimal additions for Iso-Seq counting
    ap.add_argument('--mode', choices=['short-read-RNA', 'isoseq'], required=True,
                    help='Sequencing mode: short-read-RNA (STAR + samtools -f 2) or isoseq (minimap2 + StringTie -L, no -f 2 filter)')

    ap.add_argument('--lowthroughput', action='store_true',
                    help='Relax StringTie expression thresholds for low-depth samples: -f 0.01 -c 1. Does not change mode-specific options such as -L or -g.')

    ap.add_argument('--prepde-read-len', type=int, default=None,
                    help='Explicit common short-read mean length; use per-sample lengths for Iso-Seq.')
    ap.add_argument('--prepde-read-lengths', default=None,
                    help='TSV with sample/mean_read_length (or sample/avg_len), or auto to measure all input reads. '
                         'Means are rounded to the nearest integer for unchanged prepDE -l.')
    ap.add_argument('--counts-only', action='store_true',
                    help='Recount existing stringtie/<sample>/stringtie.gtf; do not align or run StringTie.')
    ap.add_argument('--sample-names', nargs='+', default=None,
                    help='Only process files whose derived sample name is in this list. '
                         'Default: all files found in --reads-dir.')

    args = ap.parse_args()
    counting = args.transcript_counts or args.gene_counts
    if args.counts_only and (args.map_only or not counting):
        ap.error('--counts-only requires a count output and cannot use --map-only')
    if args.counts_only and (args.transcript_fpkm or args.gene_fpkm or args.gene_tpm):
        ap.error('--counts-only supports count outputs only')
    if counting and not args.map_only:
        if bool(args.prepde_read_lengths) == (args.prepde_read_len is not None):
            ap.error('Count estimates require exactly one of --prepde-read-lengths or --prepde-read-len')
        if args.prepde_read_len is not None and (args.mode == 'isoseq' or args.prepde_read_len < 1):
            ap.error('Iso-Seq requires per-sample --prepde-read-lengths; lengths must be positive')
    lengths = read_length_table(args.prepde_read_lengths) if args.prepde_read_lengths not in (None, 'auto') else {}
    if lengths and args.sample_names and set(args.sample_names) - lengths.keys():
        ap.error('Read-length table is missing requested samples')

    # STAR BAM sort creates (threads × outBAMsortingBinsN) temp files simultaneously.
    # With 128 threads the default 50 bins = 6400 files, exceeding the typical 1024 fd limit.
    try:
        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        target = 65536
        resource.setrlimit(resource.RLIMIT_NOFILE, (min(target, hard), hard))
    except Exception as exc:
        print(f"Warning: could not raise open-file limit: {exc}", flush=True)

    print('Command invoked:', ' '.join(sys.argv), flush=True)

    if args.annotation.lower().endswith(('.gff', '.gff3')):
        sys.exit('Error: GFF input is not suggested to run STAR/StringTie counting here; please provide a GTF (*.gtf) file.')

    if not args.map_only and not any([args.transcript_fpkm, args.gene_fpkm,
                                      args.gene_tpm, args.transcript_counts,
                                      args.gene_counts]):
        sys.exit('Error: select at least one output mode or use --map-only')

    align_dir     = os.path.join(args.out_dir, 'alignments'); os.makedirs(align_dir, exist_ok=True)
    stringtie_dir = os.path.join(args.out_dir, 'stringtie'); os.makedirs(stringtie_dir, exist_ok=True)

    mode_dirs = {}
    if args.transcript_fpkm:   mode_dirs['transcript_fpkm']   = os.path.join(args.out_dir, 'transcript_fpkm')
    if args.transcript_counts: mode_dirs['transcript_counts'] = os.path.join(args.out_dir, 'transcript_counts')
    if args.gene_fpkm:         mode_dirs['gene_fpkm']         = os.path.join(args.out_dir, 'gene_fpkm')
    if args.gene_tpm:          mode_dirs['gene_tpm']          = os.path.join(args.out_dir, 'gene_tpm')
    if args.gene_counts:       mode_dirs['gene_counts']       = os.path.join(args.out_dir, 'gene_counts')
    for d in mode_dirs.values(): os.makedirs(d, exist_ok=True)

    tools = [['stringtie','--version'], ['samtools','--version'], ['sort','--version']]
    if args.mode == 'isoseq':
        tools.append(['minimap2','--version'])
    else:
        tools.append(['STAR','--version'])

    for tool in ([] if args.counts_only else tools):
        run_version(tool)
    print(flush=True)

    if args.mode != 'isoseq' and not args.counts_only:
        star_index = os.path.join(args.out_dir, 'STAR_index')
        idx_file   = os.path.join(star_index, 'SAindex')
        if not os.path.exists(idx_file):
            cmd = [
                'STAR','--runMode','genomeGenerate',
                '--genomeFastaFiles', args.genome_fasta,
                '--genomeSAindexNbases', str(compute_genomeSAindex_nbases(args.genome_fasta)),
                '--runThreadN', str(args.threads),
                '--genomeDir', star_index,
                '--sjdbGTFfile', args.annotation
            ]
            print('Building STAR index with command:', ' '.join(cmd), flush=True)
            os.makedirs(star_index, exist_ok=True)
            run(cmd)
        else:
            print("STAR index exists, skipping build", flush=True)

    # process each sample
    if args.mode == 'isoseq':
        patterns = [
            '*.fastq', '*.fastq.gz',
            '*.fq', '*.fq.gz',
            '*.fasta', '*.fasta.gz',
            '*.fa', '*.fa.gz'
        ]
        r1_files = []
        for pat in patterns:
            r1_files.extend(glob.glob(os.path.join(args.reads_dir, pat)))
        r1_files = sorted(set(r1_files))
    else:
        # short-read mode: support both .fastq* and .fq* extensions
        fastq1 = glob.glob(os.path.join(args.reads_dir, '*1.cleaned.fastq*'))
        fq1    = glob.glob(os.path.join(args.reads_dir, '*1.cleaned.fq*'))
        r1_files = sorted(set(fastq1 + fq1))

    samples = []
    sample_filter = set(args.sample_names) if args.sample_names else None

    for r1 in r1_files:
        base = os.path.basename(r1)

        if args.mode == 'isoseq':
            sample = re.sub(r'(\.lordec\.corrected)?(\.polished)?(\.hq)?\.(fastq|fq|fasta|fa)(\.gz)?$', '', base)
            sample = sample.replace('-', '_')
            r2 = None
            paired = False
        else:
            m = re.match(r'^(?P<sample>.+?)(?P<mate>_R1|_1)\.cleaned\.(?P<ext>f(?:ast)?q(?:\.gz)?)$', base)
            if not m:
                print(f"Skipping unrecognized FASTQ name: {base}", flush=True)
                continue
            sample = m.group('sample').replace('-', '_')  # avoid prepDE mis-parsing -G in sample IDs
            r2 = os.path.join(args.reads_dir, f"{m.group('sample')}{m.group('mate').replace('1','2')}.cleaned.{m.group('ext')}")
            paired = os.path.exists(r2)
            if not paired:
                print(f"Single-end sample for {sample}, no R2 found: {r2}", flush=True)

        if sample_filter and sample not in sample_filter:
            print(f"Skipping {sample}: not in --sample-names list", flush=True)
            continue

        if sample in samples:
            ap.error(f'Duplicate sample name after filename normalization: {sample}')
        samples.append(sample)
        if counting and not args.map_only:
            if args.prepde_read_lengths == 'auto':
                lengths[sample] = mean_read_length([r1, r2] if paired else [r1])
            elif args.prepde_read_len is not None:
                lengths[sample] = args.prepde_read_len
            elif sample not in lengths:
                ap.error(f'Read-length table is missing {sample}')
        if args.counts_only:
            continue

        # Use an underscore suffix to avoid STAR's ._STARpass1 naming that confuses MultiQC.
        pref = os.path.join(align_dir, sample + '_')

        if args.mode == 'isoseq':
            bam = pref + 'minimap2.sorted.bam'

            if not os.path.exists(bam):
                mm2_cmd = (
                    f"minimap2 -ax splice:hq -uf -t {args.threads} "
                    f"{args.genome_fasta} {r1} | "
                    f"samtools sort -@ {args.threads} -l 9 -o {bam} -"
                )
                print(f"Running minimap2 Iso-Seq alignment for {sample} with command:", mm2_cmd, flush=True)
                run(mm2_cmd, use_shell=True)
                run(['samtools', 'index', '-@', str(args.threads), bam])
            else:
                print(f"Skipping minimap2 for {sample}, BAM exists", flush=True)

            # Important: do not use samtools -f 2 for Iso-Seq / long-read data
            bam_flag2 = bam

        else:
            bam  = pref + 'Aligned.sortedByCoord.out.bam'

            if not os.path.exists(bam):
                cmd = [
                    'STAR','--runMode','alignReads','--twopassMode','Basic',
                    '--runThreadN', str(args.threads),
                    '--genomeDir', star_index,
                    '--outBAMcompression', '9',
                    '--outSAMtype','BAM','SortedByCoordinate',
                    '--quantMode','TranscriptomeSAM','GeneCounts',
                    '--outFileNamePrefix', pref,
                    '--outSAMstrandField','intronMotif'
                ]
                if paired:
                    cmd += ['--readFilesIn', r1, r2]
                else:
                    cmd += ['--readFilesIn', r1]

                if r1.endswith('.gz'):
                    cmd += ['--readFilesCommand','zcat']
                print(f"Running STAR alignment for {sample} with command:", ' '.join(cmd), flush=True)
                run(cmd)
            else:
                print(f"Skipping STAR for {sample}, BAM exists", flush=True)

            bam_flag2 = pref + 'flag2.bam'
            samtools_cmd = ['samtools','view','-O', 'BAM,level=9','-f','2','-@', str(args.threads), bam, '-o', bam_flag2]
            print('Filtering BAM with command:', ' '.join(samtools_cmd), flush=True)
            run(samtools_cmd)

        if args.map_only:
            continue

        # run StringTie
        raw_dir = os.path.join(stringtie_dir, sample); os.makedirs(raw_dir, exist_ok=True)

        cmd = ['stringtie', bam_flag2]


        if args.mode == 'isoseq':
            cmd += ['-L']
        else:
            cmd += ['-g', '50']

        if args.lowthroughput:
            cmd += ['-f', '0.01', '-c', '1']
        else:
            cmd += ['-f', '0.15', '-c', '2']
        

        cmd += [
            '-G', args.annotation,
            '-o', os.path.join(raw_dir,'stringtie.gtf'),
            '-p', str(args.threads), '-e', '-l', sample,
            '-b', raw_dir, '-m','200','-a','10',
            '-j','1','-M','0.95',
            '-A', os.path.join(raw_dir,'abundance.tab')
        ]


        run(cmd)

        if args.transcript_fpkm:
            src = os.path.join(raw_dir,'t_data.ctab')
            out = os.path.join(mode_dirs['transcript_fpkm'], sample + '.transcript_fpkm.tab')
            run(f"sort -k6,6 {src} | cut -f6,12 > {out}", use_shell=True)
        if args.gene_fpkm:
            src = os.path.join(raw_dir,'abundance.tab')
            out = os.path.join(mode_dirs['gene_fpkm'], sample + '.gene_fpkm.tab')
            run(f"sort -k1,1 {src} | cut -f1,8 > {out}", use_shell=True)
        if args.gene_tpm:
            src = os.path.join(raw_dir,'abundance.tab')
            out = os.path.join(mode_dirs['gene_tpm'], sample + '.gene_tpm.tab')
            run(f"sort -k1,1 {src} | cut -f1,9 > {out}", use_shell=True)

    # generate count matrices
    if counting and not args.map_only:
        if not samples or (sample_filter and set(samples) != sample_filter):
            ap.error('Missing requested read samples; refusing an incomplete count matrix')
        mapping_file = os.path.join(args.out_dir, 'prepDE_input.txt')
        with open(mapping_file, 'w') as fh:
            for sample in samples:
                gtf_file = os.path.abspath(os.path.join(stringtie_dir, sample, 'stringtie.gtf'))
                fh.write(f"{sample}\t{gtf_file}\n")
                print('Mapping entry:', sample, '->', gtf_file, flush=True)

        try:
            run_prepde(samples, stringtie_dir, lengths, mode_dirs, args.out_dir)
            print("Successfully generated coverage-derived count estimates (not observed supporting reads)", flush=True)

            # create sorted copies
            if args.gene_counts:
                gene_matrix = os.path.join(mode_dirs['gene_counts'], 'gene_count_matrix.csv')
                sorted_gene_counts = os.path.join(mode_dirs['gene_counts'], 'gene_count_matrix.sorted.csv')
                run(f"head -n1 {gene_matrix} > {sorted_gene_counts}; tail -n+2 {gene_matrix} | sort -t, -k1,1 >> {sorted_gene_counts}", use_shell=True)
            if args.transcript_counts:
                trans_matrix = os.path.join(mode_dirs['transcript_counts'], 'transcript_count_matrix.csv')
                sorted_trans_counts = os.path.join(mode_dirs['transcript_counts'], 'transcript_count_matrix.sorted.csv')
                run(f"head -n1 {trans_matrix} > {sorted_trans_counts}; tail -n+2 {trans_matrix} | sort -t, -k1,1 >> {sorted_trans_counts}", use_shell=True)

        except subprocess.CalledProcessError as e:
            sys.exit(e.returncode)

    # merge per-option outputs into tables
    if args.merge_expression:
        # transcript FPKM
        if args.transcript_fpkm:
            suffix = '.t.fpkm'
            ids, expr = [], {}
            for sample in samples:
                fn = os.path.join(mode_dirs['transcript_fpkm'], f"{sample}.transcript_fpkm.tab")
                if os.path.exists(fn):
                    with open(fn) as fh:
                        first = fh.readline()
                        fields = first.strip().split('\t')
                        is_data = False
                        for v in fields[1:]:
                            try:
                                float(v)
                                is_data = True
                                break
                            except ValueError:
                                pass
                        lines = [first] + fh.readlines() if is_data else fh.readlines()
                    for ln in lines:
                        id_, v = ln.strip().split('\t')
                        expr.setdefault(id_, {})[sample+suffix] = v
                        if id_ not in ids: ids.append(id_)
            out = os.path.join(args.out_dir, 'transcript_fpkm.table')
            with open(out, 'w') as fh:
                fh.write('ID\t' + '\t'.join([s+suffix for s in samples]) + '\n')
                for id_ in sorted(ids):
                    fh.write(id_ + '\t' + '\t'.join(expr[id_].get(s+suffix, '.') for s in samples) + '\n')

        # gene FPKM
        if args.gene_fpkm:
            suffix = '.g.fpkm'
            ids, expr = [], {}
            for sample in samples:
                fn = os.path.join(mode_dirs['gene_fpkm'], f"{sample}.gene_fpkm.tab")
                if os.path.exists(fn):
                    with open(fn) as fh:
                        first = fh.readline()
                        fields = first.strip().split('\t')
                        is_data = False
                        for v in fields[1:]:
                            try:
                                float(v)
                                is_data = True
                                break
                            except ValueError:
                                pass
                        lines = [first] + fh.readlines() if is_data else fh.readlines()
                    for ln in lines:
                        id_, v = ln.strip().split('\t')
                        expr.setdefault(id_, {})[sample+suffix] = v
                        if id_ not in ids: ids.append(id_)
            out = os.path.join(args.out_dir, 'gene_fpkm.table')
            with open(out, 'w') as fh:
                fh.write('ID\t' + '\t'.join([s+suffix for s in samples]) + '\n')
                for id_ in sorted(ids):
                    fh.write(id_ + '\t' + '\t'.join(expr[id_].get(s+suffix, '.') for s in samples) + '\n')

        # gene TPM
        if args.gene_tpm:
            suffix = '.g.tpm'
            ids, expr = [], {}
            for sample in samples:
                fn = os.path.join(mode_dirs['gene_tpm'], f"{sample}.gene_tpm.tab")
                if os.path.exists(fn):
                    with open(fn) as fh:
                        first = fh.readline()
                        fields = first.strip().split('\t')
                        is_data = False
                        for v in fields[1:]:
                            try:
                                float(v)
                                is_data = True
                                break
                            except ValueError:
                                pass
                        lines = [first] + fh.readlines() if is_data else fh.readlines()
                    for ln in lines:
                        id_, v = ln.strip().split('\t')
                        expr.setdefault(id_, {})[sample+suffix] = v
                        if id_ not in ids: ids.append(id_)
            out = os.path.join(args.out_dir, 'gene_tpm.table')
            with open(out, 'w') as fh:
                fh.write('ID\t' + '\t'.join([s+suffix for s in samples]) + '\n')
                for id_ in sorted(ids):
                    fh.write(id_ + '\t' + '\t'.join(expr[id_].get(s+suffix, '.') for s in samples) + '\n')

        # gene counts
        if args.gene_counts and 'sorted_gene_counts' in locals():
            gene_cols, gene_data = [], {}
            with open(sorted_gene_counts) as fh:
                hdr = next(fh).strip().split(',')[1:]
                for sample in hdr:
                    gene_cols.append(sample+'.g.count')
                for ln in fh:
                    parts = ln.strip().split(',')
                    id_ = parts[0]
                    if id_.startswith('<class'): continue
                    for sample, val in zip(hdr, parts[1:]):
                        gene_data.setdefault(id_, {})[sample+'.g.count'] = val
            out = os.path.join(args.out_dir, 'gene_counts.table')
            with open(out, 'w') as fh:
                fh.write('ID\t' + '\t'.join(gene_cols) + '\n')
                for id_ in sorted(gene_data):
                    fh.write(id_ + '\t' + '\t'.join(gene_data[id_].get(c) or '.' for c in gene_cols) + '\n')

        # transcript counts
        if args.transcript_counts and 'sorted_trans_counts' in locals():
            t_cols, t_data = [], {}
            with open(sorted_trans_counts) as fh:
                hdr = next(fh).strip().split(',')[1:]
                for sample in hdr:
                    t_cols.append(sample+'.t.count')
                for ln in fh:
                    parts = ln.strip().split(',')
                    id_ = parts[0]
                    for sample, val in zip(hdr, parts[1:]):
                        t_data.setdefault(id_, {})[sample+'.t.count'] = val
            out = os.path.join(args.out_dir, 'transcript_counts.table')
            with open(out, 'w') as fh:
                fh.write('ID\t' + '\t'.join(t_cols) + '\n')
                for id_ in sorted(t_data):
                    fh.write(id_ + '\t' + '\t'.join(t_data[id_].get(c) or '.' for c in t_cols) + '\n')

    print('Everything Finished.')

if __name__=='__main__':
    main()
