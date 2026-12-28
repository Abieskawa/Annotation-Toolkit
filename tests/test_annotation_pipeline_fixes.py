"""Focused audit regressions using temporary fixtures and unchanged upstream prepDE."""
import contextlib
import csv
import gzip
import hashlib
import importlib.util
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
RNA_DIR = ROOT / '03_rna_evidence'
STRUCTURAL_DIR = ROOT / '04_structural_annotation'
EXPORT_DIR = ROOT / '07_annotation_export'
sys.path.insert(0, str(RNA_DIR))
sys.path.insert(0, str(STRUCTURAL_DIR))
import lncRNA_filter_evaluate as lnc
import run_rna_analysis as rna


def load(path):
    spec = importlib.util.spec_from_file_location(path.stem.replace('-', '_'), path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class PipelineFixTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)

    def gtf(self, sample, guide='guide.gtf'):
        path = self.root / 'stringtie' / sample / 'stringtie.gtf'
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(f'# stringtie -e -G {guide}\n'
                        'chr1\tStringTie\ttranscript\t1\t1500\t.\t+\t.\tgene_id "g"; transcript_id "t1"; cov "1.0";\n'
                        'chr1\tStringTie\texon\t1\t1500\t.\t+\t.\tgene_id "g"; transcript_id "t1";\n'
                        'chr1\tStringTie\ttranscript\t2001\t2100\t.\t+\t.\tgene_id "g"; transcript_id "t2"; cov "0.2";\n'
                        'chr1\tStringTie\texon\t2001\t2100\t.\t+\t.\tgene_id "g"; transcript_id "t2";\n')
        return path

    def count_dirs(self):
        dirs = {kind: str(self.root / kind) for kind in ('gene_counts', 'transcript_counts')}
        for path in dirs.values():
            Path(path).mkdir(exist_ok=True)
        return dirs

    def test_counts_only_uses_per_sample_lengths_without_alignment(self):
        for sample in ('A', 'B'):
            self.gtf(sample)
        reads = self.root / 'reads'
        reads.mkdir()
        for sample in ('A', 'B'):
            (reads / f'{sample}.lordec.corrected.fasta').write_text('>read\nACGT\n')
        lengths = self.root / 'lengths.tsv'
        lengths.write_text('sample\tmean_read_length\nA\t1500.4\nB\t750.5\n')
        original = hashlib.sha256((RNA_DIR / 'prepDE.py').read_bytes()).hexdigest()
        argv = ['run_rna_analysis.py', '--reads-dir', str(reads), '--genome-fasta', 'unused.fa',
                '--annotation', 'guide.gtf', '--out-dir', str(self.root), '--mode', 'isoseq',
                '--counts-only', '--gene-counts', '--transcript-counts',
                '--prepde-read-lengths', str(lengths)]
        with patch.object(sys, 'argv', argv), patch.object(rna, 'run_version', side_effect=AssertionError('tool invoked')), \
                patch.object(rna, 'compute_genomeSAindex_nbases', side_effect=AssertionError('index invoked')), \
                patch.object(rna, 'run', wraps=rna.run) as calls, contextlib.redirect_stdout(io.StringIO()):
            rna.main()
        commands = [c.args[0] for c in calls.call_args_list if isinstance(c.args[0], list)]
        self.assertEqual(len(commands), 2)
        self.assertTrue(all(str(RNA_DIR / 'prepDE.py') in cmd for cmd in commands))
        self.assertEqual([cmd[cmd.index('-l') + 1] for cmd in commands], ['1500', '751'])
        with (self.root / 'transcript_counts/transcript_count_matrix.csv').open() as fh:
            rows = list(csv.reader(fh))
        self.assertEqual(rows, [['transcript_id', 'A', 'B'], ['t1', '1.0', '2.0'], ['t2', '1.0', '1.0']])
        with (self.root / 'gene_counts/gene_count_matrix.csv').open() as fh:
            self.assertEqual(list(csv.reader(fh)), [['gene_id', 'A', 'B'], ['g', '2.0', '3.0']])
        with (self.root / 'prepDE_read_lengths.tsv').open() as fh:
            provenance = list(csv.DictReader(fh, delimiter='\t'))
        self.assertEqual([(r['mean_read_length'], r['prepDE_length']) for r in provenance],
                         [('1500.4', '1500'), ('750.5', '751')])
        self.assertEqual(hashlib.sha256((RNA_DIR / 'prepDE.py').read_bytes()).hexdigest(), original)

    def test_failed_sample_leaves_previous_matrices_untouched(self):
        self.gtf('A')
        bad = self.gtf('B')
        bad.write_text('# stringtie -e -G guide.gtf\nmalformed\n')
        dirs = self.count_dirs()
        for kind, directory in dirs.items():
            stem = 'gene' if kind == 'gene_counts' else 'transcript'
            (Path(directory) / f'{stem}_count_matrix.csv').write_text('previous matrix\n')
        provenance = self.root / 'prepDE_read_lengths.tsv'
        provenance.write_text('previous provenance\n')
        with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(subprocess.CalledProcessError):
            rna.run_prepde(['A', 'B'], self.root / 'stringtie', {'A': 1500, 'B': 750}, dirs, self.root)
        self.assertEqual(provenance.read_text(), 'previous provenance\n')
        for directory in dirs.values():
            self.assertEqual(next(Path(directory).glob('*.csv')).read_text(), 'previous matrix\n')

    def test_different_guides_cannot_be_silently_merged(self):
        self.gtf('A')
        self.gtf('B', 'other.gtf')
        with contextlib.redirect_stdout(io.StringIO()), self.assertRaisesRegex(ValueError, 'different -G'):
            rna.run_prepde(['A', 'B'], self.root / 'stringtie', {'A': 100, 'B': 100}, self.count_dirs(), self.root)

    def test_full_library_mean_handles_wrapped_fasta_and_both_fastq_mates(self):
        fasta = self.root / 'reads.fa.gz'
        with gzip.open(fasta, 'wt') as fh:
            fh.write('>first\nAC\nGT\n>second\nACGTAC\n')
        self.assertEqual(rna.mean_read_length([str(fasta)]), 5)
        mates = [self.root / 'r1.fq', self.root / 'r2.fq']
        mates[0].write_text('@read\nACGT\n+\nIIII\n')
        mates[1].write_text('@read\nACGTAC\n+\nIIIIII\n')
        self.assertEqual(rna.mean_read_length(list(map(str, mates))), 5)
        mates[1].write_text('@read\nACGT\n+\nII\n')
        with self.assertRaises(ValueError):
            rna.mean_read_length([str(mates[1])])

    def test_seqkit_lengths_and_invalid_lengths(self):
        table = self.root / 'lengths.tsv'
        table.write_text('sample\tavg_len\tpair_check\nA\t132.9\tOK\n')
        self.assertEqual(rna.read_length_table(table), {'A': 132.9})
        for rows in ('A\tnan\tOK\n', 'A\t0\tOK\n', 'A\t100\tFAIL\n', 'A\t100\tOK\nA\t100\tOK\n'):
            table.write_text('sample\tavg_len\tpair_check\n' + rows)
            with self.subTest(rows=rows), self.assertRaises(ValueError):
                rna.read_length_table(table)

    def test_matrix_merge_rejects_ambiguous_samples_ids_and_count_units(self):
        first, second, out = [self.root / n for n in ('a.csv', 'b.csv', 'merged.csv')]
        first.write_text('transcript_id,A\nt,1\n')
        for text in ('transcript_id,A\nt,2\n', 'gene_id,B\ng,2\n',
                     'transcript_id,B\nt,1\nt,2\n', 'transcript_id,B\nt\n', 'transcript_id,\nt,1\n'):
            second.write_text(text)
            with self.subTest(text=text), self.assertRaises(ValueError):
                lnc.merge_count_matrices([first, second], out)

    def test_trna_helper_preserves_legacy_rows_ids_and_strands(self):
        module = load(STRUCTURAL_DIR / 'add_introns_to_gff.py')
        for strand in ('+', '-'):
            gene = f'chr1\ttRNAscan-SE\ttRNA\t10\t100\t.\t{strand}\t.\tID=t;'
            exons = [f'chr1\ttRNAscan-SE\texon\t10\t40\t.\t{strand}\t.\tID=e1;Parent=t;',
                     f'chr1\ttRNAscan-SE\texon\t61\t100\t.\t{strand}\t.\tID=e2;Parent=t;']
            intron = f'chr1\ttRNAscan-SE\tintron\t41\t60\t.\t{strand}\t.\tID=t.intron;Parent=t;'
            with self.subTest(strand=strand):
                completed = module.process_lines([gene] + exons)
                self.assertEqual(completed, [gene, intron] + exons)
                self.assertEqual(module.process_lines(completed), completed)
                pseudo = gene.replace('\ttRNA\t', '\tpseudogene\t')
                self.assertEqual(module.process_lines([pseudo] + exons), [pseudo] + exons)

    def test_trna_helper_skips_overlapping_or_adjacent_exons(self):
        module = load(STRUCTURAL_DIR / 'add_introns_to_gff.py')
        for start in (35, 41):
            lines = ['chr1\tx\ttRNA\t10\t100\t.\t+\t.\tID=t;',
                     'chr1\tx\texon\t10\t40\t.\t+\t.\tID=e1;Parent=t;',
                     f'chr1\tx\texon\t{start}\t100\t.\t+\t.\tID=e2;Parent=t;']
            with self.subTest(start=start):
                self.assertEqual(module.process_lines(lines), lines)

    def test_trna_introns_keep_coordinates_and_remapped_parent(self):
        module = load(STRUCTURAL_DIR / 'fix_merge_sort_gff.py')
        for parent_type in ('tRNA', 'pseudogene'):
            lines = [f'chr1\ttRNAscan-SE\t{parent_type}\t10\t100\t.\t-\t.\tID=chr1.trna8;',
                     'chr1\ttRNAscan-SE\texon\t10\t40\t.\t-\t.\tID=chr1.trna8.exon1;Parent=chr1.trna8;',
                     'chr1\ttRNAscan-SE\tintron\t41\t60\t.\t-\t.\tID=chr1.trna8.intron;Parent=chr1.trna8;',
                     'chr1\ttRNAscan-SE\texon\t61\t100\t.\t-\t.\tID=chr1.trna8.exon2;Parent=chr1.trna8;']
            rows = [r.split('\t') for r in module.fix_gff_lines(lines, None, 'trnascan-se', SimpleNamespace(basename='eel')) if not r.startswith('#')]
            with self.subTest(parent_type=parent_type):
                intron = next(r for r in rows if r[2] == 'intron')
                self.assertEqual(intron[3:7], ['41', '60', '.', '-'])
                self.assertEqual(module.parse_attrs(intron[8]), {'ID': 'eel_chr1.trna1.intron1', 'Parent': 'eel_chr1.trna1'})
                self.assertEqual(sum(r[2] == 'exon' for r in rows), 2)

    def test_lncrna_gff_introns_have_transcript_parents_and_strand_order(self):
        module = load(STRUCTURAL_DIR / 'fix_merge_sort_gff.py')
        for strand in ('+', '-'):
            lines = [f'chr1\tx\tgene\t1\t100\t.\t{strand}\t.\tID=g',
                     f'chr1\tx\tRNA\t1\t100\t.\t{strand}\t.\tID=t;Parent=g']
            for i, (a, b) in enumerate([(1, 10), (8, 20), (21, 30), (41, 50), (71, 100)], 1):
                lines.append(f'chr1\tx\texon\t{a}\t{b}\t.\t{strand}\t.\tID=e{i};Parent=t')
            result = module.fix_lncrna(lines, SimpleNamespace(basename='eel', lncrna_source='FEELnc'))
            introns = [r.split('\t') for r in result if '\tintron\t' in r]
            expected = [('31', '40'), ('51', '70')]
            if strand == '-':
                expected.reverse()
            with self.subTest(strand=strand):
                self.assertEqual([(r[3], r[4]) for r in introns], expected)
                for i, row in enumerate(introns, 1):
                    self.assertEqual(row[1], 'FEELnc')
                    self.assertEqual(row[6:8], [strand, '.'])
                    self.assertEqual(module.parse_attrs(row[8]), {'ID': f'eel_t.intron{i}', 'Parent': 'eel_t'})
                self.assertEqual(sum('\tlnc_RNA\t' in r for r in result), 1)

    def test_lncrna_gff_preserves_existing_introns_and_is_idempotent(self):
        module = load(STRUCTURAL_DIR / 'fix_merge_sort_gff.py')
        lines = ['chr1\tx\tgene\t1\t100\t.\t+\t.\tID=g',
                 'chr1\tx\tlnc_RNA\t1\t100\t.\t+\t.\tID=t;Parent=g',
                 'chr1\tx\texon\t1\t20\t.\t+\t.\tID=e1;Parent=t',
                 'chr1\tx\texon\t41\t60\t.\t+\t.\tID=e2;Parent=t',
                 'chr1\tx\texon\t81\t100\t.\t+\t.\tID=e3;Parent=t',
                 'chr1\tx\tintron\t61\t80\t.\t+\t.\tID=t.intron1;Parent=t;Note=keep']
        args = SimpleNamespace(basename='eel', lncrna_source='FEELnc')
        once = module.fix_lncrna(lines, args)
        introns = [r.split('\t') for r in once if '\tintron\t' in r]
        self.assertEqual(len(introns), 2)
        self.assertEqual({(r[3], r[4]) for r in introns}, {('21', '40'), ('61', '80')})
        self.assertEqual(len({module.parse_attrs(r[8])['ID'] for r in introns}), 2)
        self.assertTrue(any('Note=keep' in r[8] for r in introns))
        self.assertEqual(module.fix_lncrna(once, args), once)

    def test_lncrna_gff_infers_per_isoform_and_rejects_incompatible_exons(self):
        module = load(STRUCTURAL_DIR / 'fix_merge_sort_gff.py')
        lines = ['chr1\tx\tgene\t1\t100\t.\t+\t.\tID=g']
        lines += [f'chr1\tx\tlnc_RNA\t1\t100\t.\t+\t.\tID=t{i};Parent=g' for i in (1, 2, 3)]
        lines += ['chr1\tx\texon\t1\t20\t.\t+\t.\tID=shared;Parent=t1,t2',
                  'chr1\tx\texon\t41\t100\t.\t+\t.\tID=e1;Parent=t1',
                  'chr1\tx\texon\t61\t100\t.\t+\t.\tID=e2;Parent=t2',
                  'chr1\tx\texon\t1\t100\t.\t+\t.\tID=single;Parent=t3']
        args = SimpleNamespace(basename=None, lncrna_source=None)
        result = module.fix_lncrna(lines, args)
        introns = [r.split('\t') for r in result if '\tintron\t' in r]
        self.assertEqual({(module.parse_attrs(r[8])['Parent'], r[3], r[4]) for r in introns},
                         {('t1', '21', '40'), ('t2', '21', '60')})
        with self.assertRaisesRegex(ValueError, 'incompatible'):
            module.fix_lncrna(lines + ['chr2\tx\texon\t30\t40\t.\t+\t.\tID=bad;Parent=t1'], args)

    def test_utrs_preserve_full_genomic_transcript_span(self):
        gff = self.root / 'input.gff'
        text = ('chr1\tx\tgene\t1\t100\t.\t+\t.\tID=g\n'
                'chr1\tx\tmRNA\t1\t100\t.\t+\t.\tID=t;Parent=g\n'
                'chr1\tx\tfive_prime_UTR\t1\t10\t.\t+\t.\tID=u5;Parent=t\n'
                'chr1\tx\texon\t1\t40\t.\t+\t.\tID=e1;Parent=t\n'
                'chr1\tx\tintron\t41\t60\t.\t+\t.\tID=i;Parent=t\n'
                'chr1\tx\texon\t61\t100\t.\t+\t.\tID=e2;Parent=t\n'
                'chr1\tx\tthree_prime_UTR\t90\t100\t.\t+\t.\tID=u3;Parent=t\n')
        gff.write_text(text)
        bed = self.root / 'trans.bed'
        stderr = io.StringIO()
        with contextlib.redirect_stderr(stderr):
            load(EXPORT_DIR / 'molas_fasta-intron-lowercase.py').extract_bed_from_gff(gff, ['transcript'], {'transcript': bed})
        self.assertEqual(stderr.getvalue(), '')
        self.assertEqual(bed.read_text(), 'chr1\t0\t100\tt\t.\t+\n')
        self.assertEqual(gff.read_text(), text)

    def test_export_masks_only_explicit_introns_and_utrs_for_mrna_and_lncrna(self):
        gff = self.root / 'shared.gff'
        gff.write_text('chr1\tx\tgene\t1\t100\t.\t+\t.\tID=g\n'
                       'chr1\tx\tmRNA\t1\t100\t.\t+\t.\tID=t1;Parent=g\n'
                       'chr1\tx\tlnc_RNA\t1\t100\t.\t+\t.\tID=t2;Parent=g\n'
                       'chr1\tx\texon\t1\t20\t.\t+\t.\tID=e1;Parent=t1,t2\n'
                       'chr1\tx\texon\t18\t40\t.\t+\t.\tID=e2;Parent=t1,t2\n'
                       'chr1\tx\texon\t60\t80\t.\t+\t.\tID=e3;Parent=t1,t2\n'
                       'chr1\tx\texon\t81\t100\t.\t+\t.\tID=e4;Parent=t1,t2\n'
                       'chr1\tx\tintron\t45\t50\t.\t+\t.\tID=explicit;Parent=t1,t2\n'
                       'chr1\tx\tfive_prime_UTR\t1\t8\t.\t+\t.\tID=u5;Parent=t1,t2\n'
                       'chr1\tx\tthree_prime_UTR\t90\t100\t.\t+\t.\tID=u3;Parent=t1,t2\n')
        beds = {kind: self.root / f'{kind}.bed' for kind in ('transcript', 'intron', 'utr')}
        load(EXPORT_DIR / 'molas_fasta-intron-lowercase.py').extract_bed_from_gff(gff, list(beds), beds)
        transcripts = [line.split('\t') for line in beds['transcript'].read_text().splitlines()]
        self.assertEqual({r[3] for r in transcripts}, {'t1', 't2'})
        self.assertTrue(all(r[1:3] == ['0', '100'] for r in transcripts))
        for identifier in ('t1', 't2'):
            introns = [line.split('\t') for line in beds['intron'].read_text().splitlines() if f'\t{identifier}_intron' in line]
            self.assertEqual([(r[1], r[2]) for r in introns], [('44', '50')])
            utrs = [line.split('\t') for line in beds['utr'].read_text().splitlines() if f'\t{identifier}_utr' in line]
            self.assertEqual([(r[1], r[2]) for r in utrs], [('0', '8'), ('89', '100')])

    def test_upstream_introns_and_utrs_survive_actual_export_on_both_strands(self):
        genome = ('ACGTTGCAAGTCCTGATACCGGTATGCCATGA' * 3)[:80]
        (self.root / 'genome.fa').write_text('>chr1\n' + genome + '\n')
        lines = []
        expected = {}
        for name, start, end, strand, kind in [('plus', 1, 24, '+', 'mRNA'), ('minus', 33, 56, '-', 'lnc_RNA')]:
            for feature, a, b, identifier, parent in (
                ('gene', start, end, name + '_gene', None),
                (kind, start, end, name, name + '_gene'),
                ('exon', start, start + 7, name + '_exon1', name),
                ('exon', start + 16, end, name + '_exon2', name),
                ('five_prime_UTR', start if strand == '+' else end - 3, start + 3 if strand == '+' else end, name + '_u5', name),
                ('three_prime_UTR', end - 3 if strand == '+' else start, end if strand == '+' else start + 3, name + '_u3', name)):
                attrs = 'ID=' + identifier + (';Parent=' + parent if parent else '')
                lines.append(f'chr1\ttest\t{feature}\t{a}\t{b}\t.\t{strand}\t.\t{attrs}\n')
            span = genome[start - 1:end]
            masked = span[:4].lower() + span[4:8] + span[8:16].lower() + span[16:20] + span[20:].lower()
            expected[name] = masked if strand == '+' else masked.translate(str.maketrans('ACGTacgt', 'TGCAtgca'))[::-1]
        prepared = load(STRUCTURAL_DIR / 'add_introns_to_gff.py').add_introns(lines, ('mrna', 'lnc_rna'))
        (self.root / 'input.gff').write_text('##gff-version 3\n' + '\n'.join(prepared) + '\n')
        tool_env = Path(sys.executable).parent
        result = subprocess.run([sys.executable, str(EXPORT_DIR / 'molas_fasta-intron-lowercase.py'),
                                 '-g', 'genome.fa', '-r', 'input.gff', '-p', 'fixture', '-a', 'case', '-d', 'output'],
                                cwd=self.root, env={**os.environ, 'PATH': str(tool_env) + os.pathsep + os.environ['PATH']},
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        module = load(EXPORT_DIR / 'molas_fasta-intron-lowercase.py')
        with (self.root / 'output/fixture_case_trans.fa').open() as handle:
            records = module.SeqIO.to_dict(module.SeqIO.parse(handle, 'fasta'))
        self.assertEqual({k: str(v.seq) for k, v in records.items()}, expected)
        self.assertEqual({len(record.seq) for record in records.values()}, {24})
        self.assertEqual((self.root / 'genome.fa').read_text(), '>chr1\n' + genome + '\n')

    def test_paired_mapping_filter_is_preserved_in_both_wrappers(self):
        module = load(RNA_DIR / 'run_rna_mapping.py')
        reads = self.root / 'reads'
        reads.mkdir()
        for mate in (1, 2):
            (reads / f'eel_{mate}.cleaned.fq').write_text('@read\nACGT\n+\nIIII\n')
        args = SimpleNamespace(genomedir=str(self.root / 'index'), genomepath='ref.fa', threads=1,
                               wd=str(reads), out_dir=str(self.root / 'mapping'))
        with patch.object(module, 'run_with_conda_env') as calls, patch.object(module, 'compute_genomeSAindex_nbases', return_value=1), contextlib.redirect_stdout(io.StringIO()):
            module.process_short_read_mode(args)
        command = next(c.args[0] for c in calls.call_args_list if c.args[0][0] == 'samtools')
        self.assertEqual(command[command.index('-f') + 1], '2')
        self.assertNotIn('-F', command)
        argv = ['run_rna_analysis.py', '--reads-dir', str(reads), '--genome-fasta', 'ref.fa',
                '--annotation', 'guide.gtf', '--out-dir', str(self.root / 'analysis'),
                '--mode', 'short-read-RNA', '--map-only']
        with patch.object(sys, 'argv', argv), patch.object(rna, 'run') as calls, patch.object(rna, 'run_version'), \
                patch.object(rna, 'compute_genomeSAindex_nbases', return_value=1), contextlib.redirect_stdout(io.StringIO()):
            rna.main()
        command = next(c.args[0] for c in calls.call_args_list if c.args[0][0] == 'samtools')
        self.assertEqual(command[command.index('-f') + 1], '2')
        self.assertNotIn('-F', command)

    def test_upstream_failure_propagates(self):
        with contextlib.redirect_stdout(io.StringIO()), self.assertRaises(subprocess.CalledProcessError):
            rna.run('false | true', use_shell=True)

    def test_trf_stops_when_splitter_fails(self):
        # Exercise the real shell driver, with only external executables replaced.
        shutil.copy2(ROOT / '02_genome_masking' / 'trf_mask.sh', self.root / 'trf_mask.sh')
        (self.root / 'splitMfasta.pl').write_text('#!/bin/sh\nexit 7\n')
        (self.root / 'parseTrfOutput.py').write_text('#!/bin/sh\necho usage\n')
        for name in ('splitMfasta.pl', 'parseTrfOutput.py'):
            (self.root / name).chmod(0o755)
        for name in ('trf', 'bedtools', 'parallel'):
            tool = self.root / name
            tool.write_text('#!/bin/sh\necho fixture\n')
            tool.chmod(0o755)
        genome = self.root / 'input.fa'
        genome.write_text('>chr1\nACGT\n')
        result = subprocess.run(['bash', str(self.root / 'trf_mask.sh'), '-i', str(genome), '-o', str(self.root / 'out')],
                                env={**os.environ, 'PATH': str(self.root) + os.pathsep + os.environ['PATH']}, capture_output=True, text=True)
        self.assertEqual(result.returncode, 7, result.stdout + result.stderr)
        self.assertNotIn('Pipeline completed', result.stdout)
        self.assertFalse(list((self.root / 'out').glob('*.combined.masked*')))


if __name__ == '__main__':
    unittest.main()
