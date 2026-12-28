#!/usr/bin/env python3
"""
lncRNA_braker_multimap_overlap.py

Attribute STAR multi-mapped (NH>1) short reads to lncRNA gene loci that
genomically overlap a BRAKER protein-coding gene, and report what fraction
of multi-mapping is explained by that overlap (per sample and pooled).

Pipeline per 'shortread'-class sample:
  1. STAR alignment against an existing (or freshly built) STAR index, with
     --outSAMmultNmax -1 so every valid alignment of a multi-mapper is kept,
     streamed straight into a samtools NH>1 filter (never writes the full
     unfiltered BAM to disk).
  2. bedtools bamtobed -split -> per-alignment exonic-block BED intervals.
  3. Genome-wide lncRNA x BRAKER gene overlap pairs (computed once).
  4. Read-name join: does a multi-mapped read hit an lncRNA gene AND a
     BRAKER gene that are a genuinely overlapping pair?
  5. Ratio of explained / total multi-mapped reads, per sample + pooled.
"""

import argparse
import csv
import shlex
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

from lncRNA_filter_evaluate import (
    GENE_TYPES,
    open_text,
    parse_attrs,
    require_file,
    read_sample_table,
    discover_short_read_pairs,
    build_star_index_for_compare,
)


def extract_gene_bed(gff3_path, out_bed):
    """Write a BED6 file of gene-type features (ID, strand) from a GFF3."""
    n = 0
    with open_text(gff3_path) as fh, open(out_bed, "w") as out:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2].lower() not in GENE_TYPES:
                continue
            gene_id = parse_attrs(fields[8]).get("ID")
            if not gene_id:
                continue
            strand = fields[6] if fields[6] in ("+", "-") else "."
            out.write(f"{fields[0]}\t{int(fields[3]) - 1}\t{fields[4]}\t{gene_id}\t0\t{strand}\n")
            n += 1
    return n


def run_star_multimap_filtered(sample, r1, r2, genome_dir, out_dir, threads, conda_exe, star_env):
    """Run STAR with full multi-mapping BAM output, piped straight into an
    NH>1 filter so the (large) unfiltered BAM is never written to disk.

    STAR and samtools are chained with a shell pipe *inside a single*
    `conda run ... bash -c "..."` call rather than two separate `conda run`
    invocations connected by a Python-level subprocess.Popen pipe: `conda run`
    decodes/re-encodes a wrapped subprocess's stdout as text when Python
    captures it via a pipe, which silently corrupts binary BAM data if STAR's
    output has to cross a `conda run` process boundary before reaching
    samtools. Keeping the pipe inside one activated shell avoids that.
    """
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    pref = str(out_dir / (sample + "_"))
    bam_path = str(out_dir / f"{sample}.multimapped.bam")

    star_cmd = [
        "STAR", "--runMode", "alignReads",
        "--twopassMode", "Basic",
        "--runThreadN", str(threads),
        "--genomeDir", str(genome_dir),
        "--outSAMtype", "BAM", "Unsorted",
        "--outStd", "BAM_Unsorted",
        "--outSAMmultNmax", "-1",
        "--outSAMstrandField", "intronMotif",
        "--outFileNamePrefix", pref,
    ]
    reads_in = [r1, r2] if r2 else [r1]
    star_cmd += ["--readFilesIn"] + reads_in
    if r1.endswith(".gz"):
        star_cmd += ["--readFilesCommand", "zcat"]

    samtools_cmd = [
        "samtools", "view", "-@", str(threads), "-b",
        "-e", "[NH]>1", "-", "-o", bam_path,
    ]

    shell_pipeline = "set -o pipefail; " + " | ".join(
        " ".join(shlex.quote(x) for x in part) for part in (star_cmd, samtools_cmd)
    )
    cmd = [conda_exe, "run", "--no-capture-output", "-n", star_env, "bash", "-c", shell_pipeline]

    print(f"Running STAR (multi-map) | samtools NH>1 filter for {sample}:", flush=True)
    print("  " + " ".join(shlex.quote(x) for x in cmd), flush=True)

    subprocess.run(cmd, check=True)
    return bam_path


def bam_to_bed(bam_path, out_bed, conda_exe, env):
    """bedtools bamtobed -split: one BED line per exonic block per alignment."""
    # Stream directly to the file: conda's captured-output reprint can truncate
    # a multi-GB write when the caller sets PYTHONUNBUFFERED=1.
    cmd = [conda_exe, "run", "--no-capture-output", "-n", env, "bedtools", "bamtobed", "-split", "-i", str(bam_path)]
    print("Running bedtools bamtobed:", " ".join(cmd), flush=True)
    with open(out_bed, "w") as out:
        subprocess.run(cmd, stdout=out, check=True)


def bedtools_intersect_wo(a_bed, b_bed, out_tsv, conda_exe, env):
    cmd = [conda_exe, "run", "--no-capture-output", "-n", env, "bedtools", "intersect", "-a", str(a_bed), "-b", str(b_bed), "-wo"]
    print("Running bedtools intersect:", " ".join(cmd), flush=True)
    with open(out_tsv, "w") as out:
        subprocess.run(cmd, stdout=out, check=True)


def count_distinct_qnames(bam_path, conda_exe, env):
    """Distinct read names in a BAM (dedupes paired mates sharing one QNAME)."""
    cmd = [conda_exe, "run", "--no-capture-output", "-n", env, "samtools", "view", str(bam_path)]
    print("Counting distinct multi-mapped read names:", " ".join(cmd), flush=True)
    qnames = set()
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        if not line.strip():
            continue
        tab = line.find("\t")
        qnames.add(line[:tab] if tab != -1 else line.strip())
    proc.stdout.close()
    if proc.wait() != 0:
        sys.exit(f"ERROR: samtools view failed for {bam_path}")
    return qnames


def load_overlap_pairs(overlap_tsv):
    """{(lncRNA_gene_id, braker_gene_id): overlap_bp} from a BED6 x BED6 -wo intersect."""
    pairs = {}
    with open(overlap_tsv) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 13:
                continue
            key = (fields[3], fields[9])
            overlap_bp = int(fields[12])
            if key not in pairs or overlap_bp > pairs[key]:
                pairs[key] = overlap_bp
    return pairs


def load_read_gene_hits(intersect_tsv):
    """{read_name: {gene_id, ...}} from a (read BED6) x (gene BED6) -wo intersect."""
    hits = defaultdict(set)
    with open(intersect_tsv) as fh:
        for number, line in enumerate(fh, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 13:
                raise ValueError(f"Malformed bedtools intersection: {intersect_tsv}:{number}")
            # bamtobed appends /1 and /2 for paired mates. The denominator uses
            # the original BAM QNAME, counting both mates as one fragment.
            name = fields[3][:-2] if fields[3].endswith(("/1", "/2")) else fields[3]
            hits[name].add(fields[9])
    return hits


def process_sample(sample, r1, r2, genome_dir, lnc_bed, braker_bed, overlap_pairs,
                    out_dir, threads, conda_exe, rna_env, bedtools_env, reuse_bam=False):
    sample_dir = Path(out_dir) / sample
    sample_dir.mkdir(parents=True, exist_ok=True)

    if reuse_bam:
        bam_path = str(sample_dir / f"{sample}.multimapped.bam")
        require_file(bam_path, "explicitly selected existing multimap BAM")
        subprocess.run([conda_exe, "run", "--no-capture-output", "-n", rna_env,
                        "samtools", "quickcheck", "-v", bam_path], check=True)
        print(f"[{sample}] Reusing explicitly selected multimap BAM: {bam_path}", flush=True)
    else:
        bam_path = run_star_multimap_filtered(
            sample=sample, r1=r1, r2=r2, genome_dir=genome_dir,
            out_dir=sample_dir, threads=threads, conda_exe=conda_exe, star_env=rna_env,
        )

    bed_path = str(sample_dir / f"{sample}.multimapped.bed")
    bam_to_bed(bam_path, bed_path, conda_exe, bedtools_env)

    read_lnc_tsv = str(sample_dir / f"{sample}.read_in_lncRNA.tsv")
    bedtools_intersect_wo(bed_path, lnc_bed, read_lnc_tsv, conda_exe, bedtools_env)
    read_braker_tsv = str(sample_dir / f"{sample}.read_in_braker.tsv")
    bedtools_intersect_wo(bed_path, braker_bed, read_braker_tsv, conda_exe, bedtools_env)

    read_lnc_hits = load_read_gene_hits(read_lnc_tsv)
    read_braker_hits = load_read_gene_hits(read_braker_tsv)

    out_table = str(sample_dir / f"{sample}.multimap_overlap_reads.tsv")
    explained_reads = set()
    with open(out_table, "w", newline="") as out:
        writer = csv.writer(out, delimiter="\t")
        writer.writerow(["read_name", "lncRNA_gene_id", "braker_gene_id", "overlap_bp"])
        for read_name in sorted(set(read_lnc_hits) & set(read_braker_hits)):
            for lnc_id in sorted(read_lnc_hits[read_name]):
                for braker_id in sorted(read_braker_hits[read_name]):
                    overlap_bp = overlap_pairs.get((lnc_id, braker_id))
                    if overlap_bp is None:
                        continue
                    writer.writerow([read_name, lnc_id, braker_id, overlap_bp])
                    explained_reads.add(read_name)

    total_multimapped = count_distinct_qnames(bam_path, conda_exe, rna_env)
    if not explained_reads <= total_multimapped:
        raise ValueError(f"[{sample}] Explained read names do not match BAM QNAMEs")

    return {
        "sample": sample,
        "total_multimapped_reads": len(total_multimapped),
        "explained_multimapped_reads": len(explained_reads),
        "out_table": out_table,
    }


def write_multimap_overlap_summary(sample_results, out_path):
    fields = ["sample", "total_multimapped_reads", "explained_multimapped_reads", "explained_fraction"]
    total_all = sum(r["total_multimapped_reads"] for r in sample_results)
    explained_all = sum(r["explained_multimapped_reads"] for r in sample_results)

    def frac(explained, total):
        return "NA" if total == 0 else f"{explained / total:.6f}"

    with open(out_path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for r in sample_results:
            writer.writerow({
                "sample": r["sample"],
                "total_multimapped_reads": r["total_multimapped_reads"],
                "explained_multimapped_reads": r["explained_multimapped_reads"],
                "explained_fraction": frac(r["explained_multimapped_reads"], r["total_multimapped_reads"]),
            })
        writer.writerow({
            "sample": "POOLED",
            "total_multimapped_reads": total_all,
            "explained_multimapped_reads": explained_all,
            "explained_fraction": frac(explained_all, total_all),
        })
    print(f"Wrote multi-map overlap summary: {out_path}", flush=True)


def build_parser():
    ap = argparse.ArgumentParser(
        description=(
            "Attribute STAR multi-mapped (NH>1) reads to lncRNA gene loci that "
            "genomically overlap a BRAKER protein-coding gene, and report what "
            "fraction of multi-mapping is explained by that overlap."
        )
    )
    ap.add_argument("--compare-gtf", required=True,
                    help="Combined cleaned-lncRNA+BRAKER GTF used to build/verify the STAR index "
                         "(e.g. <prefix>.compare_clean_lncRNA_*_braker.gtf).")
    ap.add_argument("--genome-fasta", required=True)
    ap.add_argument("--star-index-dir", required=True,
                    help="STAR index directory. Reused as-is if it already contains SAindex "
                         "(e.g. the index already built by lncRNA_filter_evaluate.py); "
                         "otherwise built from --compare-gtf.")
    ap.add_argument("--short-reads-dir", required=True,
                    help="Directory of paired Illumina FASTQ files (same layout as lncRNA_filter_evaluate.py).")
    ap.add_argument("--samples", required=True,
                    help="Sample metadata TSV with sample and read_type columns; only 'shortread' samples are mapped.")
    ap.add_argument("--lncrna-gff3", required=True,
                    help="Cleaned lncRNA GFF3 (e.g. <prefix>.cleaned_lncRNA.*_support.gff3).")
    ap.add_argument("--braker-gff3", required=True)
    ap.add_argument("--out-prefix", required=True)

    ap.add_argument("--rna-analysis-env", required=True, help="Conda env with STAR + samtools.")
    ap.add_argument("--bedtools-env", required=True, help="Conda env with bedtools + samtools.")
    ap.add_argument("--conda-exe", default="conda")
    ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--reuse-multimap-bam", action="append", default=[], metavar="SAMPLE",
                    help="Reuse this sample's existing multimap BAM, after samtools quickcheck. "
                         "Specify only BAMs already verified to use the same reads and STAR index; "
                         "quickcheck tests integrity, not input provenance. Repeat for multiple samples.")

    return ap


def main():
    args = build_parser().parse_args()

    require_file(args.compare_gtf, "compare GTF")
    require_file(args.genome_fasta, "genome FASTA")
    require_file(args.short_reads_dir, "short reads dir")
    require_file(args.samples, "sample metadata")
    require_file(args.lncrna_gff3, "cleaned lncRNA GFF3")
    require_file(args.braker_gff3, "BRAKER4 GFF3")

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    sample_type = read_sample_table(args.samples)
    shortread_samples = {s for s, c in sample_type.items() if c == "shortread"}

    build_star_index_for_compare(
        genome_fasta=args.genome_fasta,
        gtf_path=args.compare_gtf,
        index_dir=args.star_index_dir,
        threads=args.threads,
        conda_exe=args.conda_exe,
        star_env=args.rna_analysis_env,
    )

    work_dir = Path(str(out_prefix) + "_multimap_overlap")
    work_dir.mkdir(parents=True, exist_ok=True)

    lnc_bed = str(work_dir / "lncRNA_genes.bed")
    braker_bed = str(work_dir / "braker_genes.bed")
    n_lnc = extract_gene_bed(args.lncrna_gff3, lnc_bed)
    n_braker = extract_gene_bed(args.braker_gff3, braker_bed)
    print(f"Extracted {n_lnc} lncRNA gene(s) -> {lnc_bed}", flush=True)
    print(f"Extracted {n_braker} BRAKER gene(s) -> {braker_bed}", flush=True)

    overlap_tsv = str(out_prefix) + ".lncRNA_braker_gene_overlap_pairs.tsv"
    bedtools_intersect_wo(lnc_bed, braker_bed, overlap_tsv, args.conda_exe, args.bedtools_env)
    overlap_pairs = load_overlap_pairs(overlap_tsv)
    print(f"Found {len(overlap_pairs)} overlapping lncRNA x BRAKER gene pair(s): {overlap_tsv}", flush=True)

    all_pairs = discover_short_read_pairs(args.short_reads_dir)
    sample_pairs = [(s, r1, r2) for s, r1, r2 in all_pairs if s in shortread_samples]
    if not sample_pairs:
        sys.exit("ERROR: no short-read FASTQ pairs found for 'shortread' samples in --samples")
    reuse_samples = set(args.reuse_multimap_bam)
    missing = reuse_samples - {s for s, _, _ in sample_pairs}
    if missing:
        sys.exit("ERROR: requested BAM reuse for unselected samples: " + ",".join(sorted(missing)))

    sample_results = []
    for sample, r1, r2 in sample_pairs:
        result = process_sample(
            sample=sample, r1=r1, r2=r2,
            genome_dir=args.star_index_dir,
            lnc_bed=lnc_bed, braker_bed=braker_bed,
            overlap_pairs=overlap_pairs,
            out_dir=work_dir,
            threads=args.threads,
            conda_exe=args.conda_exe,
            rna_env=args.rna_analysis_env,
            bedtools_env=args.bedtools_env,
            reuse_bam=sample in reuse_samples,
        )
        sample_results.append(result)
        print(f"[{sample}] total multi-mapped reads: {result['total_multimapped_reads']}, "
              f"explained by lncRNA-BRAKER overlap: {result['explained_multimapped_reads']}", flush=True)

    out_summary = str(out_prefix) + ".multimap_overlap_summary.tsv"
    write_multimap_overlap_summary(sample_results, out_summary)

    print("DONE", flush=True)
    print(f"lncRNA x BRAKER overlap pairs: {overlap_tsv}", flush=True)
    print(f"Per-sample outputs:            {work_dir}", flush=True)
    print(f"Summary:                       {out_summary}", flush=True)


if __name__ == "__main__":
    main()
