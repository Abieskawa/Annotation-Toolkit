#!/usr/bin/env python3
"""
lncRNA_filter_evaluate.py

Full pipeline: combine lncRNA + BRAKER4 GFF3 → convert to GTF → run RNA analysis
(isoseq and/or short-read modes) → merge count matrices → classify lncRNA genes by
expression support → write kill lists → AGAT GFF3 filtering.
"""

import argparse
import csv
import gzip
import shutil
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path


TX_TYPES = {"rna", "mrna", "transcript", "ncrna", "lnc_rna", "lncrna"}
GENE_TYPES = {"gene", "lncrna_gene", "lnc_rna_gene"}  # FEELnc emits "gene"


def open_text(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_attrs(attr_text):
    attrs = {}
    for item in attr_text.strip().split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            key, val = item.split("=", 1)
            attrs[key] = val
    return attrs


def split_ids(value):
    return [x.strip() for x in (value or "").split(",") if x.strip()]


def read_sample_table(path):
    """
    Read sample metadata TSV: sample<TAB>depth_class (low or normal).
    A header row with 'sample' and 'depth_class' columns is optional.
    Returns {sample: depth_class}.
    """
    sample_class = {}

    with open_text(path) as fh:
        rows = [line.rstrip("\n") for line in fh if line.strip() and not line.startswith("#")]

    if not rows:
        sys.exit("ERROR: no samples found in sample table")

    first = rows[0].split("\t")
    lower_first = [x.strip().lower() for x in first]

    if "sample" in lower_first and "depth_class" in lower_first:
        sample_i = lower_first.index("sample")
        class_i = lower_first.index("depth_class")
        data_rows = rows[1:]
    else:
        sample_i, class_i = 0, 1
        data_rows = rows

    for line in data_rows:
        fields = line.split("\t")
        if len(fields) <= max(sample_i, class_i):
            sys.exit(f"ERROR: sample table row has too few columns: {line}")

        sample = fields[sample_i].strip()
        depth_class = fields[class_i].strip().lower()

        if not sample:
            sys.exit(f"ERROR: empty sample name in sample table: {line}")
        if depth_class not in {"low", "normal"}:
            sys.exit(f"ERROR: depth_class must be low or normal: {line}")

        sample_class[sample] = depth_class

    if not sample_class:
        sys.exit("ERROR: no valid samples found in sample table")

    return sample_class


def read_count_matrix(path):
    """Read a StringTie/prepDE transcript count matrix, CSV or TSV."""
    with open_text(path) as fh:
        first = fh.readline()
        delimiter = "," if first.count(",") > first.count("\t") else "\t"
        fh.seek(0)

        reader = csv.reader(fh, delimiter=delimiter)
        try:
            header = next(reader)
        except StopIteration:
            sys.exit("ERROR: empty count matrix")

        if len(header) < 2:
            sys.exit("ERROR: count matrix needs transcript ID column plus sample columns")

        samples = [x.strip().strip('"') for x in header[1:]]
        counts = defaultdict(dict)

        for cols in reader:
            if not cols:
                continue
            tx_id = cols[0].strip().strip('"')
            if not tx_id:
                continue

            for sample, value in zip(samples, cols[1:]):
                try:
                    counts[tx_id][sample] = float(value)
                except ValueError:
                    sys.exit(f"ERROR: non-numeric value in count matrix for transcript {tx_id!r}, "
                             f"sample {sample!r}: {value!r}")

    return counts, samples


def read_gff3_relationships(path):
    """Collect gene -> transcript relationships from a lncRNA-only GFF3."""
    gene_to_tx = defaultdict(set)
    lnc_genes = set()

    with open_text(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue

            feature_type_l = fields[2].lower()
            attrs = parse_attrs(fields[8])

            if feature_type_l in GENE_TYPES:
                gene_id = attrs.get("ID")
                if gene_id:
                    lnc_genes.add(gene_id)
                continue

            if feature_type_l in TX_TYPES:
                tx_id = attrs.get("ID")
                parents = split_ids(attrs.get("Parent"))
                if not tx_id or not parents:
                    continue

                for gene_id in parents:
                    gene_to_tx[gene_id].add(tx_id)
                    lnc_genes.add(gene_id)

    return gene_to_tx, lnc_genes


def format_count(value):
    return str(int(value)) if float(value).is_integer() else f"{value:.3f}"


def classify_lnc_genes(gene_to_tx, lnc_genes, counts, sample_class, min_low, min_normal):
    """Evaluate transcript support, then summarize support at lncRNA gene level."""
    gene_keep = set()
    tx_keep = set()
    rows = []

    low_samples = [s for s, c in sample_class.items() if c == "low"]
    normal_samples = [s for s, c in sample_class.items() if c == "normal"]

    for gene_id in sorted(lnc_genes):
        txs = sorted(gene_to_tx.get(gene_id, []))
        kept_txs = []
        low_hit = False
        normal_hit = False
        best_count = 0.0

        for tx_id in txs:
            tx_counts = counts.get(tx_id, {})

            low_ok = any(tx_counts.get(s, 0.0) >= min_low for s in low_samples)
            normal_ok = any(tx_counts.get(s, 0.0) >= min_normal for s in normal_samples)

            if tx_counts:
                best_count = max(best_count, max(tx_counts.get(s, 0.0) for s in sample_class))

            if low_ok or normal_ok:
                kept_txs.append(tx_id)
                tx_keep.add(tx_id)

            low_hit = low_hit or low_ok
            normal_hit = normal_hit or normal_ok

        if kept_txs:
            gene_keep.add(gene_id)

        if low_hit and normal_hit:
            category = "both_low_and_normal"
        elif low_hit:
            category = "low_only"
        elif normal_hit:
            category = "normal_only"
        elif best_count == 0:
            category = "no_reads_mapped"
        else:
            category = "below_threshold"

        rows.append({
            "gene_id": gene_id,
            "n_transcripts": len(txs),
            "n_kept_transcripts": len(kept_txs),
            "kept_transcripts": ",".join(kept_txs) if kept_txs else ".",
            "best_count": format_count(best_count),
            "low_supported": int(low_hit),
            "normal_supported": int(normal_hit),
            "category": category,
            "decision": "kept" if gene_id in gene_keep else "dropped",
        })

    return gene_keep, tx_keep, rows


def write_summary(rows, out_tsv):
    total = len(rows)
    counts = Counter(r["category"] for r in rows)

    def ratio(n):
        return "0" if total == 0 else f"{n / total:.6f}"

    with open(out_tsv, "w", newline="") as out:
        out.write(
            "#summary"
            f"\ttotal_lncRNA_genes={total}"
            f"\tno_reads_mapped={counts['no_reads_mapped']}"
            f"\tno_reads_mapped_ratio={ratio(counts['no_reads_mapped'])}"
            f"\tlow_only={counts['low_only']}"
            f"\tlow_only_ratio={ratio(counts['low_only'])}"
            f"\tnormal_only={counts['normal_only']}"
            f"\tnormal_only_ratio={ratio(counts['normal_only'])}"
            f"\tboth_low_and_normal={counts['both_low_and_normal']}"
            f"\tboth_low_and_normal_ratio={ratio(counts['both_low_and_normal'])}"
            f"\tbelow_threshold={counts['below_threshold']}"
            f"\tbelow_threshold_ratio={ratio(counts['below_threshold'])}"
            "\n"
        )

        fields = [
            "gene_id",
            "n_transcripts",
            "n_kept_transcripts",
            "kept_transcripts",
            "best_count",
            "low_supported",
            "normal_supported",
            "category",
            "decision",
        ]
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_id_list(ids, out_path):
    with open(out_path, "w") as out:
        for item in sorted(ids):
            out.write(f"{item}\n")


def collect_feature_ids(gff3_path):
    """Return the set of all feature IDs from ID= attributes in a GFF3 file."""
    ids = set()
    with open_text(gff3_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            feat_id = parse_attrs(fields[8]).get("ID")
            if feat_id:
                ids.add(feat_id)
    return ids


def write_lncRNA_without_braker_duplicates(lncrna_path, braker_ids, out_path):
    """Write a deduplicated lncRNA GFF3 removing transcripts whose IDs exist in braker_ids.

    Returns the set of skipped transcript IDs (skip_tx).
    """
    # Pass 1 – find transcript IDs that duplicate a BRAKER4 model
    skip_tx = set()
    with open_text(lncrna_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            if fields[2].lower() not in TX_TYPES:
                continue
            tx_id = parse_attrs(fields[8]).get("ID")
            if tx_id and tx_id in braker_ids:
                skip_tx.add(tx_id)

    # Pass 2 – find which lncRNA gene IDs still have at least one surviving transcript
    surviving_genes = set()
    with open_text(lncrna_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                continue
            if fields[2].lower() not in TX_TYPES:
                continue
            attrs = parse_attrs(fields[8])
            if attrs.get("ID") in skip_tx:
                continue
            surviving_genes.update(split_ids(attrs.get("Parent")))

    # Pass 3 – write filtered GFF3
    with open(out_path, "w") as out:
        out.write("##gff-version 3\n")
        with open_text(lncrna_path) as fh:
            for line in fh:
                if line.startswith("##gff-version"):
                    continue
                if line.startswith("#") or not line.strip():
                    out.write(line if line.endswith("\n") else line + "\n")
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 9:
                    out.write(line if line.endswith("\n") else line + "\n")
                    continue
                feat_type = fields[2].lower()
                attrs     = parse_attrs(fields[8])
                feat_id   = attrs.get("ID")
                parents   = split_ids(attrs.get("Parent"))
                if feat_type in TX_TYPES and feat_id in skip_tx:
                    continue
                if parents and all(p in skip_tx for p in parents):
                    continue
                if feat_type in GENE_TYPES and feat_id in braker_ids:
                    continue
                if feat_type in GENE_TYPES and feat_id not in surviving_genes:
                    continue
                if fields[2] == "RNA":
                    fields[2] = "lnc_RNA"
                    line = "\t".join(fields) + "\n"
                out.write(line if line.endswith("\n") else line + "\n")

    return skip_tx


def run_gff2gtf(gff3_path, gtf_path, agat_env, conda_exe):
    """Convert GFF3 to GTF using AGAT, then normalize lnc_RNA → transcript for StringTie/STAR.
    Runs AGAT from the output directory so its log folder lands inside 06_clean.
    """
    gff3_path = Path(gff3_path).resolve()
    gtf_path  = Path(gtf_path).resolve()
    cwd = gtf_path.parent
    cmd = [
        conda_exe, "run", "-n", agat_env,
        "agat_convert_sp_gff2gtf.pl",
        "--gff", str(gff3_path),
        "-o", str(gtf_path),
    ]
    print("Converting GFF3 to GTF:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, cwd=cwd)
    subprocess.run(["sed", "-i", r"s/\tlnc_RNA\t/\ttranscript\t/g", str(gtf_path)], check=True)
    # Remove gene-level lines: StringTie groups by gene_id attribute, not gene features.
    # Keeping them causes "duplicate gene" warnings when multiple gene features share gene_id.
    subprocess.run(["sed", "-i", r"/\tgene\t/d", str(gtf_path)], check=True)
    print(f"Normalized GTF (lnc_RNA→transcript, gene features removed): {gtf_path}", flush=True)


def run_rna_pipeline(script, env, reads_dir, genome_fasta, annotation_gtf,
                     out_dir, mode, threads, lowthroughput, conda_exe, sample_names=None):
    """Run run_rna_analysis.py for one sequencing mode."""
    cmd = [
        conda_exe, "run", "-n", env,
        "python", str(script),
        "--reads-dir", str(reads_dir),
        "--genome-fasta", str(genome_fasta),
        "--annotation", str(annotation_gtf),
        "--out-dir", str(out_dir),
        "--mode", mode,
        "--transcript-counts",
        "--threads", str(threads),
    ]
    if lowthroughput:
        cmd.append("--lowthroughput")
    if sample_names:
        cmd += ["--sample-names"] + list(sample_names)
    print(f"Running RNA analysis ({mode}):", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def merge_count_matrices(paths, out_path):
    """Merge count matrix CSVs column-wise on transcript ID."""
    all_samples = []
    all_data = {}

    for path in paths:
        with open_text(path) as fh:
            first = fh.readline()
            delimiter = "," if first.count(",") > first.count("\t") else "\t"
            fh.seek(0)
            reader = csv.reader(fh, delimiter=delimiter)
            header = next(reader)
            samples = [x.strip().strip('"') for x in header[1:]]
            all_samples.extend(samples)
            for cols in reader:
                if not cols:
                    continue
                tx_id = cols[0].strip().strip('"')
                if not tx_id:
                    continue
                if tx_id not in all_data:
                    all_data[tx_id] = {}
                for sample, value in zip(samples, cols[1:]):
                    try:
                        all_data[tx_id][sample] = float(value)
                    except ValueError:
                        sys.exit(f"ERROR: non-numeric value in count matrix {path!r} for "
                                 f"transcript {tx_id!r}, sample {sample!r}: {value!r}")

    with open(out_path, "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["transcript_id"] + all_samples)
        for tx_id in sorted(all_data):
            writer.writerow([tx_id] + [all_data[tx_id].get(s, 0.0) for s in all_samples])

    print(f"Merged {len(paths)} count matrices → {len(all_data)} transcripts, "
          f"{len(all_samples)} samples: {out_path}", flush=True)


def run_agat_kill_filter(input_gff3, kill_list, out_gff3, agat_env, conda_exe):
    """Run AGAT kill-list filtering in its own conda environment.
    Runs from the output directory so its log folder lands inside 06_clean.
    """
    input_gff3 = Path(input_gff3).resolve()
    kill_list  = Path(kill_list).resolve()
    out_gff3   = Path(out_gff3).resolve()
    cwd = out_gff3.parent
    cmd = [
        conda_exe, "run", "-n", agat_env,
        "agat_sp_filter_feature_from_kill_list.pl",
        "--gff", str(input_gff3),
        "--kill_list", str(kill_list),
        "--attribute", "ID",
        "-o", str(out_gff3),
    ]
    print("Running AGAT:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True, cwd=cwd)


def combine_gff3(lncrna_path, braker_path, out_path):
    """Concatenate deduplicated lncRNA GFF3 with BRAKER4 GFF3.

    Expects lncrna_path to have been cleaned by write_lncRNA_without_braker_duplicates.
    Drops any lncRNA gene entry whose ID collides with a BRAKER4 ID and normalizes
    RNA → lnc_RNA.
    """
    braker_ids = collect_feature_ids(braker_path)

    with open(out_path, "w") as out:
        out.write("##gff-version 3\n")
        for path, is_lncrna in ((lncrna_path, True), (braker_path, False)):
            with open_text(path) as fh:
                for line in fh:
                    if line.startswith("##gff-version"):
                        continue
                    if is_lncrna and not line.startswith("#"):
                        fields = line.rstrip("\n").split("\t")
                        if len(fields) == 9:
                            feat_type = fields[2].lower()
                            feat_id   = parse_attrs(fields[8]).get("ID")
                            if feat_type in GENE_TYPES and feat_id in braker_ids:
                                continue
                            if fields[2] == "RNA":
                                fields[2] = "lnc_RNA"
                                line = "\t".join(fields) + "\n"
                    out.write(line if line.endswith("\n") else line + "\n")


def _mv_gene_matrix(out_dir):
    """Move gene_count_matrix.csv from CWD into out_dir if prepDE left it there."""
    src = Path("gene_count_matrix.csv")
    if src.exists():
        dst = out_dir / src.name
        shutil.move(str(src), str(dst))
        print(f"Moved gene_count_matrix.csv → {dst}", flush=True)


def require_file(path, label):
    if not Path(path).exists():
        sys.exit(f"ERROR: {label} does not exist: {path}")


def build_parser():
    ap = argparse.ArgumentParser(
        description=(
            "Evaluate lncRNA support from transcript counts, write summary/kill lists, "
            "and use AGAT to remove unsupported GFF3 entries."
        )
    )

    ap.add_argument("--gff3", required=True,
                    help="lncRNA GFF3 (FEELnc output). Used for filtering and AGAT kill-list removal.")
    ap.add_argument("--braker-gff3", default=None,
                    help="BRAKER4 protein-coding GFF3. When provided, combined with --gff3 before RNA mapping "
                         "so reads are quantified against both protein-coding and lncRNA genes. "
                         "Combined file is written to <out-prefix>.combined_annotation.gff3.")
    ap.add_argument("--samples", required=True,
                    help="Sample metadata TSV with sample and depth_class columns; depth_class is low or normal.")
    ap.add_argument("--out-prefix", required=True,
                    help="Output prefix.")

    ap.add_argument("--min-low", type=float, default=1,
                    help="Minimum transcript count in a low-depth sample. Default: 1.")
    ap.add_argument("--min-normal", type=float, default=5,
                    help="Minimum transcript count in a normal-depth sample. Default: 5.")

    ap.add_argument("--genome-fasta", default=None,
                    help="Genome FASTA. Required when --isoseq-reads-dir or --short-reads-dir is used.")
    ap.add_argument("--isoseq-reads-dir", default=None,
                    help="Directory of polished IsoSeq FASTA/FASTQ files. "
                         "Only samples listed as 'low' in --samples are processed.")
    ap.add_argument("--short-reads-dir", default=None,
                    help="Directory of paired Illumina FASTQ files. "
                         "Only samples listed as 'normal' in --samples are processed.")
    ap.add_argument("--rna-analysis-env", default=None,
                    help="Conda environment name for run_rna_analysis.py.")
    ap.add_argument("--rna-threads", type=int, default=16,
                    help="Threads for STAR/minimap2/StringTie. Default: 16.")

    ap.add_argument("--agat-env", required=True,
                    help="Conda environment name containing AGAT, e.g. agat or assembly_annotation.")
    ap.add_argument("--conda-exe", default="conda",
                    help="Conda executable used for AGAT and optional RNA mapping envs. Default: conda")

    return ap


def main():
    args = build_parser().parse_args()

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    require_file(args.gff3, "lncRNA GFF3")
    require_file(args.samples, "sample metadata")
    sample_class = read_sample_table(args.samples)

    low_samples    = [s for s, c in sample_class.items() if c == "low"]
    normal_samples = [s for s, c in sample_class.items() if c == "normal"]

    # --- deduplicate lncRNA against BRAKER4, then build combined annotation ---
    lncrna_for_filtering = args.gff3
    combined_gff3        = None
    combined_gtf         = None

    if args.braker_gff3:
        require_file(args.braker_gff3, "BRAKER4 GFF3")

        braker_ids = collect_feature_ids(args.braker_gff3)
        print(f"Collected {len(braker_ids)} BRAKER4 feature IDs", flush=True)

        dedup_lnc_gff3 = str(out_prefix) + ".lncRNA.no_braker_duplicates.gff3"
        duplicate_tx   = write_lncRNA_without_braker_duplicates(
            args.gff3, braker_ids, dedup_lnc_gff3
        )
        print(f"Removed {len(duplicate_tx)} FEELnc transcript(s) whose IDs duplicate BRAKER4 models",
              flush=True)
        print(f"Duplicate-cleaned lncRNA GFF3: {dedup_lnc_gff3}", flush=True)
        lncrna_for_filtering = dedup_lnc_gff3

        combined_gff3 = str(out_prefix) + ".combined_annotation.gff3"
        combine_gff3(lncrna_for_filtering, args.braker_gff3, combined_gff3)
        print(f"Combined annotation GFF3: {combined_gff3}", flush=True)

    # --- RNA analysis ---
    rna_script = str(Path(__file__).parent / "run_rna_analysis.py")
    count_paths = []

    if args.isoseq_reads_dir or args.short_reads_dir:
        if not args.rna_analysis_env:
            sys.exit("ERROR: --rna-analysis-env is required when using --isoseq-reads-dir or --short-reads-dir")
        if not args.genome_fasta:
            sys.exit("ERROR: --genome-fasta is required when using --isoseq-reads-dir or --short-reads-dir")
        require_file(rna_script, "run_rna_analysis.py")
        require_file(args.genome_fasta, "genome FASTA")

        annotation_source = combined_gff3 if combined_gff3 else lncrna_for_filtering
        combined_gtf = str(out_prefix) + ".combined_annotation.gtf"
        if not Path(combined_gtf).exists():
            run_gff2gtf(annotation_source, combined_gtf, args.agat_env, args.conda_exe)
        else:
            print(f"GTF already exists, skipping conversion: {combined_gtf}", flush=True)

    if args.isoseq_reads_dir:
        if not low_samples:
            sys.exit("ERROR: --isoseq-reads-dir provided but no 'low' samples found in --samples")
        require_file(args.isoseq_reads_dir, "isoseq reads dir")
        isoseq_out    = str(out_prefix) + "_rna_isoseq"
        isoseq_counts = str(Path(isoseq_out) / "transcript_counts" / "transcript_count_matrix.csv")
        run_rna_pipeline(
            script=rna_script, env=args.rna_analysis_env,
            reads_dir=args.isoseq_reads_dir, genome_fasta=args.genome_fasta,
            annotation_gtf=combined_gtf, out_dir=isoseq_out,
            mode="isoseq", threads=args.rna_threads, lowthroughput=True,
            conda_exe=args.conda_exe, sample_names=low_samples,
        )
        _mv_gene_matrix(Path(isoseq_out))
        count_paths.append(isoseq_counts)

    if args.short_reads_dir:
        if not normal_samples:
            sys.exit("ERROR: --short-reads-dir provided but no 'normal' samples found in --samples")
        require_file(args.short_reads_dir, "short reads dir")
        illumina_out    = str(out_prefix) + "_rna_illumina"
        illumina_counts = str(Path(illumina_out) / "transcript_counts" / "transcript_count_matrix.csv")
        run_rna_pipeline(
            script=rna_script, env=args.rna_analysis_env,
            reads_dir=args.short_reads_dir, genome_fasta=args.genome_fasta,
            annotation_gtf=combined_gtf, out_dir=illumina_out,
            mode="short-read-RNA", threads=args.rna_threads, lowthroughput=False,
            conda_exe=args.conda_exe, sample_names=normal_samples,
        )
        _mv_gene_matrix(Path(illumina_out))
        count_paths.append(illumina_counts)

    if not count_paths:
        sys.exit("ERROR: --isoseq-reads-dir or --short-reads-dir is required")
    if len(count_paths) == 1:
        counts_path = count_paths[0]
    else:
        counts_path = str(out_prefix) + ".merged_transcript_counts.csv"
        merge_count_matrices(count_paths, counts_path)

    count_matrix, count_samples = read_count_matrix(counts_path)

    missing = sorted(set(sample_class) - set(count_samples))
    if missing:
        sys.exit("ERROR: samples missing from count matrix: " + ",".join(missing))

    gene_to_tx, lnc_genes = read_gff3_relationships(lncrna_for_filtering)

    gene_keep, tx_keep, rows = classify_lnc_genes(
        gene_to_tx=gene_to_tx,
        lnc_genes=lnc_genes,
        counts=count_matrix,
        sample_class=sample_class,
        min_low=args.min_low,
        min_normal=args.min_normal,
    )

    out_summary = str(out_prefix) + ".lncRNA_filter_summary.tsv"
    out_gene_kill = str(out_prefix) + ".unsupported_lncRNA_gene_ids.txt"
    out_tx_kill   = str(out_prefix) + ".unsupported_lncRNA_transcript_ids.txt"
    out_kill      = str(out_prefix) + ".lncRNA_kill_list.txt"
    out_gff3      = str(out_prefix) + ".cleaned_lncRNA.gff3"

    # Genes whose every transcript is below threshold — remove the whole gene entry.
    unsupported_genes = set(lnc_genes) - set(gene_keep)

    # All transcripts below threshold (reference file, superset of what goes to AGAT).
    all_lnc_txs = {tx for gene_id in lnc_genes for tx in gene_to_tx.get(gene_id, set())}
    unsupported_txs = all_lnc_txs - set(tx_keep)

    # AGAT kill list (mixed):
    #   • gene IDs for genes with zero supported transcripts → AGAT removes gene + all descendants
    #   • transcript IDs for transcripts from partially-kept genes → AGAT removes transcript + exons only,
    #     leaving the gene entry and its surviving transcripts intact
    partial_kill_txs = {
        tx for gene_id in gene_keep
        for tx in gene_to_tx.get(gene_id, set())
        if tx not in tx_keep
    }
    agat_kill = unsupported_genes | partial_kill_txs

    write_summary(rows, out_summary)
    write_id_list(unsupported_genes, out_gene_kill)
    write_id_list(unsupported_txs,   out_tx_kill)
    write_id_list(agat_kill,          out_kill)

    run_agat_kill_filter(
        input_gff3=lncrna_for_filtering,
        kill_list=out_kill,
        out_gff3=out_gff3,
        agat_env=args.agat_env,
        conda_exe=args.conda_exe,
    )

    print("DONE", flush=True)
    print(f"Input lncRNA genes:         {len(lnc_genes)}", flush=True)
    print(f"Kept lncRNA genes:          {len(gene_keep)}", flush=True)
    print(f"Kept transcripts:           {len(tx_keep)}", flush=True)
    print(f"Removed genes (no support): {len(unsupported_genes)}", flush=True)
    print(f"Removed transcripts (partial genes): {len(partial_kill_txs)}", flush=True)
    if combined_gff3:
        print(f"Combined annotation GFF3:   {combined_gff3}", flush=True)
    if combined_gtf:
        print(f"Combined annotation GTF:    {combined_gtf}", flush=True)
    print(f"Count matrix used:          {counts_path}", flush=True)
    print(f"AGAT env:                   {args.agat_env}", flush=True)
    print(f"Summary:                    {out_summary}", flush=True)
    print(f"Unsupported gene IDs:       {out_gene_kill}", flush=True)
    print(f"Unsupported transcript IDs: {out_tx_kill}", flush=True)
    print(f"AGAT kill list:             {out_kill}", flush=True)
    print(f"Cleaned GFF3:               {out_gff3}", flush=True)


if __name__ == "__main__":
    main() 