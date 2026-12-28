#!/usr/bin/env python3
"""
lncRNA_filter_evaluate.py

Full pipeline: combine lncRNA + BRAKER4 GFF3 → convert to GTF → run RNA analysis
(isoseq and/or short-read modes) → merge count matrices → classify lncRNA genes by
expression support → write kill lists → AGAT GFF3 filtering.
"""

import argparse
import csv
import glob
import gzip
import math
import re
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
    Read sample metadata TSV: sample<TAB>read_type (longread or shortread).
    A header row with 'sample' and 'read_type' columns is optional.
    Returns {sample: read_type}.
    """
    sample_type = {}

    with open_text(path) as fh:
        rows = [line.rstrip("\n") for line in fh if line.strip() and not line.startswith("#")]

    if not rows:
        sys.exit("ERROR: no samples found in sample table")

    first = rows[0].split("\t")
    lower_first = [x.strip().lower() for x in first]

    if "sample" in lower_first and "read_type" in lower_first:
        sample_i = lower_first.index("sample")
        class_i = lower_first.index("read_type")
        data_rows = rows[1:]
    else:
        sample_i, class_i = 0, 1
        data_rows = rows

    for line in data_rows:
        fields = line.split("\t")
        if len(fields) <= max(sample_i, class_i):
            sys.exit(f"ERROR: sample table row has too few columns: {line}")

        sample = fields[sample_i].strip()
        read_type = fields[class_i].strip().lower()

        if not sample:
            sys.exit(f"ERROR: empty sample name in sample table: {line}")
        if read_type not in {"longread", "shortread"}:
            sys.exit(f"ERROR: read_type must be longread or shortread: {line}")

        sample_type[sample] = read_type

    if not sample_type:
        sys.exit("ERROR: no valid samples found in sample table")

    return sample_type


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


def classify_lnc_genes(gene_to_tx, lnc_genes, counts, sample_type, min_longread, min_shortread):
    """Evaluate transcript support, then summarize support at lncRNA gene level."""
    gene_keep = set()
    tx_keep = set()
    rows = []

    longread_samples = [s for s, c in sample_type.items() if c == "longread"]
    shortread_samples = [s for s, c in sample_type.items() if c == "shortread"]

    for gene_id in sorted(lnc_genes):
        txs = sorted(gene_to_tx.get(gene_id, []))
        kept_txs = []
        longread_hit = False
        shortread_hit = False
        best_count = 0.0

        for tx_id in txs:
            tx_counts = counts.get(tx_id, {})

            longread_ok = any(tx_counts.get(s, 0.0) >= min_longread for s in longread_samples)
            shortread_ok = any(tx_counts.get(s, 0.0) >= min_shortread for s in shortread_samples)

            if tx_counts:
                best_count = max(best_count, max(tx_counts.get(s, 0.0) for s in sample_type))

            if longread_ok or shortread_ok:
                kept_txs.append(tx_id)
                tx_keep.add(tx_id)

            longread_hit = longread_hit or longread_ok
            shortread_hit = shortread_hit or shortread_ok

        if kept_txs:
            gene_keep.add(gene_id)

        if longread_hit and shortread_hit:
            category = "both_longread_and_shortread"
        elif longread_hit:
            category = "longread_only"
        elif shortread_hit:
            category = "shortread_only"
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
            "longread_supported_flag": int(longread_hit),
            "shortread_supported_flag": int(shortread_hit),
            "category": category,
            "decision": "kept" if gene_id in gene_keep else "dropped",
        })

    return gene_keep, tx_keep, rows


def _ratio(n, total):
    return "0" if total == 0 else f"{n / total:.6f}"


def write_summary(rows, out_tsv, n_longread_samples, n_shortread_samples):
    """n_longread_samples/n_shortread_samples are how many samples of each read type were
    actually used — surfaced in the header so a 0 count for e.g. shortread_only reads as
    "no shortread samples were given" rather than "shortread samples were given and found
    nothing" when running a longread-only or shortread-only evaluation."""
    total = len(rows)
    counts = Counter(r["category"] for r in rows)

    with open(out_tsv, "w", newline="") as out:
        out.write(
            "#summary"
            "\tcount_kind=coverage_derived_estimate_not_observed_reads"
            f"\ttotal_lncRNA_genes={total}"
            f"\tlongread_samples={n_longread_samples}"
            f"\tshortread_samples={n_shortread_samples}"
            f"\tno_reads_mapped={counts['no_reads_mapped']}"
            f"\tno_reads_mapped_ratio={_ratio(counts['no_reads_mapped'], total)}"
            f"\tlongread_only={counts['longread_only']}"
            f"\tlongread_only_ratio={_ratio(counts['longread_only'], total)}"
            f"\tshortread_only={counts['shortread_only']}"
            f"\tshortread_only_ratio={_ratio(counts['shortread_only'], total)}"
            f"\tboth_longread_and_shortread={counts['both_longread_and_shortread']}"
            f"\tboth_longread_and_shortread_ratio={_ratio(counts['both_longread_and_shortread'], total)}"
            f"\tbelow_threshold={counts['below_threshold']}"
            f"\tbelow_threshold_ratio={_ratio(counts['below_threshold'], total)}"
            "\n"
        )

        fields = [
            "gene_id",
            "n_transcripts",
            "n_kept_transcripts",
            "kept_transcripts",
            "best_count",
            "longread_supported_flag",
            "shortread_supported_flag",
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
                     out_dir, mode, threads, lowthroughput, conda_exe, sample_names=None,
                     read_lengths=None):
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
        "--prepde-read-lengths", str(read_lengths),
        "--threads", str(threads),
    ]
    if lowthroughput:
        cmd.append("--lowthroughput")
    if sample_names:
        cmd += ["--sample-names"] + list(sample_names)
    print(f"Running RNA analysis ({mode}):", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def merge_count_matrices(paths, out_path):
    """Merge prepDE matrices column-wise, preserving their gene/transcript ID header."""
    all_samples = []
    all_data = {}
    if not paths:
        raise ValueError('No count matrices supplied')

    for path in paths:
        with open_text(path) as fh:
            first = fh.readline()
            delimiter = "," if first.count(",") > first.count("\t") else "\t"
            fh.seek(0) #skip header line
            reader = csv.reader(fh, delimiter=delimiter)
            header = next(reader)
            if not all_samples:
                id_header = header[0]
            elif header[0] != id_header:
                raise ValueError('Cannot merge gene and transcript matrices')
            samples = [x.strip().strip('"') for x in header[1:]]
            if not samples or not all(samples) or len(set(all_samples + samples)) != len(all_samples) + len(samples):
                raise ValueError(f'Duplicate or missing sample columns in {path}')
            all_samples.extend(samples)
            seen = set()
            for cols in reader:
                if not cols:
                    continue
                tx_id = cols[0].strip().strip('"')
                if not tx_id:
                    continue
                if tx_id in seen or len(cols) != len(header):
                    raise ValueError(f'Duplicate ID or incomplete row in {path}: {tx_id}')
                seen.add(tx_id)
                if tx_id not in all_data:
                    all_data[tx_id] = {}
                for sample, value in zip(samples, cols[1:]):
                    try:
                        all_data[tx_id][sample] = float(value)
                        if not math.isfinite(all_data[tx_id][sample]) or all_data[tx_id][sample] < 0:
                            raise ValueError('Counts must be finite and non-negative')
                    except ValueError:
                        sys.exit(f"ERROR: non-numeric value in count matrix {path!r} for "
                                 f"transcript {tx_id!r}, sample {sample!r}: {value!r}")

    with open(out_path, "w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow([id_header] + all_samples)
        for tx_id in sorted(all_data):
            writer.writerow([tx_id] + [all_data[tx_id].get(s, 0.0) for s in all_samples])

    print(f"Merged {len(paths)} count matrices → {len(all_data)} IDs, "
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


def compute_genome_sa_index_nbases(fasta_path):
    total = 0
    with open_text(fasta_path) as fh:
        for line in fh:
            if line.startswith(">"):
                continue
            total += len(line.strip())
    val = int(math.log2(total) / 2 - 1)
    return val if val < 14 else 14


def discover_short_read_pairs(reads_dir):
    """Replicate run_rna_analysis.py FASTQ discovery: *_R1.cleaned.fastq/fq* paired files."""
    reads_dir = Path(reads_dir)
    r1_files = sorted(
        set(list(reads_dir.glob("*1.cleaned.fastq*")) + list(reads_dir.glob("*1.cleaned.fq*")))
    )
    pairs = []
    for r1 in r1_files:
        m = re.match(
            r"^(?P<sample>.+?)(?P<mate>_R1|_1)\.cleaned\.(?P<ext>f(?:ast)?q(?:\.gz)?)$",
            r1.name,
        )
        if not m:
            print(f"Skipping unrecognized FASTQ name: {r1.name}", flush=True)
            continue
        sample = m.group("sample").replace("-", "_")
        r2 = reads_dir / f"{m.group('sample')}{m.group('mate').replace('1', '2')}.cleaned.{m.group('ext')}"
        pairs.append((sample, str(r1), str(r2) if r2.exists() else None))
    return pairs


def build_star_index_for_compare(genome_fasta, gtf_path, index_dir, threads, conda_exe, star_env):
    idx_file = Path(index_dir) / "SAindex"
    if idx_file.exists():
        print(f"STAR index exists, skipping build: {index_dir}", flush=True)
        return
    Path(index_dir).mkdir(parents=True, exist_ok=True)
    nbases = compute_genome_sa_index_nbases(genome_fasta)
    cmd = [
        conda_exe, "run", "-n", star_env,
        "STAR", "--runMode", "genomeGenerate",
        "--genomeFastaFiles", str(genome_fasta),
        "--genomeSAindexNbases", str(nbases),
        "--runThreadN", str(threads),
        "--genomeDir", str(index_dir),
        "--sjdbGTFfile", str(gtf_path),
    ]
    print("Building STAR index for comparison:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)


def run_star_no_bam(sample, r1, r2, genome_dir, out_dir, threads, conda_exe, star_env):
    """Run STAR with --outSAMtype None; produces only Log.final.out, no BAM.
    Always re-runs — never skips on existing logs — so results are never confused
    with Log.final.out files produced by the earlier run_rna_analysis count-mapping step."""
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    pref = str(Path(out_dir) / (sample + "_"))
    log_path = pref + "Log.final.out"
    cmd = [
        conda_exe, "run", "-n", star_env,
        "STAR", "--runMode", "alignReads",
        "--twopassMode", "Basic",
        "--runThreadN", str(threads),
        "--genomeDir", str(genome_dir),
        "--outSAMtype", "None",
        "--outSAMstrandField", "intronMotif",
        "--outFileNamePrefix", pref,
    ]
    reads_in = [r1, r2] if r2 else [r1]
    cmd += ["--readFilesIn"] + reads_in
    if r1.endswith(".gz"):
        cmd += ["--readFilesCommand", "zcat"]
    print(f"Running STAR (no BAM) for {sample}:", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    return log_path


def parse_star_final_log(log_path):
    """Extract unique%, multi-loci%, and unmapped-too-short% from a STAR Log.final.out."""
    result = {"unique_pct": None, "multi_pct": None, "unmapped_too_short_pct": None}
    with open(log_path) as fh:
        for line in fh:
            line = line.strip()
            if "Uniquely mapped reads %" in line:
                result["unique_pct"] = float(line.split("|")[-1].strip().rstrip("%"))
            elif "% of reads mapped to multiple loci" in line:
                result["multi_pct"] = float(line.split("|")[-1].strip().rstrip("%"))
            elif "% of reads unmapped: too short" in line:
                result["unmapped_too_short_pct"] = float(line.split("|")[-1].strip().rstrip("%"))
    return result


def collect_star_log_map(logs_dir):
    """Return {sample_name: log_path} for all Log.final.out files in a directory."""
    sample_logs = {}
    for log_path in Path(logs_dir).glob("*Log.final.out"):
        sample = re.sub(r"_(?:2pass)?Log\.final\.out$", "", log_path.name)
        sample_logs[sample] = str(log_path)
    return sample_logs


def write_mapping_rate_comparison(rows, out_path):
    fields = [
        "sample",
        "braker_only_unique_pct",
        "clean_lncRNA_plus_braker_unique_pct",
        "unique_pct_difference",
        "braker_only_multi_pct",
        "clean_lncRNA_plus_braker_multi_pct",
        "multi_pct_difference",
        "braker_only_unmapped_too_short_pct",
        "clean_lncRNA_plus_braker_unmapped_too_short_pct",
        "unmapped_too_short_pct_difference",
    ]
    with open(out_path, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote mapping rate comparison TSV: {out_path}", flush=True)


def build_kill_lists_and_clean_gff3(label, gene_keep, tx_keep, lnc_genes, gene_to_tx,
                                     lncrna_for_filtering, out_prefix, agat_env, conda_exe):
    """Write kill lists + run AGAT to produce one cleaned GFF3 for one support
    definition (label = 'or_support' or 'and_support'; label = '' for a single-variant
    run — e.g. longread-only or shortread-only — where there's no OR/AND distinction to
    make, so the plain unsuffixed names from before the OR/AND split are used)."""
    unsupported_genes = set(lnc_genes) - set(gene_keep)

    all_lnc_txs = {tx for gene_id in lnc_genes for tx in gene_to_tx.get(gene_id, set())}
    unsupported_txs = all_lnc_txs - set(tx_keep)

    partial_kill_txs = {
        tx for gene_id in gene_keep
        for tx in gene_to_tx.get(gene_id, set())
        if tx not in tx_keep
    }
    agat_kill = unsupported_genes | partial_kill_txs

    suffix = f".{label}" if label else ""
    out_gene_kill = f"{out_prefix}.unsupported_lncRNA_gene_ids{suffix}.txt"
    out_tx_kill   = f"{out_prefix}.unsupported_lncRNA_transcript_ids{suffix}.txt"
    out_kill      = f"{out_prefix}.lncRNA_kill_list{suffix}.txt"
    out_gff3      = f"{out_prefix}.cleaned_lncRNA{suffix}.gff3"

    write_id_list(unsupported_genes, out_gene_kill)
    write_id_list(unsupported_txs,   out_tx_kill)
    write_id_list(agat_kill,          out_kill)

    run_agat_kill_filter(
        input_gff3=lncrna_for_filtering,
        kill_list=out_kill,
        out_gff3=out_gff3,
        agat_env=agat_env,
        conda_exe=conda_exe,
    )

    return {
        "label": label,
        "out_gene_kill": out_gene_kill,
        "out_tx_kill": out_tx_kill,
        "out_kill": out_kill,
        "out_gff3": out_gff3,
        "unsupported_genes": unsupported_genes,
        "partial_kill_txs": partial_kill_txs,
    }


def _format_pct(stats, key):
    v = stats.get(key)
    return "NA" if v is None else f"{v:.4f}"


def _format_pct_diff(a_stats, b_stats, key):
    a = a_stats.get(key)
    b = b_stats.get(key)
    return "NA" if (a is None or b is None) else f"{b - a:.4f}"


def run_mapping_comparison(label, cleaned_gff3, out_prefix, braker_gff3, genome_fasta,
                            short_reads_dir, braker_star_logs_dir, rna_threads,
                            agat_env, rna_analysis_env, conda_exe):
    """Combine cleaned_gff3 + BRAKER, build a STAR index, remap all short reads, and
    compare unique/multi/unmapped-too-short % against BRAKER-only STAR logs.

    Runs once per support-definition label ('or_support'/'and_support') so the two
    comparisons never share an output tree. label='' (single-variant run) reverts to
    the plain unsuffixed names from before the OR/AND split.
    """
    tag = f"_{label}" if label else ""
    compare_dir  = f"{out_prefix}_mapping_compare_clean_lncRNA{tag}_braker"
    compare_gff3 = f"{out_prefix}.compare_clean_lncRNA{tag}_braker.gff3"
    compare_gtf  = f"{out_prefix}.compare_clean_lncRNA{tag}_braker.gtf"

    if not Path(compare_gff3).exists():
        combine_gff3(cleaned_gff3, braker_gff3, compare_gff3)
        print(f"Compare GFF3{f' ({label})' if label else ''}: {compare_gff3}", flush=True)
    else:
        print(f"Compare GFF3 exists, skipping: {compare_gff3}", flush=True)

    if not Path(compare_gtf).exists():
        run_gff2gtf(compare_gff3, compare_gtf, agat_env, conda_exe)
    else:
        print(f"Compare GTF exists, skipping: {compare_gtf}", flush=True)

    compare_index = str(Path(compare_dir) / "STAR_index")
    build_star_index_for_compare(
        genome_fasta=genome_fasta,
        gtf_path=compare_gtf,
        index_dir=compare_index,
        threads=rna_threads,
        conda_exe=conda_exe,
        star_env=rna_analysis_env,
    )

    all_pairs = discover_short_read_pairs(short_reads_dir)
    if not all_pairs:
        print(f"WARNING: no short-read FASTQ pairs found; skipping mapping rate comparison"
              f"{f' ({label})' if label else ''}.", flush=True)
        return None

    new_log_map = {}
    for sample, r1, r2 in all_pairs:
        log_path = run_star_no_bam(
            sample=sample, r1=r1, r2=r2,
            genome_dir=compare_index,
            out_dir=compare_dir,
            threads=rna_threads,
            conda_exe=conda_exe,
            star_env=rna_analysis_env,
        )
        new_log_map[sample] = log_path

    braker_log_map = collect_star_log_map(braker_star_logs_dir)
    if not braker_log_map:
        print(f"WARNING: no Log.final.out files found in {braker_star_logs_dir}; skipping"
              f"{f' ({label})' if label else ''}.", flush=True)
        return None

    rows = []
    for sample in sorted(set(braker_log_map) | set(new_log_map)):
        bs = parse_star_final_log(braker_log_map[sample]) if sample in braker_log_map else {}
        ns = parse_star_final_log(new_log_map[sample])    if sample in new_log_map    else {}
        rows.append({
            "sample":                                            sample,
            "braker_only_unique_pct":                            _format_pct(bs, "unique_pct"),
            "clean_lncRNA_plus_braker_unique_pct":               _format_pct(ns, "unique_pct"),
            "unique_pct_difference":                             _format_pct_diff(bs, ns, "unique_pct"),
            "braker_only_multi_pct":                             _format_pct(bs, "multi_pct"),
            "clean_lncRNA_plus_braker_multi_pct":                _format_pct(ns, "multi_pct"),
            "multi_pct_difference":                              _format_pct_diff(bs, ns, "multi_pct"),
            "braker_only_unmapped_too_short_pct":                _format_pct(bs, "unmapped_too_short_pct"),
            "clean_lncRNA_plus_braker_unmapped_too_short_pct":   _format_pct(ns, "unmapped_too_short_pct"),
            "unmapped_too_short_pct_difference":                 _format_pct_diff(bs, ns, "unmapped_too_short_pct"),
        })

    out_comparison = f"{out_prefix}.mapping_rate_comparison{f'.{label}' if label else ''}.tsv"
    write_mapping_rate_comparison(rows, out_comparison)
    return out_comparison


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
                    help="Sample metadata TSV with sample and read_type columns; read_type is longread or shortread.")
    ap.add_argument("--out-prefix", required=True,
                    help="Output prefix.")

    ap.add_argument("--min-longread", type=float, default=1,
                    help="Minimum coverage-derived count estimate in an IsoSeq sample, not observed supporting reads. Default: 1.")
    ap.add_argument("--min-shortread", type=float, default=5,
                    help="Minimum coverage-derived count estimate in an Illumina sample. Default: 5.")
    ap.add_argument('--longread-read-lengths', default=None,
                    help='Per-sample mean-length TSV, or auto to measure complete input libraries.')
    ap.add_argument('--shortread-read-lengths', default=None,
                    help='Per-sample mean-length TSV (sample/mean_read_length or sample/avg_len), or auto.')
    ap.add_argument('--count-matrices', nargs='+', default=None,
                    help='Filter using regenerated prepDE matrices without mapping; omit read-directory options.')

    ap.add_argument("--genome-fasta", default=None,
                    help="Genome FASTA. Required when --isoseq-reads-dir or --short-reads-dir is used.")
    ap.add_argument("--isoseq-reads-dir", default=None,
                    help="Directory of polished IsoSeq FASTA/FASTQ files. "
                         "Only samples listed as 'longread' in --samples are processed. "
                         "May be used alone (longread-only run, no --short-reads-dir) — --samples "
                         "then only needs 'longread' rows, and 'and_support' (needs both longread and "
                         "shortread evidence) will end up empty.")
    ap.add_argument("--short-reads-dir", default=None,
                    help="Directory of paired Illumina FASTQ files. "
                         "Only samples listed as 'shortread' in --samples are processed. "
                         "May be used alone (shortread-only run, no --isoseq-reads-dir) — --samples "
                         "then only needs 'shortread' rows, and 'and_support' (needs both longread and "
                         "shortread evidence) will end up empty.")
    ap.add_argument("--rna-analysis-env", default=None,
                    help="Conda environment name for run_rna_analysis.py.")
    ap.add_argument("--rna-threads", type=int, default=16,
                    help="Threads for STAR/minimap2/StringTie. Default: 16.")

    ap.add_argument("--braker-star-logs-dir", default=None,
                    help="Directory containing BRAKER-only STAR Log.final.out files. "
                         "Only used for the STAR mapping-rate comparison, which additionally requires "
                         "--braker-gff3, --short-reads-dir, --rna-analysis-env, and --genome-fasta. "
                         "The comparison is skipped (with a message) if any of these are missing — "
                         "e.g. when running with only low-depth/isoseq samples and no short reads.")

    ap.add_argument("--agat-env", required=True,
                    help="Conda environment name containing AGAT, e.g. agat or assembly_annotation.")
    ap.add_argument("--conda-exe", default="conda",
                    help="Conda executable used for AGAT and optional RNA mapping envs. Default: conda")

    return ap


def main():
    args = build_parser().parse_args()
    if args.count_matrices and (args.isoseq_reads_dir or args.short_reads_dir):
        sys.exit('ERROR: --count-matrices cannot be combined with read directories')
    if ((args.isoseq_reads_dir and not args.longread_read_lengths) or
            (args.short_reads_dir and not args.shortread_read_lengths)):
        sys.exit('ERROR: provide per-sample read lengths or auto for each requested read type')

    out_prefix = Path(args.out_prefix)
    out_prefix.parent.mkdir(parents=True, exist_ok=True)

    require_file(args.gff3, "lncRNA GFF3")
    require_file(args.samples, "sample metadata")
    sample_type = read_sample_table(args.samples)

    longread_samples = [s for s, c in sample_type.items() if c == "longread"]
    shortread_samples = [s for s, c in sample_type.items() if c == "shortread"]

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
    count_paths = args.count_matrices or []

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
        if not longread_samples:
            sys.exit("ERROR: --isoseq-reads-dir provided but no 'longread' samples found in --samples")
        require_file(args.isoseq_reads_dir, "isoseq reads dir")
        isoseq_out    = str(out_prefix) + "_rna_isoseq"
        isoseq_counts = str(Path(isoseq_out) / "transcript_counts" / "transcript_count_matrix.csv")
        run_rna_pipeline(
            script=rna_script, env=args.rna_analysis_env,
            reads_dir=args.isoseq_reads_dir, genome_fasta=args.genome_fasta,
            annotation_gtf=combined_gtf, out_dir=isoseq_out,
            mode="isoseq", threads=args.rna_threads, lowthroughput=True,
            conda_exe=args.conda_exe, sample_names=longread_samples,
            read_lengths=args.longread_read_lengths,
        )
        _mv_gene_matrix(Path(isoseq_out))
        count_paths.append(isoseq_counts)

    if args.short_reads_dir:
        if not shortread_samples:
            sys.exit("ERROR: --short-reads-dir provided but no 'shortread' samples found in --samples")
        require_file(args.short_reads_dir, "short reads dir")
        illumina_out    = str(out_prefix) + "_rna_illumina"
        illumina_counts = str(Path(illumina_out) / "transcript_counts" / "transcript_count_matrix.csv")
        run_rna_pipeline(
            script=rna_script, env=args.rna_analysis_env,
            reads_dir=args.short_reads_dir, genome_fasta=args.genome_fasta,
            annotation_gtf=combined_gtf, out_dir=illumina_out,
            mode="short-read-RNA", threads=args.rna_threads, lowthroughput=False,
            conda_exe=args.conda_exe, sample_names=shortread_samples,
            read_lengths=args.shortread_read_lengths,
        )
        _mv_gene_matrix(Path(illumina_out))
        count_paths.append(illumina_counts)

    if not count_paths:
        sys.exit("ERROR: provide read directories or --count-matrices")
    if len(count_paths) == 1:
        counts_path = count_paths[0]
    else:
        counts_path = str(out_prefix) + ".merged_transcript_counts.csv"
        merge_count_matrices(count_paths, counts_path)

    count_matrix, count_samples = read_count_matrix(counts_path)

    missing = sorted(set(sample_type) - set(count_samples))
    if missing:
        sys.exit("ERROR: samples missing from count matrix: " + ",".join(missing))

    gene_to_tx, lnc_genes = read_gff3_relationships(lncrna_for_filtering)

    gene_keep, tx_keep, rows = classify_lnc_genes(
        gene_to_tx=gene_to_tx,
        lnc_genes=lnc_genes,
        counts=count_matrix,
        sample_type=sample_type,
        min_longread=args.min_longread,
        min_shortread=args.min_shortread,
    )

    # Stricter support definition: gene must have longread AND shortread support (a subset
    # of gene_keep/tx_keep, which only require longread OR shortread).
    and_gene_keep = {r["gene_id"] for r in rows if r["category"] == "both_longread_and_shortread"}
    and_tx_keep = {tx for g in and_gene_keep for tx in gene_to_tx.get(g, set()) if tx in tx_keep}

    # and_support needs evidence from both read types — with only one type present,
    # 'category' can never be "both_longread_and_shortread", so it would always come out empty.
    # Skip generating it entirely rather than writing out empty/meaningless files.
    have_both_classes = bool(longread_samples) and bool(shortread_samples)

    out_summary = str(out_prefix) + ".lncRNA_filter_summary.tsv"
    write_summary(rows, out_summary, len(longread_samples), len(shortread_samples))

    # With both read types present there's a real OR-vs-AND distinction to make, so both
    # get suffixed names. With only one read type, OR degenerates to "the only filter" and
    # AND is impossible — so just use the plain unsuffixed names from before the split.
    or_result = build_kill_lists_and_clean_gff3(
        label="or_support" if have_both_classes else "", gene_keep=gene_keep, tx_keep=tx_keep,
        lnc_genes=lnc_genes, gene_to_tx=gene_to_tx,
        lncrna_for_filtering=lncrna_for_filtering, out_prefix=out_prefix,
        agat_env=args.agat_env, conda_exe=args.conda_exe,
    )
    and_result = None
    if have_both_classes:
        and_result = build_kill_lists_and_clean_gff3(
            label="and_support", gene_keep=and_gene_keep, tx_keep=and_tx_keep,
            lnc_genes=lnc_genes, gene_to_tx=gene_to_tx,
            lncrna_for_filtering=lncrna_for_filtering, out_prefix=out_prefix,
            agat_env=args.agat_env, conda_exe=args.conda_exe,
        )
    results = [r for r in (or_result, and_result) if r is not None]

    # --- STAR mapping-rate comparison (optional: needs short-read + BRAKER evidence;
    #     skipped for a longread-only run since it has no short reads to remap) ---
    _cmp_missing = []
    if not args.braker_gff3:           _cmp_missing.append("--braker-gff3")
    if not args.short_reads_dir:       _cmp_missing.append("--short-reads-dir")
    if not args.rna_analysis_env:      _cmp_missing.append("--rna-analysis-env")
    if not args.genome_fasta:          _cmp_missing.append("--genome-fasta")
    if not args.braker_star_logs_dir:  _cmp_missing.append("--braker-star-logs-dir")

    comparisons = {}
    if not _cmp_missing:
        for result in results:
            comparisons[result["label"]] = run_mapping_comparison(
                label=result["label"],
                cleaned_gff3=result["out_gff3"],
                out_prefix=out_prefix,
                braker_gff3=args.braker_gff3,
                genome_fasta=args.genome_fasta,
                short_reads_dir=args.short_reads_dir,
                braker_star_logs_dir=args.braker_star_logs_dir,
                rna_threads=args.rna_threads,
                agat_env=args.agat_env,
                rna_analysis_env=args.rna_analysis_env,
                conda_exe=args.conda_exe,
            )

    print("DONE", flush=True)
    print(f"Input lncRNA genes:              {len(lnc_genes)}", flush=True)
    if have_both_classes:
        print(f"Kept lncRNA genes (OR):          {len(gene_keep)}", flush=True)
        print(f"Kept transcripts (OR):           {len(tx_keep)}", flush=True)
        print(f"Kept lncRNA genes (AND):         {len(and_gene_keep)}", flush=True)
        print(f"Kept transcripts (AND):          {len(and_tx_keep)}", flush=True)
    else:
        print(f"Kept lncRNA genes:                {len(gene_keep)}", flush=True)
        print(f"Kept transcripts:                 {len(tx_keep)}", flush=True)
    if combined_gff3:
        print(f"Combined annotation GFF3:        {combined_gff3}", flush=True)
    if combined_gtf:
        print(f"Combined annotation GTF:         {combined_gtf}", flush=True)
    print(f"Count matrix used:               {counts_path}", flush=True)
    print(f"AGAT env:                        {args.agat_env}", flush=True)
    print(f"Summary:                         {out_summary}", flush=True)
    _print_tag = {"or_support": "[OR] ", "and_support": "[AND] "}
    for result in results:
        label = result["label"]
        tag = _print_tag.get(label, "")
        print(f"{tag}Removed genes (no support):           {len(result['unsupported_genes'])}", flush=True)
        print(f"{tag}Removed transcripts (partial genes):  {len(result['partial_kill_txs'])}", flush=True)
        print(f"{tag}Unsupported gene IDs:       {result['out_gene_kill']}", flush=True)
        print(f"{tag}Unsupported transcript IDs: {result['out_tx_kill']}", flush=True)
        print(f"{tag}AGAT kill list:             {result['out_kill']}", flush=True)
        print(f"{tag}Cleaned GFF3:               {result['out_gff3']}", flush=True)
        if comparisons.get(label):
            print(f"{tag}Mapping rate comparison:    {comparisons[label]}", flush=True)


if __name__ == "__main__":
    main()
