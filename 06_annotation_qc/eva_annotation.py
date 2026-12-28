#!/usr/bin/env python3
import os
import re
import sys
import math
import subprocess
import argparse
import statistics
import pandas as pd
import matplotlib.pyplot as plt
from collections import Counter

# -----------------------------------------------------------------------
# Utility: Parse GFF attributes
# -----------------------------------------------------------------------
def parse_attributes(attr_str):
    """Parse GFF attributes in the form key=value;... and return a dict."""
    attrs = {}
    attr_str = attr_str.strip().rstrip(';')
    if not attr_str:
        return attrs
    for kv in attr_str.split(';'):
        kv = kv.strip()
        if '=' in kv:
            key, val = kv.split('=', 1)
            attrs[key] = val
    return attrs



# Backward-compatible alias (some helper code expects this name)
def _parse_gff_attributes(attr_str):
    return parse_attributes(attr_str)

# -----------------------------------------------------------------------
# Utility: Build protein_id -> gene_id mapping from an NCBI/RefSeq GFF3
# -----------------------------------------------------------------------
def _normalize_gff_id(raw_id):
    """Strip common NCBI prefixes (gene-/rna-) from a GFF3 ID string."""
    if raw_id is None:
        return None
    raw_id = raw_id.strip()
    for prefix in ("gene-", "rna-", "mrna-", "mRNA-", "transcript-"):
        if raw_id.startswith(prefix):
            return raw_id[len(prefix):]
    return raw_id

def _split_attr_list(val):
    """Split a comma-separated GFF3 attribute value into a clean list."""
    if not val:
        return []
    return [x.strip() for x in val.split(",") if x.strip()]


def build_protein_to_gene_map_from_gff(gff_file, unresolved_out=None):
    """
    Build a mapping of protein IDs to gene labels using GFF3 parentage.

    Robust strategy:
      1) Index all feature IDs and their Parent relationships (ID -> Parent(s)).
      2) Cache gene feature labels (for type=gene).
      3) For each CDS that has a protein_id, walk up the Parent chain (BFS) until a gene is found.
         This works even when intermediate feature types are non-standard (e.g., V_gene_segment).

    Notes about NCBI/RefSeq GFF3:
      - Many CDS lines have protein_id=<XP_...> (or similar).
      - Some biological features (e.g., immunoglobulin segments) may have CDS entries WITHOUT protein_id.
        Those cannot be mapped to protein FASTA/diamond qseqid; we list them separately when
        `unresolved_out` is provided.

    Gene label priority (from the gene feature attributes):
        gene  >  locus_tag  >  Name  >  ID (normalized by stripping 'gene-')

    Args:
        gff_file (str): Path to a GFF3 file.
        unresolved_out (str|None): If provided, write a TSV listing CDS entries that:
            - have protein_id but cannot be resolved to a gene, and/or
            - lack protein_id entirely (common for special cases like rearrangement-required segments).

    Returns:
        dict: {protein_id: gene_label}
    """
    id_to_parents = {}
    id_to_type = {}
    gene_id_to_label = {}
    gene_label_to_id = {}
    # Some non-gene features carry useful labels; keep as fallback.
    id_to_geneish_label = {}

    # protein_id -> list of CDS entry dicts
    cds_by_protein = {}
    # CDS entries that do not have protein_id
    cds_missing_protein = []

    def _norm_gene_id(feat_id):
        if not feat_id:
            return feat_id
        return feat_id[5:] if feat_id.startswith("gene-") else feat_id

    def _gene_label_from_attrs(attrs, feat_id=None):
        return attrs.get("gene") or attrs.get("locus_tag") or attrs.get("Name") or _norm_gene_id(feat_id)

    with open(gff_file, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue

            seqid, source, feature_type, start, end, score, strand, phase, attr_str = parts
            attrs = _parse_gff_attributes(attr_str)

            feat_id = attrs.get("ID")
            if feat_id:
                id_to_type[feat_id] = feature_type

                parents = _split_attr_list(attrs.get("Parent"))
                if parents:
                    id_to_parents[feat_id] = parents

                # Cache any gene-ish label as fallback for intermediate nodes
                lbl = attrs.get("gene") or attrs.get("locus_tag") or attrs.get("Name")
                if lbl:
                    id_to_geneish_label[feat_id] = lbl

            # Cache gene labels (authoritative) and reverse lookup from common labels
            if feature_type == "gene" and feat_id:
                glabel = _gene_label_from_attrs(attrs, feat_id)
                gene_id_to_label[feat_id] = glabel
                for key in (attrs.get("gene"), attrs.get("locus_tag"), attrs.get("Name"), glabel, _norm_gene_id(feat_id), feat_id):
                    if key and key not in gene_label_to_id:
                        gene_label_to_id[key] = feat_id
                continue

            # CDS entries: store protein_id and parent(s)
            if feature_type == "CDS":
                protein_id = attrs.get("protein_id")
                parents = _split_attr_list(attrs.get("Parent"))
                cds_id = attrs.get("ID")

                entry = {
                    "protein_id": protein_id or "",
                    "cds_id": cds_id or "",
                    "parent_id": parents[0] if parents else "",
                    "parent_ids": parents or [],
                    "seqid": seqid,
                    "start": int(start) if start.isdigit() else start,
                    "end": int(end) if end.isdigit() else end,
                    "strand": strand,
                    "attrs_raw": attr_str,
                    "gene_attr": attrs.get("gene") or attrs.get("locus_tag") or attrs.get("Name"),
                }

                if not protein_id:
                    cds_missing_protein.append(entry)
                else:
                    cds_by_protein.setdefault(protein_id, []).append(entry)

    def _find_gene_label_from_feature(start_id):
        """
        Walk parent relationships upwards until a gene feature is found.
        Returns (gene_label, found_gene_feat_id) or (None, None).
        """
        if not start_id:
            return None, None

        q = [start_id]
        visited = set()

        while q:
            cur = q.pop(0)
            if not cur or cur in visited:
                continue
            visited.add(cur)

            # Direct gene feature
            if cur in gene_id_to_label:
                return gene_id_to_label[cur], cur

            # Sometimes gene IDs exist but weren't cached as type=gene for odd files
            if cur.startswith("gene-"):
                # Try best-effort
                return id_to_geneish_label.get(cur) or _norm_gene_id(cur), cur

            # If this node carries a gene-ish label, keep it as potential fallback but
            # continue walking to prefer an actual gene feature.
            # (We don't return immediately because intermediate nodes may have gene=, but
            # the gene feature label might be better.)
            q.extend(id_to_parents.get(cur, []))

        return None, None

    protein_to_gene = {}
    unresolved_rows = []
    unresolved_count = 0

    for protein_id, entries in cds_by_protein.items():
        gene_label = None
        gene_feat = None
        reason = None

        # Try parents from all CDS entries (some proteins have multiple CDS parts)
        parent_ids = []
        for e in entries:
            parent_ids.extend(e.get("parent_ids", []))
        # Preserve order but unique
        seen = set()
        parent_ids = [p for p in parent_ids if p and not (p in seen or seen.add(p))]

        for pid in parent_ids:
            gene_label, gene_feat = _find_gene_label_from_feature(pid)
            if gene_label:
                break

        if not gene_label:
            # Fallback: use gene-like attribute carried on CDS itself (common in NCBI GFF)
            for e in entries:
                if e.get("gene_attr"):
                    gene_label = e["gene_attr"]
                    gene_feat = gene_label_to_id.get(gene_label)
                    if not gene_feat and gene_label and not str(gene_label).startswith("gene-"):
                        gene_feat = f"gene-{gene_label}"
                    reason = "Used CDS gene/locus_tag/Name attribute as fallback (no resolvable gene parentage)"
                    break

        if gene_label:
            protein_to_gene[protein_id] = gene_feat if gene_feat else gene_label
        else:
            unresolved_count += 1
            # Pick one representative CDS entry for reporting
            e = entries[0]
            parent0 = e.get("parent_id", "")
            if not parent0:
                reason = "CDS has no Parent attribute"
            elif parent0 in id_to_type:
                reason = f"Parent feature '{parent0}' exists (type='{id_to_type[parent0]}') but no path to a gene feature was found"
            else:
                reason = f"Parent feature '{parent0}' not found among GFF IDs"

            unresolved_rows.append(
                {
                    "protein_id": protein_id,
                    "cds_id": e.get("cds_id", ""),
                    "parent_id": parent0,
                    "seqid": e.get("seqid", ""),
                    "start": e.get("start", ""),
                    "end": e.get("end", ""),
                    "strand": e.get("strand", ""),
                    "reason": reason,
                    "cds_attributes": e.get("attrs_raw", ""),
                }
            )

    # Also report CDS lacking protein_id so users can inspect special cases
    missing_count = len(cds_missing_protein)

    # Create proxy mappings for CDS lacking protein_id (e.g., immune segments / rearrangement-required).
    # Use gene/locus_tag/Name carried on CDS (if present) as a "protein ID" key and map it to the gene feature ID.
    proxy_added = 0
    if missing_count > 0:
        for e in cds_missing_protein:
            proxy_key = e.get("gene_attr") or ""
            if not proxy_key:
                continue

            # Try to resolve gene via Parent chain starting from the CDS's parent feature.
            gene_label, gene_feat = _find_gene_label_from_feature(e.get("parent_id"))
            if not gene_feat:
                # Reverse-lookup from gene label -> gene feature ID
                gene_feat = gene_label_to_id.get(proxy_key) or gene_label_to_id.get(gene_label)
            if not gene_feat and proxy_key and not str(proxy_key).startswith("gene-"):
                gene_feat = f"gene-{proxy_key}"

            if gene_feat and proxy_key not in protein_to_gene:
                protein_to_gene[proxy_key] = gene_feat
                proxy_added += 1
    if unresolved_out and (unresolved_count > 0 or missing_count > 0):
        try:
            with open(unresolved_out, "w", encoding="utf-8") as out:
                out.write("\t".join(
                    ["protein_id", "cds_id", "parent_id", "seqid", "start", "end", "strand", "reason", "cds_attributes"]
                ) + "\n")

                for r in unresolved_rows:
                    out.write("\t".join([
                        r["protein_id"],
                        r["cds_id"],
                        r["parent_id"],
                        r["seqid"],
                        str(r["start"]),
                        str(r["end"]),
                        r["strand"],
                        r["reason"],
                        r["cds_attributes"],
                    ]) + "\n")

                for e in cds_missing_protein:
                    out.write("\t".join([
                        "",  # protein_id missing
                        e.get("cds_id", ""),
                        e.get("parent_id", ""),
                        e.get("seqid", ""),
                        str(e.get("start", "")),
                        str(e.get("end", "")),
                        e.get("strand", ""),
                        "CDS has no protein_id attribute (common for special/rearrangement-required annotations)",
                        e.get("attrs_raw", ""),
                    ]) + "\n")

            print(f"[INFO] Wrote GFF mapping issues to: {unresolved_out}", file=sys.stderr)
        except Exception as e:
            print(f"[WARN] Failed to write unresolved list to '{unresolved_out}': {e}", file=sys.stderr)

    if missing_count > 0:
        print(
            f"[WARN] {missing_count} CDS feature(s) lack protein_id in: {gff_file} "
            f"(true protein_id is missing; created {proxy_added} proxy mapping(s) using gene/locus_tag/Name as protein IDs).",
            file=sys.stderr,
        )

    if unresolved_count > 0:
        print(
            f"[WARN] {unresolved_count} protein_id(s) from CDS could not be resolved back to a gene via Parent chains in: {gff_file}",
            file=sys.stderr,
        )

    if not protein_to_gene:
        print(
            f"[WARN] --gff produced zero usable protein-to-gene mappings from '{gff_file}': "
            "none of its CDS features carry a 'protein_id' attribute, so this option (which "
            "expects an NCBI/RefSeq-style GFF3) has no effect here. Every protein will fall "
            "back to this mode's built-in ID-based gene-grouping rule instead. If you don't "
            "need --gff for this GFF, you can drop it to skip this scan/report.",
            file=sys.stderr,
        )

    return protein_to_gene

def protein_id_to_gene_id(protein_id):
    """Remove a terminal .p or .p<number> suffix used by our peptide exports."""
    return re.sub(r"\.p\d*$", "", protein_id)


def map_protein_to_gene(protein_id, gff_map=None, fallback=None):
    """Resolve a gene ID from a protein ID using an optional GFF-derived mapping."""
    if gff_map and protein_id in gff_map:
        return gff_map[protein_id]
    return fallback(protein_id) if fallback else protein_id


def validate_query_ids(query_ids, proteins, result_name):
    """Prevent coverage percentages from mixing results with a different FASTA."""
    unknown = set(query_ids) - proteins
    if unknown:
        examples = ', '.join(sorted(unknown)[:5])
        raise ValueError(f"{result_name} contains {len(unknown)} query ID(s) absent from the protein FASTA: {examples}")

# -----------------------------------------------------------------------
# Helper: Ensure Unique Entries Based on 'ID'
# -----------------------------------------------------------------------
def ensure_unique_entries(df, entry_type):
    """
    Checks the DataFrame for duplicate IDs, reports them,
    and returns the original DataFrame without aggregation.
    """
    dup = df[df['ID'].duplicated(keep=False)]
    warning_msg = ""
    if not dup.empty:
        warning_msg = f"Warning: Duplicate {entry_type} IDs found: {dup['ID'].unique().tolist()}\n"
    return df, warning_msg

# -----------------------------------------------------------------------
# Helper: automatically choose a readable histogram bin width
# -----------------------------------------------------------------------
def _nice_round(x):
    """Round x up to a 'nice' number (1, 2, or 5 times a power of 10) so bin
    widths read like 500/1000/2500 rather than arbitrary values like 743."""
    if x <= 0:
        return 1
    exponent = math.floor(math.log10(x))
    fraction = x / (10 ** exponent)
    if fraction <= 1:
        nice_fraction = 1
    elif fraction <= 2:
        nice_fraction = 2
    elif fraction <= 5:
        nice_fraction = 5
    else:
        nice_fraction = 10
    return int(nice_fraction * (10 ** exponent))

MAX_READABLE_BINS = 60

def auto_bin_size(lengths, target_bins=30, max_bins=MAX_READABLE_BINS):
    """
    Pick a bin width automatically via the Freedman-Diaconis rule
    (width = 2*IQR / n^(1/3)), rounded to a 'nice' number, then widened if
    needed so a long right tail (common for gene lengths) doesn't still blow
    the bin count past `max_bins`. Capped at MAX_READABLE_BINS by default so
    auto mode never trips plot_bar's own too-many-bins warning.
    """
    n = len(lengths)
    if not n:
        return 1
    if n < 2:
        return _nice_round(max(lengths[0] / target_bins, 1))
    sorted_lengths = sorted(lengths)
    q1, _, q3 = statistics.quantiles(sorted_lengths, n=4)
    iqr = q3 - q1
    if iqr <= 0:
        # Bulk of the data is identical/near-identical; size off the full range instead.
        data_range = sorted_lengths[-1] - sorted_lengths[0]
        bin_size = _nice_round(max(data_range / target_bins, 1))
    else:
        bin_size = _nice_round(2 * iqr / (n ** (1 / 3)))
    max_len = sorted_lengths[-1]
    while bin_size > 0 and max_len / bin_size > max_bins:
        bin_size = _nice_round(bin_size * 1.5)
    return bin_size

# -----------------------------------------------------------------------
# Helper: Custom binning with non-overlapping ranges and custom labels
# -----------------------------------------------------------------------
def custom_binning(lengths, bin_size):
    """
    Bins the data with the following logic:
      - First bin: values < bin_size; label: "<{bin_size}"
      - Every subsequent bin covers the next bin_size-wide range, continuing up
        to the maximum value actually present in `lengths` (no catch-all bin).
    Returns three lists: centers (for bar placement), counts, and labels.
    """
    if bin_size <= 0:
        raise ValueError("bin_size must be positive")
    counts = []
    labels = []
    centers = []
    if not lengths:
        return centers, counts, labels

    first_count = sum(1 for x in lengths if x < bin_size)
    counts.append(first_count)
    labels.append(f"<{bin_size}")
    first_center = (0 + (bin_size - 1)) / 2
    centers.append(first_center)

    max_len = max(lengths)
    lower = bin_size
    upper = bin_size * 2 - 1
    while lower <= max_len:
        cnt = sum(1 for x in lengths if lower <= x <= upper)
        counts.append(cnt)
        labels.append(f"{lower}-{upper}")
        center = (lower + upper) / 2
        centers.append(center)
        lower = upper + 1
        upper += bin_size

    return centers, counts, labels

def find_bin_index(value, bin_size):
    """
    Return which custom_binning() bin a single value falls into (0-based index),
    mirroring that function's boundary logic so a value maps to the same bin
    its bar was drawn in. Computed directly (no catch-all bin to special-case).
    """
    if value < bin_size:
        return 0
    return int(value // bin_size)

# -----------------------------------------------------------------------
# Utility: Plot a length histogram with custom bin labels
# -----------------------------------------------------------------------
def plot_bar(lengths, med, out_file, bin_size, xlabel):
    """
    Plots a histogram of 'lengths' using custom binning and saves the plot.
    """
    if not lengths:
        print("No lengths to plot.")
        return

    centers, counts, labels = custom_binning(lengths, bin_size)
    if len(centers) > MAX_READABLE_BINS:
        print(f"[WARN] Gene-length histogram for '{xlabel}' has {len(centers)} bins "
              f"(bin_size={bin_size}); consider a larger --hist-bin-size for a "
              f"more readable plot.", file=sys.stderr)

    plt.figure(figsize=(8,6))
    bar_width = bin_size * 0.8
    plt.bar(centers, counts, width=bar_width, align='center', alpha=0.7, edgecolor='black')

    # Draw the median line at the CENTER of whichever bin actually contains it,
    # not at its raw numeric value: bars sit at synthetic bin-center coordinates
    # (especially the first "<bin_size" bin), so plotting the true value directly
    # could land the line off a bar's actual position. The label still shows the
    # real value.
    median_x = centers[find_bin_index(med, bin_size)]
    plt.axvline(median_x, color='red', linestyle='dashed', linewidth=2, label=f"Median: {med:g}")

    plt.xlabel(xlabel)
    plt.ylabel("Frequency")
    plt.title("Length Distribution")
    plt.legend()
    plt.xticks(centers, labels, rotation=45, ha='right')
    plt.tight_layout()
    plt.savefig(out_file)
    plt.close()

# -----------------------------------------------------------------------
# Utility: Plot a fine-grained histogram of a per-protein best-hit metric
# (e.g. FANTASIA distance, reliability_index, identity, similarity,
# alignment_score) with a tick at every bin edge, so a threshold cutoff can
# be read directly off the x-axis.
# -----------------------------------------------------------------------
def plot_metric_distribution(values, out_file, bin_width, xlabel):
    if not math.isfinite(bin_width) or bin_width <= 0:
        raise ValueError("Metric histogram bin width must be positive and finite")
    values = [value for value in values if pd.notna(value)]
    if any(not math.isfinite(value) for value in values):
        raise ValueError(f"Non-finite {xlabel} metric value")
    if not values:
        print(f"No {xlabel.lower()} values to plot.")
        return

    min_v, max_v = min(values), max(values)
    start = math.floor(min_v / bin_width) * bin_width
    n_bins = max(1, math.ceil((max_v - start) / bin_width))
    bin_edges = [round(start + i * bin_width, 10) for i in range(n_bins + 1)]

    plt.figure(figsize=(max(8, n_bins * 0.3), 6))
    plt.hist(values, bins=bin_edges, edgecolor='black', alpha=0.75)
    plt.xlabel(xlabel)
    plt.ylabel("Number of proteins")
    plt.title(f"Best-hit {xlabel} Distribution")
    plt.xticks(bin_edges, [f"{e:g}" for e in bin_edges], rotation=90, fontsize=7)
    plt.grid(axis='x', linestyle=':', alpha=0.4)
    plt.tight_layout()
    plt.savefig(out_file)
    plt.close()

# -----------------------------------------------------------------------
# Utility: Check start/stop codons for an mRNA
# -----------------------------------------------------------------------
def check_codon(mrna, grp, codon_type):
    """
    Check for three annotated codon bases, allowing a codon split across exons.
    """
    mrna_id     = mrna["ID"]
    mrna_seqid  = mrna["seqid"]
    mrna_start  = mrna["start"]
    mrna_end    = mrna["end"]
    mrna_strand = mrna["strand"]

    if grp is None or mrna_id not in grp.groups:
        return f"mRNA {mrna_id} has no {codon_type} codon defined."

    subset = grp.get_group(mrna_id)
    codons = subset[
        (subset["start"] >= mrna_start) &
        (subset["end"]   <= mrna_end)   &
        (subset["strand"] == mrna_strand) &
        (subset["seqid"]  == mrna_seqid)
    ]

    if codons.empty:
        return f"mRNA {mrna_id} has no {codon_type} codon defined."
    codon_bp = (codons["end"] - codons["start"] + 1).sum()
    if codon_bp != 3:
        return f"mRNA {mrna_id} has {codon_bp} annotated {codon_type} codon bases (expected 3)."
    return ""

# -----------------------------------------------------------------------
# Helper: average/max gene length for one biotype within a gene DataFrame scope
# -----------------------------------------------------------------------
def biotype_length_stats(genes_df_scope, biotype):
    """
    Return (avg, max) gene length for one biotype within a gene DataFrame scope
    (e.g. Non-Split, Split, or unscoped). Uses an existing 'gene_length' column
    if present, otherwise computes it on the fly. Returns (0, 0) if no genes of
    that biotype are present.
    """
    subset = genes_df_scope[genes_df_scope["gene_biotype"] == biotype]
    if subset.empty:
        return 0, 0
    lengths = subset["gene_length"] if "gene_length" in subset.columns else (subset["end"] - subset["start"]).abs() + 1
    return lengths.mean(), lengths.max()

# -----------------------------------------------------------------------
# Helper: spliced transcript length (sum of exon lengths), distinct from gene
# length (the gene feature's own genomic span, which includes introns).
# -----------------------------------------------------------------------
def transcript_spliced_lengths(exon_df, transcript_ids):
    """
    Return a list of spliced transcript lengths (sum of exon lengths per
    transcript, excluding introns) for the given set of transcript IDs.
    This is 'transcript length' in the mature-RNA sense -- not to be confused
    with 'gene length', which comes from the gene feature's own start/end and
    includes introns and, for multi-isoform genes, every isoform's envelope.
    """
    transcript_ids = set(transcript_ids)
    if not transcript_ids or exon_df.empty:
        return []
    relevant_exons = exon_df[exon_df["Parent"].isin(transcript_ids)]
    if relevant_exons.empty:
        return []
    exon_lengths = (relevant_exons["end"] - relevant_exons["start"]).abs() + 1
    lengths_by_tx = exon_lengths.groupby(relevant_exons["Parent"]).sum()
    return lengths_by_tx.tolist()

# -----------------------------------------------------------------------
# New Helper: Merge overlapping intervals
# -----------------------------------------------------------------------
def merge_intervals(intervals):
    """Merge overlapping intervals from a list of (start, end) tuples."""
    if not intervals:
        return []
    intervals.sort(key=lambda x: x[0])
    merged = [intervals[0]]
    for current in intervals[1:]:
        prev = merged[-1]
        if current[0] <= prev[1] + 1:
            merged[-1] = (prev[0], max(prev[1], current[1]))
        else:
            merged.append(current)
    return merged

# -----------------------------------------------------------------------
# New Helper: Calculate total base-pairs from a DataFrame of intervals
# -----------------------------------------------------------------------
def calculate_total_interval_bp(df_intervals):
    """
    Calculate total bp covered by intervals (merging overlapping ones) in a dataframe.
    The dataframe should have columns: 'seqid', 'start', and 'end'.
    """
    total_bp = 0
    for seqid, group in df_intervals.groupby("seqid"):
        intervals = list(zip(group['start'], group['end']))
        merged = merge_intervals(intervals)
        for start, end in merged:
            total_bp += (end - start + 1)
    return total_bp

# -----------------------------------------------------------------------
# New Helper: Calculate genome size from a FASTA file, with optional filtering.
# -----------------------------------------------------------------------
def calculate_genome_size(fasta_file, include_set=None):
    """
    Calculate total genome bp by summing the lengths of sequence lines in a FASTA file.
    
    If include_set is provided (a set of scaffold IDs), only sequences whose header 
    (the first token after '>') is in include_set will be included.
    """
    total_size = 0
    current_seq_id = None
    seq_lines = []
    with open(fasta_file, "r") as f:
        for line in f:
            if line.startswith(">"):
                if current_seq_id is not None:
                    if include_set is None or current_seq_id in include_set:
                        total_size += len("".join(seq_lines))
                current_seq_id = line[1:].split()[0]
                seq_lines = []
            else:
                seq_lines.append(line.strip())
        if current_seq_id is not None:
            if include_set is None or current_seq_id in include_set:
                total_size += len("".join(seq_lines))
    return total_size

# -----------------------------------------------------------------------
# Helper: transcript/exon/single-exon-gene stats for one gene set
# -----------------------------------------------------------------------
def compute_transcript_exon_stats(gene_ids, transcript_df, exon_df):
    """
    Given a set of gene IDs (e.g. all protein_coding genes, all lncRNA genes,
    or every gene when gene_biotype isn't available), a transcript-type
    DataFrame (mRNA rows, lnc_RNA rows, ...) with 'ID'/'Parent' columns, and
    the full exon DataFrame, return (n_transcripts, n_exons, n_single_exon_genes)
    scoped to that gene set.
    """
    gene_ids = set(gene_ids)
    if not gene_ids or transcript_df.empty:
        return 0, 0, 0
    tx_subset = transcript_df[transcript_df['Parent'].isin(gene_ids)]
    n_transcripts = tx_subset.shape[0]
    if tx_subset.empty:
        return n_transcripts, 0, 0
    tx_exons = exon_df.merge(tx_subset[['ID']], left_on='Parent', right_on='ID', how='inner')
    n_exons = tx_exons.shape[0]
    # A single-exon gene has one exon in every annotated isoform.
    exons_per_tx = tx_exons.groupby('Parent').size()
    single_tx = tx_subset['ID'].map(exons_per_tx).fillna(0).eq(1)
    n_single = int(single_tx.groupby(tx_subset['Parent']).all().sum())
    return n_transcripts, n_exons, n_single

# -----------------------------------------------------------------------
# Structural Annotation Mode
# -----------------------------------------------------------------------
def run_structural(args):
    if args.hist_bin_size is not None and args.hist_bin_size <= 0:
        raise ValueError("--hist-bin-size must be positive")
    os.makedirs(args.outdir, exist_ok=True)
    split_set = set(args.split_scaffolds or [])
    cols = ['seqid','source','type','start','end','score','strand','phase','attributes']
    df = pd.read_csv(args.gff, sep='\t', comment='#', names=cols, header=None,
                     dtype={'start': int, 'end': int}, na_filter=False)

    df['parsed_attrs'] = df['attributes'].apply(parse_attributes)
    df['ID'] = df['parsed_attrs'].apply(lambda d: d.get('ID'))
    df['Parent'] = df['parsed_attrs'].apply(lambda d: d.get('Parent'))

    # Subset feature DataFrames and ensure unique entries.
    genes_df = df[df['type'] == "gene"].copy()
    genes_df, gene_dup_msg = ensure_unique_entries(genes_df, "gene")
    pseudos_df = df[df['type'] == "pseudogene"].copy()
    pseudos_df, pseudo_dup_msg = ensure_unique_entries(pseudos_df, "pseudogene")
    mRNA_df = df[df['type'] == 'mRNA'].copy()
    mRNA_df, mrna_dup_msg = ensure_unique_entries(mRNA_df, "mRNA")
    lncrna_tx_df = df[df['type'] == 'lnc_RNA'].copy()
    lncrna_tx_df, lncrna_dup_msg = ensure_unique_entries(lncrna_tx_df, "lnc_RNA")
    exon_df = df[df['type'] == "exon"].copy()
    exon_df, exon_dup_msg = ensure_unique_entries(exon_df, "exon")
    
    n_genes = genes_df.shape[0]
    n_pseudos = pseudos_df.shape[0]

    gene_biotype_available = False
    if not genes_df.empty:
        genes_df["gene_biotype"] = genes_df["parsed_attrs"].apply(lambda d: d.get("gene_biotype", "NA"))
        if set(genes_df["gene_biotype"].unique()) != {"NA"}:
            gene_biotype_available = True

    # Keep lengths available in every scope, including runs without a split.
    genes_df["gene_length"] = (genes_df["end"] - genes_df["start"]).abs() + 1

    # Split scaffolds do not participate in codon-feature checks.
    skip_codon_check = "Gnomon" in df.loc[~df["seqid"].isin(split_set), "source"].unique()

    start_errs = []
    stop_errs = []
    if not skip_codon_check:
        if gene_biotype_available:
            gene_info = genes_df[['ID', 'gene_biotype']].rename(columns={'ID': 'gene'})
            mRNA_df = mRNA_df.merge(gene_info, left_on='Parent', right_on='gene', how='left')
        start_codons = df[df['type'] == 'start_codon']
        stop_codons = df[df['type'] == 'stop_codon']
        start_grp = start_codons.groupby("Parent") if not start_codons.empty else None
        stop_grp = stop_codons.groupby("Parent") if not stop_codons.empty else None
        codon_mrnas = mRNA_df[~mRNA_df["seqid"].isin(split_set)]
        if gene_biotype_available:
            codon_mrnas = codon_mrnas[codon_mrnas["gene_biotype"] == "protein_coding"]
        for _, r in codon_mrnas.iterrows():
            err = check_codon(r, start_grp, "start")
            if err:
                start_errs.append(err)
            err = check_codon(r, stop_grp, "stop")
            if err:
                stop_errs.append(err)

    def _biotype_transcript_exon_stats(genes_scope, mrna_scope, lncrna_tx_scope, exon_scope):
        """
        Protein-coding and lncRNA transcript/exon/single-exon stats, all computed
        from the SAME scoped dataframes (e.g. all Non-Split, or all Split) so every
        number in a scope is mutually consistent -- never mixing a globally-scoped
        count with a Non-Split-scoped one.
        """
        if gene_biotype_available:
            pc_ids = genes_scope.loc[genes_scope["gene_biotype"] == "protein_coding", "ID"]
            lnc_ids = genes_scope.loc[genes_scope["gene_biotype"] == "lncRNA", "ID"]
        else:
            pc_ids = genes_scope["ID"]
            lnc_ids = genes_scope["ID"].iloc[0:0]  # empty, same dtype
        _, n_exon_pc, single_exon_pc = compute_transcript_exon_stats(pc_ids, mrna_scope, exon_scope)
        n_lnc_tx, n_lnc_exon, single_exon_lnc = compute_transcript_exon_stats(lnc_ids, lncrna_tx_scope, exon_scope)
        return pc_ids, n_exon_pc, single_exon_pc, lnc_ids, n_lnc_tx, n_lnc_exon, single_exon_lnc

    gene_lengths = genes_df["gene_length"].tolist()
    median_len = statistics.median(gene_lengths) if gene_lengths else 0

    # Include unannotated FASTA scaffolds in the genome-size denominator.
    full_genome_size = calculate_genome_size(args.fasta)

    # If split scaffolds are provided, compute group-specific genome sizes.
    if split_set:
        genome_size_split = calculate_genome_size(args.fasta, include_set=split_set)
        genome_size_included = full_genome_size - genome_size_split

        genes_df_included = genes_df[~genes_df["seqid"].isin(split_set)].copy()
        pseudos_df_included = pseudos_df[~pseudos_df["seqid"].isin(split_set)].copy()
        mRNA_df_included = mRNA_df[~mRNA_df["seqid"].isin(split_set)].copy()
        lncrna_tx_df_included = lncrna_tx_df[~lncrna_tx_df["seqid"].isin(split_set)].copy()
        exon_df_included = exon_df[~exon_df["seqid"].isin(split_set)].copy()
        n_genes_included = genes_df_included.shape[0]
        n_pseudos_included = pseudos_df_included.shape[0]
        lengths_included = genes_df_included["gene_length"].tolist()
        median_included = statistics.median(lengths_included) if lengths_included else 0

        # Protein-coding/lncRNA transcript+exon+single-exon stats, scoped to Non-Split
        # scaffolds only -- every number below is derived from the same Non-Split
        # dataframes, so it can never disagree with the Non-Split gene-length stats.
        (pc_gene_ids_included, n_exon_included, single_exon_genes_included,
         lncrna_gene_ids_included, n_lncrna_transcripts_included, n_lncrna_exon_included,
         single_exon_lncrna_genes_included) = _biotype_transcript_exon_stats(
            genes_df_included, mRNA_df_included, lncrna_tx_df_included, exon_df_included)

        # Calculate protein-coding average/max length for Non-Split scaffolds.
        if gene_biotype_available:
            avg_length_pc_included, max_length_pc_included = biotype_length_stats(genes_df_included, "protein_coding")

        # mRNA (transcript) mean spliced length for Non-Split scaffolds -- distinct
        # from gene length: sum of exon lengths per mRNA, not the gene's own span.
        pc_mrna_ids = mRNA_df_included.loc[mRNA_df_included["Parent"].isin(pc_gene_ids_included), "ID"]
        n_mrna_included = len(pc_mrna_ids)
        mrna_lengths_included = transcript_spliced_lengths(exon_df_included, pc_mrna_ids)
        avg_mrna_length_included = statistics.mean(mrna_lengths_included) if mrna_lengths_included else 0

        # (Pseudogene average length for Non-Split scaffolds)
        if not pseudos_df_included.empty:
            avg_length_pseudogene_included = (pseudos_df_included["end"].sub(pseudos_df_included["start"]).abs() + 1).mean()
        else:
            avg_length_pseudogene_included = 0

        genes_df_split = genes_df[genes_df["seqid"].isin(split_set)].copy()
        pseudos_df_split = pseudos_df[pseudos_df["seqid"].isin(split_set)].copy()
        mRNA_df_split = mRNA_df[mRNA_df["seqid"].isin(split_set)].copy()
        lncrna_tx_df_split = lncrna_tx_df[lncrna_tx_df["seqid"].isin(split_set)].copy()
        exon_df_split = exon_df[exon_df["seqid"].isin(split_set)].copy()
        n_genes_split = genes_df_split.shape[0]
        n_pseudos_split = pseudos_df_split.shape[0]
        lengths_split = genes_df_split["gene_length"].tolist()
        median_split = statistics.median(lengths_split) if lengths_split else 0

        # Same scoped stats as above, but for the Split scaffolds.
        (pc_gene_ids_split, n_exon_split, single_exon_genes_split,
         lncrna_gene_ids_split, n_lncrna_transcripts_split, n_lncrna_exon_split,
         single_exon_lncrna_genes_split) = _biotype_transcript_exon_stats(
            genes_df_split, mRNA_df_split, lncrna_tx_df_split, exon_df_split)

        # Calculate protein-coding average/max length for Split scaffolds.
        if gene_biotype_available:
            avg_length_pc_split, max_length_pc_split = biotype_length_stats(genes_df_split, "protein_coding")

        # mRNA (transcript) mean spliced length for Split scaffolds.
        pc_mrna_ids = mRNA_df_split.loc[mRNA_df_split["Parent"].isin(pc_gene_ids_split), "ID"]
        n_mrna_split = len(pc_mrna_ids)
        mrna_lengths_split = transcript_spliced_lengths(exon_df_split, pc_mrna_ids)
        avg_mrna_length_split = statistics.mean(mrna_lengths_split) if mrna_lengths_split else 0
        # (Pseudogene average length for Split scaffolds.)
        if not pseudos_df_split.empty:
            avg_length_pseudogene_split = (pseudos_df_split["end"].sub(pseudos_df_split["start"]).abs() + 1).mean()
        else:
            avg_length_pseudogene_split = 0
    else:
        n_genes_included = n_genes
        n_pseudos_included = n_pseudos
        median_included = median_len
        genome_size_included = full_genome_size
        genes_df_included = genes_df.copy()
        mRNA_df_included = mRNA_df.copy()
        lncrna_tx_df_included = lncrna_tx_df.copy()
        exon_df_included = exon_df.copy()

        (pc_gene_ids_included, n_exon_included, single_exon_genes_included,
         lncrna_gene_ids_included, n_lncrna_transcripts_included, n_lncrna_exon_included,
         single_exon_lncrna_genes_included) = _biotype_transcript_exon_stats(
            genes_df, mRNA_df, lncrna_tx_df, exon_df)

        if gene_biotype_available:
            avg_length_pc_included, max_length_pc_included = biotype_length_stats(genes_df, "protein_coding")

        # mRNA (transcript) mean spliced length (no --split_scaffolds given, unscoped).
        pc_mrna_ids = mRNA_df.loc[mRNA_df["Parent"].isin(pc_gene_ids_included), "ID"]
        n_mrna_included = len(pc_mrna_ids)
        mrna_lengths_included = transcript_spliced_lengths(exon_df, pc_mrna_ids)
        avg_mrna_length_included = statistics.mean(mrna_lengths_included) if mrna_lengths_included else 0
        if not pseudos_df.empty:
            avg_length_pseudogene_included = (pseudos_df["end"].sub(pseudos_df["start"]).abs() + 1).mean()
        else:
            avg_length_pseudogene_included = 0

    base = args.basename
    outdir = args.outdir
    qc_output_file = os.path.join(outdir, f"{base}_qc.txt")
    qc_stat_file   = os.path.join(outdir, f"{base}_statistic.txt")
    qc_extra_file  = os.path.join(outdir, f"{base}_additional_validation.txt")

    subprocess.run([
        "gff3_QC",
        "--gff", args.gff,
        "--fasta", args.fasta,
        "--output", qc_output_file,
        "--statistic", qc_stat_file
    ], check=True)

    with open(qc_extra_file, 'w') as f:
        # Overall header
        f.write("==== SUMMARY OVERALL ====\n\n")
        if split_set:
            f.write(">> SUMMARY (Non-Split scaffolds):\n")
            f.write(f"Genes (unique): {n_genes_included}\n")
            f.write(f"Pseudogenes (unique): {n_pseudos_included}\n")
            f.write(f"Median gene length (all genes): {median_included}\n")
            f.write(f"Genome size (Non-Split): {genome_size_included}\n")
            f.write("\n====\n\n")
            f.write(">> SUMMARY (Split scaffolds):\n")
            f.write(f"Genes (unique): {n_genes_split}\n")
            f.write(f"Pseudogenes (unique): {n_pseudos_split}\n")
            f.write(f"Median gene length (all genes): {median_split}\n")
            f.write(f"Genome size (Split): {genome_size_split}\n")
            f.write(f"Pseudogenes average length: {avg_length_pseudogene_split:.4f} bp\n")
        else:
            f.write(f"Genes (unique): {n_genes_included}\n")
            f.write(f"Pseudogenes (unique): {n_pseudos_included}\n")
            f.write(f"Median gene length (all genes): {median_included}\n")
            f.write(f"Genome size: {genome_size_included}\n")
            f.write(f"Pseudogenes average length: {avg_length_pseudogene_included:.4f} bp\n")
        
        f.write("\n-------------------------\n")
        if gene_dup_msg:
            f.write(gene_dup_msg)
        if pseudo_dup_msg:
            f.write(pseudo_dup_msg)
        if mrna_dup_msg:
            f.write(mrna_dup_msg)
        if lncrna_dup_msg:
            f.write(lncrna_dup_msg)
        if exon_dup_msg:
            f.write(exon_dup_msg)
        f.write("\n-------------------------\n")
        if not skip_codon_check:
            if split_set:
                f.write("\nCodon-feature checks: Non-Split scaffolds only "
                        "(nuclear part when mitochondria are split out).\n")
                f.write(f"Excluded split scaffolds: {', '.join(sorted(split_set))}\n")
            f.write(f"\nStart codon issues: {len(start_errs)}\n")
            f.write(f"Stop codon issues: {len(stop_errs)}\n")
            f.write("****** Details ******\n")
            f.write("Start codon issues\n")
            for err in start_errs:
                f.write(err + "\n")
            f.write("-------------------------\n")
            f.write("Stop codon issues\n")
            for err in stop_errs:
                f.write(err + "\n")
            f.write("-------------------------\n")
        else:
            f.write("Skipping codon-feature checks (source is 'Gnomon').\n")
        
        f.write("\n==== Gene Biotype & Coverage Summary ====\n")
        if gene_biotype_available:
            # Non-Split gene biotype info.
            biotype_counts_excl = genes_df_included["gene_biotype"].value_counts()
            bp_by_biotype = genes_df_included.groupby("gene_biotype")["gene_length"].sum()
            f.write("\nGene biotype counts and total bp (Non-Split):\n")
            for bt in biotype_counts_excl.index:
                count = biotype_counts_excl[bt]
                total_bp = bp_by_biotype.get(bt, 0)
                ratio_biotype = (total_bp / genome_size_included * 100) if genome_size_included else 0
                f.write(f"  {bt}: {count} (Total bp: {total_bp}, Ratio: {ratio_biotype:.4f}%)\n")
            
            f.write("\nAverage gene length for non-protein-coding genes (Non-Split, excl. lncRNA -- see lncRNA section below):\n")
            non_pc = genes_df_included[genes_df_included["gene_biotype"] != "protein_coding"]
            if not non_pc.empty:
                for bt in biotype_counts_excl.index:
                    if bt in ("protein_coding", "lncRNA"):
                        continue
                    subset = non_pc[non_pc["gene_biotype"] == bt]
                    if not subset.empty:
                        avg_len = subset["gene_length"].mean()
                        f.write(f"  {bt}: {avg_len:.4f} bp\n")
            else:
                f.write("  No non-protein-coding genes available.\n")
            
            if split_set:
                biotype_counts_split = genes_df_split["gene_biotype"].value_counts()
                bp_by_biotype_split = genes_df_split.groupby("gene_biotype")["gene_length"].sum()
                f.write("\nGene biotype counts and total bp (Split):\n")
                for bt in biotype_counts_split.index:
                    count = biotype_counts_split[bt]
                    total_bp = bp_by_biotype_split.get(bt, 0)
                    ratio_biotype = (total_bp / genome_size_split * 100) if genome_size_split else 0
                    f.write(f"  {bt}: {count} (Total bp: {total_bp}, Ratio: {ratio_biotype:.4f}%)\n")
                f.write("\nAverage gene length for non-protein-coding genes (Split, excl. lncRNA -- see lncRNA section below):\n")
                non_pc_split = genes_df_split[genes_df_split["gene_biotype"] != "protein_coding"]
                if not non_pc_split.empty:
                    for bt in biotype_counts_split.index:
                        if bt in ("protein_coding", "lncRNA"):
                            continue
                        subset = non_pc_split[non_pc_split["gene_biotype"] == bt]
                        if not subset.empty:
                            avg_len = subset["gene_length"].mean()
                            f.write(f"  {bt}: {avg_len:.4f} bp\n")
                else:
                    f.write("  No non-protein-coding genes available.\n")
        else:
            pass

        f.write("\n-------------------------\n")
        f.write("==== Protein-coding Summary ====\n")
        if gene_biotype_available:
            pc_lengths_for_median = genes_df_included.loc[genes_df_included["gene_biotype"] == "protein_coding", "gene_length"].tolist()
            pc_median_length = statistics.median(pc_lengths_for_median) if pc_lengths_for_median else 0
            median_mrna_length_included = statistics.median(mrna_lengths_included) if mrna_lengths_included else 0
            if split_set:
                f.write(">> Non-Split scaffolds:\n")
            f.write(f"Protein-coding genes: {len(pc_gene_ids_included)}\n")
            f.write(f"mRNAs (transcripts, unique): {n_mrna_included}\n")
            f.write(f"Protein-coding exons (unique): {n_exon_included}\n")
            f.write(f"Single-exon protein-coding genes: {single_exon_genes_included}\n")
            f.write(f"Median protein-coding gene length: {pc_median_length} bp\n")
            f.write(f"Average protein-coding gene length: {avg_length_pc_included:.4f} bp\n")
            f.write(f"Max protein-coding gene length: {max_length_pc_included} bp\n")
            f.write(f"Median mRNA (transcript, spliced) length: {median_mrna_length_included} bp\n")
            f.write(f"Average mRNA (transcript, spliced) length: {avg_mrna_length_included:.4f} bp\n")
            if split_set:
                pc_lengths_split_for_median = genes_df_split.loc[genes_df_split["gene_biotype"] == "protein_coding", "gene_length"].tolist()
                pc_median_length_split = statistics.median(pc_lengths_split_for_median) if pc_lengths_split_for_median else 0
                median_mrna_length_split = statistics.median(mrna_lengths_split) if mrna_lengths_split else 0
                f.write("\n>> Split scaffolds:\n")
                f.write(f"Protein-coding genes: {len(pc_gene_ids_split)}\n")
                f.write(f"mRNAs (transcripts, unique): {n_mrna_split}\n")
                f.write(f"Protein-coding exons (unique): {n_exon_split}\n")
                f.write(f"Single-exon protein-coding genes: {single_exon_genes_split}\n")
                f.write(f"Median protein-coding gene length: {pc_median_length_split} bp\n")
                f.write(f"Average protein-coding gene length: {avg_length_pc_split:.4f} bp\n")
                f.write(f"Max protein-coding gene length: {max_length_pc_split} bp\n")
                f.write(f"Median mRNA (transcript, spliced) length: {median_mrna_length_split} bp\n")
                f.write(f"Average mRNA (transcript, spliced) length: {avg_mrna_length_split:.4f} bp\n")
        else:
            f.write("No gene_biotype attribute available; cannot isolate protein-coding stats.\n")

        if args.protein:
            try:
                with open(args.protein, 'r') as pf:
                    protein_count = sum(1 for line in pf if line.startswith('>'))
                f.write(f"Protein FASTA total sequences: {protein_count}\n")
            except Exception as e:
                f.write(f"Error reading protein FASTA file: {e}\n")

        f.write("\n-------------------------\n")
        f.write("==== lncRNA Summary ====\n")
        if gene_biotype_available and (len(lncrna_gene_ids_included) > 0 or
                                       (split_set and len(lncrna_gene_ids_split) > 0)):
            lncrna_lengths_for_median = genes_df_included.loc[genes_df_included["gene_biotype"] == "lncRNA", "gene_length"].tolist()
            lncrna_median_length = statistics.median(lncrna_lengths_for_median) if lncrna_lengths_for_median else 0
            avg_length_lncrna, max_length_lncrna = biotype_length_stats(genes_df_included, "lncRNA")
            # Transcript (spliced, exon-sum) length -- distinct from gene length above.
            lncrna_tx_lengths_included = transcript_spliced_lengths(exon_df_included, lncrna_tx_df_included["ID"])
            median_lncrna_tx_length = statistics.median(lncrna_tx_lengths_included) if lncrna_tx_lengths_included else 0
            avg_lncrna_tx_length = statistics.mean(lncrna_tx_lengths_included) if lncrna_tx_lengths_included else 0
            if split_set:
                f.write(">> Non-Split scaffolds:\n")
            f.write(f"lncRNA genes: {len(lncrna_gene_ids_included)}\n")
            f.write(f"lncRNA transcripts (lnc_RNA, unique): {n_lncrna_transcripts_included}\n")
            f.write(f"lncRNA exons (unique): {n_lncrna_exon_included}\n")
            f.write(f"Single-exon lncRNA genes: {single_exon_lncrna_genes_included}\n")
            f.write(f"Median lncRNA gene length: {lncrna_median_length} bp\n")
            f.write(f"Average lncRNA gene length: {avg_length_lncrna:.4f} bp\n")
            f.write(f"Max lncRNA gene length: {max_length_lncrna} bp\n")
            f.write(f"Median lncRNA transcript (spliced) length: {median_lncrna_tx_length} bp\n")
            f.write(f"Average lncRNA transcript (spliced) length: {avg_lncrna_tx_length:.4f} bp\n")
            if split_set:
                if len(lncrna_gene_ids_split) > 0:
                    lncrna_lengths_split_for_median = genes_df_split.loc[genes_df_split["gene_biotype"] == "lncRNA", "gene_length"].tolist()
                    lncrna_median_length_split = statistics.median(lncrna_lengths_split_for_median) if lncrna_lengths_split_for_median else 0
                    avg_length_lncrna_split, max_length_lncrna_split = biotype_length_stats(genes_df_split, "lncRNA")
                    lncrna_tx_lengths_split = transcript_spliced_lengths(exon_df_split, lncrna_tx_df_split["ID"])
                    median_lncrna_tx_length_split = statistics.median(lncrna_tx_lengths_split) if lncrna_tx_lengths_split else 0
                    avg_lncrna_tx_length_split = statistics.mean(lncrna_tx_lengths_split) if lncrna_tx_lengths_split else 0
                    f.write("\n>> Split scaffolds:\n")
                    f.write(f"lncRNA genes: {len(lncrna_gene_ids_split)}\n")
                    f.write(f"lncRNA transcripts (lnc_RNA, unique): {n_lncrna_transcripts_split}\n")
                    f.write(f"lncRNA exons (unique): {n_lncrna_exon_split}\n")
                    f.write(f"Single-exon lncRNA genes: {single_exon_lncrna_genes_split}\n")
                    f.write(f"Median lncRNA gene length: {lncrna_median_length_split} bp\n")
                    f.write(f"Average lncRNA gene length: {avg_length_lncrna_split:.4f} bp\n")
                    f.write(f"Max lncRNA gene length: {max_length_lncrna_split} bp\n")
                    f.write(f"Median lncRNA transcript (spliced) length: {median_lncrna_tx_length_split} bp\n")
                    f.write(f"Average lncRNA transcript (spliced) length: {avg_lncrna_tx_length_split:.4f} bp\n")
                else:
                    f.write("\n>> Split scaffolds: no lncRNA genes found.\n")
        else:
            f.write("No lncRNA genes found (gene_biotype=lncRNA).\n")

        # ---- Non-gene Feature Coverage Section (Pseudogene and Biological Region) ----
        f.write("\n-------------------------\n")
        f.write("---- Non-gene Feature Coverage ----\n")
        # Pseudogene coverage (only for non-split scaffolds)
        pseudos_non_split = pseudos_df_included if split_set else pseudos_df
        if not pseudos_non_split.empty:
            total_bp_pseudogene = calculate_total_interval_bp(pseudos_non_split)
            ratio_pseudogene = (total_bp_pseudogene / genome_size_included * 100) if genome_size_included else 0
            avg_length_pseudogene = (pseudos_non_split["end"].sub(pseudos_non_split["start"]).abs() + 1).mean() if not pseudos_non_split.empty else 0
            f.write("Pseudogene Coverage:\n")
            f.write(f"  Count: {pseudos_non_split.shape[0]}\n")
            f.write(f"  Total bp: {total_bp_pseudogene}\n")
            f.write(f"  Ratio: {ratio_pseudogene:.4f}%\n")
            f.write(f"  Average length: {avg_length_pseudogene:.4f} bp\n")
        else:
            f.write("Pseudogene Coverage: No pseudogenes found\n")
        
        # Biological_region coverage (separated because these features are not genes)
        bio_df = df[df['type'] == "biological_region"].copy()
        if split_set:
            bio_df_included = bio_df[~bio_df["seqid"].isin(split_set)].copy()
        else:
            bio_df_included = bio_df
        if not bio_df_included.empty:
            total_bp_bio = calculate_total_interval_bp(bio_df_included)
            ratio_bio = (total_bp_bio / genome_size_included * 100) if genome_size_included else 0
            avg_length_bio = (bio_df_included["end"].sub(bio_df_included["start"]).abs() + 1).mean() if not bio_df_included.empty else 0
            f.write("\nBiological Region Coverage:\n")
            f.write(f"  Count: {bio_df_included.shape[0]}\n")
            f.write(f"  Total bp: {total_bp_bio}\n")
            f.write(f"  Ratio: {ratio_bio:.4f}%\n")
            f.write(f"  Average length: {avg_length_bio:.4f} bp\n")
        else:
            f.write("\nBiological Region Coverage: No biological_region features found\n")
        f.write("-------------------------\n")
        f.write("\n==== END SUMMARY ====\n")
    # End of summary block

    # Gene-length histogram(s): one per biotype when gene_biotype is available
    # (protein_coding and lncRNA lengths differ enough that a combined plot would
    # bury lncRNA's typically-shorter distribution), otherwise one combined plot.
    # Bin width auto-adjusts per biotype (Freedman-Diaconis, see auto_bin_size)
    # unless the user pins one explicitly via --hist-bin-size.
    if gene_biotype_available and not genes_df_included.empty:
        pc_lengths = genes_df_included.loc[genes_df_included["gene_biotype"] == "protein_coding", "gene_length"].tolist()
        if pc_lengths:
            pc_bin_size = args.hist_bin_size if args.hist_bin_size else auto_bin_size(pc_lengths)
            plot_bar(pc_lengths, statistics.median(pc_lengths),
                      os.path.join(outdir, f"{base}_protein_coding_gene_length.png"),
                      pc_bin_size, "Protein-coding gene length (bp)")

        lncrna_lengths = genes_df_included.loc[genes_df_included["gene_biotype"] == "lncRNA", "gene_length"].tolist()
        if lncrna_lengths:
            lncrna_bin_size = args.hist_bin_size if args.hist_bin_size else auto_bin_size(lncrna_lengths)
            plot_bar(lncrna_lengths, statistics.median(lncrna_lengths),
                      os.path.join(outdir, f"{base}_lncRNA_gene_length.png"),
                      lncrna_bin_size, "lncRNA gene length (bp)")
    elif gene_lengths:
        bin_size = args.hist_bin_size if args.hist_bin_size else auto_bin_size(gene_lengths)
        plot_bar(gene_lengths, median_len, os.path.join(outdir, f"{base}_gene_length.png"),
                  bin_size, "Gene length (bp)")

    print(f"Done. Additional checks in '{qc_extra_file}'")

def run_interpro(args):
    import re
    gff_map = None
    if getattr(args, 'gff', None):
        unresolved_out = f"{args.outprefix}_gff_unresolved_protein_ids.tsv"
        gff_map = build_protein_to_gene_map_from_gff(args.gff, unresolved_out=unresolved_out)
    fallback_gene = protein_id_to_gene_id
    proteins = set()
    genes = set()
    with open(args.protein, "r") as f:
        for line in f:
            if line.startswith(">"):
                protein_id = line.strip().split()[0][1:]
                proteins.add(protein_id)
                gene_id = map_protein_to_gene(protein_id, gff_map, fallback_gene)
                genes.add(gene_id)
    annotated_proteins_ipr = set()
    annotated_genes_ipr    = set()
    annotated_proteins_go  = set()
    annotated_genes_go     = set()
    query_ids = set()
    with open(args.interpro_tsv, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) < 2:
                continue
            protein_name = cols[0].strip()
            query_ids.add(protein_name)
            gene_name = map_protein_to_gene(protein_name, gff_map, fallback_gene)
            # InterProScan TSV columns 12 and 14 contain InterPro IDs and GO terms.
            found_ipr = len(cols) > 11 and re.fullmatch(r"IPR\d+", cols[11].strip())
            found_go = len(cols) > 13 and re.search(r"GO:\d{7}\b", cols[13])
            if found_ipr:
                annotated_proteins_ipr.add(protein_name)
                annotated_genes_ipr.add(gene_name)
            if found_go:
                annotated_proteins_go.add(protein_name)
                annotated_genes_go.add(gene_name)
    validate_query_ids(query_ids, proteins, "InterProScan")
    num_proteins = len(proteins)
    num_genes    = len(genes)
    num_ipr_prot = len(annotated_proteins_ipr)
    num_ipr_gene = len(annotated_genes_ipr)
    num_go_prot  = len(annotated_proteins_go)
    num_go_gene  = len(annotated_genes_go)
    ipr_prot_percent = (num_ipr_prot / num_proteins * 100) if num_proteins else 0
    ipr_gene_percent = (num_ipr_gene / num_genes * 100) if num_genes else 0
    go_prot_percent  = (num_go_prot  / num_proteins * 100) if num_proteins else 0
    go_gene_percent  = (num_go_gene  / num_genes * 100) if num_genes else 0
    out_prefix   = args.outprefix
    prot_ipr_out = f"{out_prefix}_annotated_protein_ipr.tsv"
    gene_ipr_out = f"{out_prefix}_annotated_gene_ipr.tsv"
    prot_go_out  = f"{out_prefix}_annotated_protein_go.tsv"
    gene_go_out  = f"{out_prefix}_annotated_gene_go.tsv"
    with open(prot_ipr_out, "w") as f_out:
        for p in sorted(annotated_proteins_ipr):
            f_out.write(f"{p}\tIPR annotated\n")
    with open(gene_ipr_out, "w") as f_out:
        for g in sorted(annotated_genes_ipr):
            f_out.write(f"{g}\tIPR annotated\n")
    with open(prot_go_out, "w") as f_out:
        for p in sorted(annotated_proteins_go):
            f_out.write(f"{p}\tGO annotated\n")
    with open(gene_go_out, "w") as f_out:
        for g in sorted(annotated_genes_go):
            f_out.write(f"{g}\tGO annotated\n")
    summary_text = (
        "[Summary]\n"
        f"Total proteins: {num_proteins}\n"
        f"Total genes:    {num_genes}\n\n"
        "[IPR Annotation]\n"
        f"Proteins with IPR: {num_ipr_prot} ({ipr_prot_percent:.4f}%)\n"
        f"Genes with IPR:    {num_ipr_gene} ({ipr_gene_percent:.4f}%)\n\n"
        "[GO Annotation]\n"
        f"Proteins with GO:  {num_go_prot} ({go_prot_percent:.4f}%)\n"
        f"Genes with GO:     {num_go_gene} ({go_gene_percent:.4f}%)\n\n"
        "[Output Files]\n"
        f"IPR-annotated proteins: {prot_ipr_out}\n"
        f"IPR-annotated genes:    {gene_ipr_out}\n"
        f"GO-annotated proteins:  {prot_go_out}\n"
        f"GO-annotated genes:     {gene_go_out}\n"
    )
    print(summary_text)
    summary_file = f"{out_prefix}_summary.txt"
    with open(summary_file, "w") as f_out:
        f_out.write(summary_text)

def run_kaas(args):
    file_path = args.query
    out_dir = args.outdir
    if not os.path.exists(out_dir):
        os.makedirs(out_dir)

    gff_map = None
    if getattr(args, 'gff', None):
        unresolved_out = os.path.join(out_dir, "kaas_gff_unresolved_protein_ids.tsv")
        gff_map = build_protein_to_gene_map_from_gff(args.gff, unresolved_out=unresolved_out)

    fallback_gene = protein_id_to_gene_id
    query_proteins = set()
    annotated_proteins = set()
    all_genes = set()
    genes_with_f2 = set()
    with open(file_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n")
            fields = line.split("\t")
            if len(fields) >= 1 and fields[0].strip():
                protein_name = fields[0].strip()
                query_proteins.add(protein_name)
                gene_name = map_protein_to_gene(protein_name, gff_map, fallback_gene)
                all_genes.add(gene_name)
                if len(fields) >= 2 and re.search(r"\bK\d{5}\b", fields[1]):
                    annotated_proteins.add(protein_name)
                    genes_with_f2.add(gene_name)
    f1_count = len(query_proteins)
    f2_count = len(annotated_proteins)
    ratio_lines = (f2_count / f1_count * 100) if f1_count else 0
    total_genes = len(all_genes)
    annotated_genes = len(genes_with_f2)
    ratio_genes = (annotated_genes / total_genes * 100) if total_genes else 0
    summary_lines = []
    summary_lines.append(f"File: {file_path}")
    summary_lines.append(f"Protein sequences:               {f1_count}")
    summary_lines.append(f"KAAS annotated Protein seq:      {f2_count} ({ratio_lines:.4f}%)")
    summary_lines.append(f"Total unique genes (first col):  {total_genes}")
    summary_lines.append(f"Annotated unique genes:          {annotated_genes} ({ratio_genes:.4f}%)")
    for line in summary_lines:
        print(line)
    gene_out_file = os.path.join(out_dir, "kaas_annotated_genes.tsv")
    with open(gene_out_file, "w", encoding="utf-8") as out_gene:
        for g in sorted(genes_with_f2):
            out_gene.write(f"{g}\tKO annotated\n")
    print(f"Annotated gene list saved to: {gene_out_file}")
    summary_file = os.path.join(out_dir, "kaas_summary.txt")
    with open(summary_file, "w", encoding="utf-8") as sf:
        sf.write("\n".join(summary_lines))
    print(f"Summary file saved to: {summary_file}")

def run_fantasia(args):
    if not math.isfinite(args.distance_bin_width) or args.distance_bin_width <= 0:
        raise ValueError("--distance-bin-width must be positive and finite")
    if not os.path.isfile(args.fantasia_csv):
        sys.exit(f"[ERROR] --fantasia_csv is not a file: '{args.fantasia_csv}'"
                 + (" (it's a directory -- point at the CSV inside it)" if os.path.isdir(args.fantasia_csv) else ""))

    os.makedirs(args.outdir, exist_ok=True)
    out_prefix = os.path.join(args.outdir, args.outprefix)

    gff_map = None
    if getattr(args, 'gff', None):
        unresolved_out = f"{out_prefix}_gff_unresolved_protein_ids.tsv"
        gff_map = build_protein_to_gene_map_from_gff(args.gff, unresolved_out=unresolved_out)
    fallback_gene = protein_id_to_gene_id

    proteins, genes = set(), set()
    protein_lengths = {}
    pid = None
    with open(args.protein, "r") as f:
        for line in f:
            if line.startswith(">"):
                pid = line.strip().split()[0][1:]
                proteins.add(pid)
                genes.add(map_protein_to_gene(pid, gff_map, fallback_gene))
                protein_lengths[pid] = 0
            elif pid:
                protein_lengths[pid] += len(line.strip())

    metric_cols = ["distance", "reliability_index", "identity", "similarity", "alignment_score"]
    result_df = pd.read_csv(args.fantasia_csv, usecols=["accession", "go_id", "organism"] + metric_cols,
                            dtype={"accession": str, "go_id": str, "organism": str})
    if result_df["accession"].isna().any():
        raise ValueError("FANTASIA contains a row without a protein query ID")
    validate_query_ids(result_df["accession"], proteins, "FANTASIA")
    go_df = result_df[result_df["go_id"].str.contains(r"GO:\d{7}\b", na=False)].copy()
    for metric in metric_cols:
        go_df[metric] = pd.to_numeric(go_df[metric], errors='raise')
    go_proteins = set(go_df["accession"].unique())
    go_genes = {map_protein_to_gene(p, gff_map, fallback_gene) for p in go_proteins}

    unannotated_proteins = proteins - go_proteins

    def pick_by_length(ids, reverse=False):
        if not ids:
            return None, 0
        # Sort ties by ID so summaries are stable across Python hash seeds.
        pid = min(ids, key=lambda p: ((-protein_lengths[p] if reverse else protein_lengths[p]), p))
        return pid, protein_lengths[pid]

    shortest_pid, shortest_length = pick_by_length(proteins)
    min_unannotated_pid, min_unannotated_length = pick_by_length(unannotated_proteins)

    # Use the closest GO-bearing hit if more than one reference was retained.
    best_hit = go_df.sort_values("distance", kind="stable").drop_duplicates(subset=["accession"])
    metric_bin_widths = {
        "distance": args.distance_bin_width,
        "reliability_index": 0.01,
        "identity": 0.02,
        "similarity": 0.02,
        "alignment_score": 500,
    }
    metric_plot_files = {}
    for metric in metric_cols:
        values = best_hit[metric].dropna().tolist()
        if not values:
            continue
        out_png = f"{out_prefix}_{metric}_distribution.png"
        plot_metric_distribution(values, out_png, metric_bin_widths[metric], metric)
        metric_plot_files[metric] = out_png

    # One protein, one count per organism: a protein can carry dozens of GO-term
    # rows from the same reference organism, so dedupe to (protein, organism)
    # pairs before tallying -- otherwise organisms with GO-term-heavy reference
    # proteins (e.g. well-studied human genes) dominate purely from row count.
    top_organisms = go_df.drop_duplicates(subset=["accession", "organism"])["organism"].value_counts().head(3)
    top3_sum = go_df.loc[go_df["organism"].isin(top_organisms.index), "accession"].nunique()

    def pct(n, d):
        return (n / d * 100) if d else 0

    n_proteins, n_genes, n_go_proteins, n_go_genes = len(proteins), len(genes), len(go_proteins), len(go_genes)

    out_files = {"protein": f"{out_prefix}_annotated_protein_go.tsv", "gene": f"{out_prefix}_annotated_gene_go.tsv"}
    for ids, out_file in ((go_proteins, out_files["protein"]), (go_genes, out_files["gene"])):
        with open(out_file, "w") as f_out:
            f_out.writelines(f"{i}\tGO annotated\n" for i in sorted(ids))

    summary_text = (
        "[Summary]\n"
        f"Total proteins: {n_proteins}\n"
        f"Total genes:    {n_genes}\n\n"
        "[GO Term Hit - Protein level]\n"
        f"Proteins with GO: {n_go_proteins} ({pct(n_go_proteins, n_proteins):.4f}%)\n"
        + (f"Shortest protein in FASTA: {shortest_pid} ({shortest_length} aa)\n"
           if shortest_pid else "Shortest protein in FASTA: none\n")
        + (f"Shortest unannotated protein in FASTA: {min_unannotated_pid} ({min_unannotated_length} aa)\n\n"
           if min_unannotated_pid else "Shortest unannotated protein in FASTA: none (all proteins annotated)\n\n")
        + "[GO Term Hit - Gene level]\n"
        f"Genes with GO: {n_go_genes} ({pct(n_go_genes, n_genes):.4f}%)\n\n"
        "[Top 3 Reference Organisms (GO source, one count per protein per organism)]\n"
        + "".join(
            f"{i}. {org}: {n} proteins "
            f"({pct(n, n_go_proteins):.4f}% of GO-annotated proteins, {pct(n, n_proteins):.4f}% of all proteins)\n"
            for i, (org, n) in enumerate(top_organisms.items(), start=1)
        )
        + f"Top 3 combined: {top3_sum} proteins "
        f"({pct(top3_sum, n_go_proteins):.4f}% of GO-annotated proteins, {pct(top3_sum, n_proteins):.4f}% of all proteins)\n"
        + "\n"
        "[Output Files]\n"
        f"GO-annotated proteins: {out_files['protein']}\n"
        f"GO-annotated genes:    {out_files['gene']}\n"
        + "".join(f"{metric} distribution: {path}\n" for metric, path in metric_plot_files.items())
    )
    print(summary_text)
    summary_file = f"{out_prefix}_summary.txt"
    with open(summary_file, "w") as f_out:
        f_out.write(summary_text)

def run_nr(args):
    gff_map = None
    if getattr(args, 'gff', None):
        unresolved_out = f"{args.outprefix}_gff_unresolved_protein_ids.tsv"
        gff_map = build_protein_to_gene_map_from_gff(args.gff, unresolved_out=unresolved_out)
    fallback_gene = protein_id_to_gene_id
    proteins = set()
    genes = set()
    with open(args.protein, "r") as f:
        for line in f:
            if line.startswith(">"):
                protein_id = line.strip().split()[0][1:]
                proteins.add(protein_id)
                gene_id = map_protein_to_gene(protein_id, gff_map, fallback_gene)
                genes.add(gene_id)
    hits_protein = set()
    hits_gene = set()
    unchar_proteins = set()
    hypot_proteins = set()
    low_quality_proteins = set()
    unnamed_proteins = set()
    unchar_genes = set()
    hypot_genes = set()
    low_quality_genes = set()
    unnamed_genes = set()
    species_counter = Counter()
    species_by_protein = {}
    with open(args.diamond_tsv, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            cols = line.split("\t")
            if len(cols) < 2:
                continue
            if cols[:2] == ["qseqid", "stitle"]:
                continue
            qseqid = cols[0].strip()
            stitle = cols[1].strip()
            hits_protein.add(qseqid)
            gene_id = map_protein_to_gene(qseqid, gff_map, fallback_gene)
            hits_gene.add(gene_id)
            stitle_lower = stitle.lower()
            if "uncharacterized" in stitle_lower:
                unchar_proteins.add(qseqid)
                unchar_genes.add(gene_id)
            if "hypothetical protein" in stitle_lower:
                hypot_proteins.add(qseqid)
                hypot_genes.add(gene_id)
            if "low quality protein" in stitle_lower:
                low_quality_proteins.add(qseqid)
                low_quality_genes.add(gene_id)
            if "unnamed protein product" in stitle_lower:
                unnamed_proteins.add(qseqid)
                unnamed_genes.add(gene_id)
            # Brackets within a protein name (e.g. [NADP]) are not the organism.
            match = re.search(r"\[([^\[\]]+)\]\s*$", stitle)
            if match:
                species = match.group(1).strip()
                previous_species = species_by_protein.setdefault(qseqid, set())
                if species not in previous_species:
                    species_counter[species] += 1
                    previous_species.add(species)
    validate_query_ids(hits_protein, proteins, "DIAMOND")
    num_proteins = len(proteins)
    num_hits_protein = len(hits_protein)
    pct_protein_hits = (num_hits_protein / num_proteins * 100) if num_proteins else 0
    num_genes = len(genes)
    num_hits_gene = len(hits_gene)
    pct_gene_hits = (num_hits_gene / num_genes * 100) if num_genes else 0
    def pct(count, denom):
        return (count / denom * 100) if denom else 0
    unchar_count_p = len(unchar_proteins)
    hypot_count_p = len(hypot_proteins)
    lowq_count_p = len(low_quality_proteins)
    unnamed_count_p = len(unnamed_proteins)
    unchar_pct_all_p = pct(unchar_count_p, num_proteins)
    hypot_pct_all_p = pct(hypot_count_p, num_proteins)
    lowq_pct_all_p = pct(lowq_count_p, num_proteins)
    unnamed_pct_all_p = pct(unnamed_count_p, num_proteins)
    unchar_pct_hits_p = pct(unchar_count_p, num_hits_protein)
    hypot_pct_hits_p = pct(hypot_count_p, num_hits_protein)
    lowq_pct_hits_p = pct(lowq_count_p, num_hits_protein)
    unnamed_pct_hits_p = pct(unnamed_count_p, num_hits_protein)
    unchar_count_g = len(unchar_genes)
    hypot_count_g = len(hypot_genes)
    lowq_count_g = len(low_quality_genes)
    unnamed_count_g = len(unnamed_genes)
    unchar_pct_all_g = pct(unchar_count_g, num_genes)
    hypot_pct_all_g = pct(hypot_count_g, num_genes)
    lowq_pct_all_g = pct(lowq_count_g, num_genes)
    unnamed_pct_all_g = pct(unnamed_count_g, num_genes)
    unchar_pct_hits_g = pct(unchar_count_g, num_hits_gene)
    hypot_pct_hits_g = pct(hypot_count_g, num_hits_gene)
    lowq_pct_hits_g = pct(lowq_count_g, num_hits_gene)
    unnamed_pct_hits_g = pct(unnamed_count_g, num_hits_gene)
    output_lines = []
    output_lines.append(f"Total proteins in FASTA: {num_proteins}")
    output_lines.append(f"Proteins with Diamond BLASTP hits: {num_hits_protein}")
    output_lines.append(f"Protein-level annotation percentage: {pct_protein_hits:.4f}%")
    output_lines.append("")
    output_lines.append(f"Total genes in FASTA: {num_genes}")
    output_lines.append(f"Genes with Diamond BLASTP hits: {num_hits_gene}")
    output_lines.append(f"Gene-level annotation percentage: {pct_gene_hits:.4f}%")
    output_lines.append("")
    output_lines.append("[Uncharacterized / Hypothetical / Low-quality / Unnamed] (Protein level)")
    output_lines.append("Counts among all proteins, plus two percentages:")
    output_lines.append("  1) % among ALL proteins")
    output_lines.append("  2) % among proteins WITH hits")
    output_lines.append("")
    output_lines.append("Uncharacterized:")
    output_lines.append(f"  Count: {unchar_count_p}")
    output_lines.append(f"  Among ALL proteins: {unchar_pct_all_p:.4f}%")
    output_lines.append(f"  Among proteins WITH hits: {unchar_pct_hits_p:.4f}%")
    output_lines.append("")
    output_lines.append("Hypothetical protein:")
    output_lines.append(f"  Count: {hypot_count_p}")
    output_lines.append(f"  Among ALL proteins: {hypot_pct_all_p:.4f}%")
    output_lines.append(f"  Among proteins WITH hits: {hypot_pct_hits_p:.4f}%")
    output_lines.append("")
    output_lines.append("Low quality protein:")
    output_lines.append(f"  Count: {lowq_count_p}")
    output_lines.append(f"  Among ALL proteins: {lowq_pct_all_p:.4f}%")
    output_lines.append(f"  Among proteins WITH hits: {lowq_pct_hits_p:.4f}%")
    output_lines.append("")
    output_lines.append("Unnamed protein product:")
    output_lines.append(f"  Count: {unnamed_count_p}")
    output_lines.append(f"  Among ALL proteins: {unnamed_pct_all_p:.4f}%")
    output_lines.append(f"  Among proteins WITH hits: {unnamed_pct_hits_p:.4f}%")
    output_lines.append("")
    output_lines.append("[Uncharacterized / Hypothetical / Low-quality / Unnamed] (Gene level)")
    output_lines.append("Counts among all genes, plus two percentages:")
    output_lines.append("  1) % among ALL genes")
    output_lines.append("  2) % among genes WITH hits")
    output_lines.append("")
    output_lines.append("Uncharacterized genes:")
    output_lines.append(f"  Count: {unchar_count_g}")
    output_lines.append(f"  Among ALL genes: {unchar_pct_all_g:.4f}%")
    output_lines.append(f"  Among genes WITH hits: {unchar_pct_hits_g:.4f}%")
    output_lines.append("")
    output_lines.append("Hypothetical genes:")
    output_lines.append(f"  Count: {hypot_count_g}")
    output_lines.append(f"  Among ALL genes: {hypot_pct_all_g:.4f}%")
    output_lines.append(f"  Among genes WITH hits: {hypot_pct_hits_g:.4f}%")
    output_lines.append("")
    output_lines.append("Low-quality genes:")
    output_lines.append(f"  Count: {lowq_count_g}")
    output_lines.append(f"  Among ALL genes: {lowq_pct_all_g:.4f}%")
    output_lines.append(f"  Among genes WITH hits: {lowq_pct_hits_g:.4f}%")
    output_lines.append("")
    output_lines.append("Unnamed-product genes:")
    output_lines.append(f"  Count: {unnamed_count_g}")
    output_lines.append(f"  Among ALL genes: {unnamed_pct_all_g:.4f}%")
    output_lines.append(f"  Among genes WITH hits: {unnamed_pct_hits_g:.4f}%")
    output_lines.append("")
    output_lines.append("[Informative Ratio Among Proteins With Hits]")
    informative_hits_p = hits_protein - (unchar_proteins | hypot_proteins | low_quality_proteins | unnamed_proteins)
    count_informative_p = len(informative_hits_p)
    ratio_informative_all_p = pct(count_informative_p, num_proteins)
    ratio_informative_hits_p = pct(count_informative_p, num_hits_protein)
    output_lines.append(f"  Informative proteins (hits): {count_informative_p}")
    output_lines.append(f"  Among ALL proteins: {ratio_informative_all_p:.4f}%")
    output_lines.append(f"  Among proteins WITH hits: {ratio_informative_hits_p:.4f}%")
    output_lines.append("")
    output_lines.append("[Informative Ratio Among Genes With Hits]")
    output_lines.append("  Definition: no hit-bearing isoform has an uncharacterized, hypothetical, low-quality or unnamed hit.")
    informative_hits_g = hits_gene - (unchar_genes | hypot_genes | low_quality_genes | unnamed_genes)
    count_informative_g = len(informative_hits_g)
    ratio_informative_all_g = pct(count_informative_g, num_genes)
    ratio_informative_hits_g = pct(count_informative_g, num_hits_gene)
    output_lines.append(f"  Informative genes (hits): {count_informative_g}")
    output_lines.append(f"  Among ALL genes: {ratio_informative_all_g:.4f}%")
    output_lines.append(f"  Among genes WITH hits: {ratio_informative_hits_g:.4f}%")
    output_lines.append("")
    informative_genes_file = f"{args.outprefix}.informative_gene_list.tsv"
    output_lines.append(f"Informative gene list written to: {informative_genes_file}")
    output_lines.append("---------------------------")
    # Sanity check: diamond-nr is expected to carry one hit row per protein, so a
    # single qseqid should never show up with more than one distinct organism.
    multi_organism_proteins = {q: sp for q, sp in species_by_protein.items() if len(sp) > 1}
    output_lines.append(f"Proteins whose hit(s) list more than one organism: {len(multi_organism_proteins)}")
    if multi_organism_proteins:
        for q in sorted(multi_organism_proteins):
            output_lines.append(f"  {q}: {', '.join(sorted(multi_organism_proteins[q]))}")
    output_lines.append("")
    if species_counter:
        most_common_3 = species_counter.most_common(3)
        top_species = {spec for spec, count in most_common_3}
        top_three_sum = sum(bool(species & top_species) for species in species_by_protein.values())
        top_three_ratio_all_p = pct(top_three_sum, num_proteins)
        top_three_ratio_hits_p = pct(top_three_sum, num_hits_protein)
        output_lines.append(f"Top three species total hits: {top_three_sum}")
        output_lines.append(f"  Among ALL proteins: {top_three_ratio_all_p:.4f}%")
        output_lines.append(f"  Among proteins WITH hits:  {top_three_ratio_hits_p:.4f}%")
        output_lines.append("")

    output_lines.append("Top 3 species among hits (and ratio among ALL proteins):")
    if species_counter:
        for i, (spec, count) in enumerate(species_counter.most_common(3), start=1):
            species_ratio_all = pct(count, num_proteins)
            output_lines.append(f"{i}. {spec} ({count} hits) => {species_ratio_all:.4f}% of all proteins")
    else:
        output_lines.append("No species found in annotation (check your input).")
    summary_text = "\n".join(output_lines)
    summary_filename = f"{args.outprefix}_diamond_nr_summary.txt"
    with open(summary_filename, "w") as out_file:
        out_file.write(summary_text)
    with open(informative_genes_file, "w") as out_g:
        for g in sorted(informative_hits_g):
            out_g.write(f"{g}\tInformative diamond blastp\n")
    print(summary_text)
    print(f"\nDetailed summary written to: {summary_filename}")

def main():
    parser = argparse.ArgumentParser(
        description="Combined script for Structural Annotation, InterPro, KAAS, and Diamond BLASTP (NR) processing."
    )
    subparsers = parser.add_subparsers(dest="cmd", required=True)

    structural_parser = subparsers.add_parser("structural",
        help="Structural Annotation mode (process GFF QC, gene biotype bp and average length, and non-coding/pseudogene coverage).")
    structural_parser.add_argument("-g", "--gff", required=True, help="Input GFF file")
    structural_parser.add_argument("-f", "--fasta", required=True, help="Input genome FASTA file (.fna)")
    structural_parser.add_argument("-b", "--basename", required=True, help="Base name for output files")
    structural_parser.add_argument("-o", "--outdir", default=".", help="Output directory for Structural mode files (default: current directory)")
    structural_parser.add_argument("-p", "--protein", help="Protein FASTA file (used for the protein sequence count reported in the summary).")
    structural_parser.add_argument("--split_scaffolds", nargs="+",
        help="List of scaffolds/chromosomes to report separately (e.g. mitochondria). "
             "These scaffolds are excluded from start/stop codon-feature checks.")
    structural_parser.add_argument("--hist-bin-size", type=int, default=None,
        help="Bin width (bp) for the gene-length histogram(s); bins extend all the way "
             "to the actual max length in the data, with no cutoff. Default: auto-computed "
             "per biotype via the Freedman-Diaconis rule (see auto_bin_size()). Pass a "
             "value here to override the auto-detection with a fixed width.")
    structural_parser.set_defaults(func=run_structural)

    ip = subparsers.add_parser("interpro", help="Process an InterProScan TSV file.")
    ip.add_argument("-p", "--protein", required=True, help="Input protein FASTA file")
    ip.add_argument("-i", "--interpro_tsv", required=True, help="InterProScan TSV file")
    ip.add_argument("-g", "--gff", help="Optional GFF3 file to map protein IDs to gene IDs via CDS->mRNA->gene (NCBI/RefSeq style).")
    ip.add_argument("-o", "--outprefix", default="interpro_output", help="Prefix for output annotation files.")
    ip.set_defaults(func=run_interpro)

    ka = subparsers.add_parser("kaas",
        help="Process a KAAS result file and generate a summary file. Usage: python eva_annotation.py kaas query.ko [outdir]")
    ka.add_argument("query", help="KAAS result file (e.g., query.ko)")
    ka.add_argument("outdir", nargs="?", default=".", help="Output directory (default: current directory)")
    ka.add_argument("-g", "--gff", help="Optional GFF3 file to map first-column protein IDs to gene IDs via CDS->mRNA->gene (NCBI/RefSeq style).")
    ka.set_defaults(func=run_kaas)

    fa = subparsers.add_parser("fantasia",
        help="Evaluate FANTASIA merged CSV output (protein/gene GO annotation coverage).")
    fa.add_argument("-p", "--protein", required=True, help="Path to the input protein FASTA file.")
    fa.add_argument("-c", "--fantasia_csv", required=True,
        help="Path to the FANTASIA merged CSV output (e.g. layer_0_merged.csv) with 'accession' and 'go_id' columns.")
    fa.add_argument("-g", "--gff", help="Optional GFF3 file to map protein IDs to gene IDs via CDS->mRNA->gene (NCBI/RefSeq style).")
    fa.add_argument("-o", "--outprefix", default="fantasia_output", help="Prefix for output files (default: 'fantasia_output').")
    fa.add_argument("--outdir", default=".", help="Output directory for fantasia mode files (default: current directory).")
    fa.add_argument("--distance-bin-width", type=float, default=0.01,
        help="Bin width for the best-hit distance histogram, used to help pick a distance_threshold (default: 0.01).")
    fa.set_defaults(func=run_fantasia)

    dn = subparsers.add_parser("diamond-nr", help="Evaluate Diamond BLASTP TSV output (NR database mode).")
    dn.add_argument("-p", "--protein", required=True, help="Path to the input protein FASTA file.")
    dn.add_argument("-d", "--diamond_tsv", required=True, help="Path to the Diamond BLASTP TSV output file.")
    dn.add_argument("-g", "--gff", help="Optional GFF3 file to map protein IDs to gene IDs via CDS->mRNA->gene (NCBI/RefSeq style).")
    dn.add_argument("-o", "--outprefix", default="output", help="Prefix for output files (default: 'output').")
    dn.set_defaults(func=run_nr)

    args = parser.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()
