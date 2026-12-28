#!/usr/bin/env python3
"""Shared intron generation for GFF preparation, with the existing tRNA CLI."""
import sys
import argparse
from collections import defaultdict

def parse_attributes(attr_str):
    """Parse semicolon‐separated attributes into a dictionary."""
    attrs = {}
    for token in attr_str.split(';'):
        token = token.strip()
        if token and '=' in token:
            key, value = token.split('=', 1)
            attrs[key] = value
    return attrs

def add_introns(lines, parent_types, numbered_ids=True):
    """Append missing exon-gap introns for the specified GFF parent types.

    Shared by tRNAscan postprocessing and lncRNA GFF preparation. Gaps are
    computed per parent after merging overlapping/adjacent exons. Existing rows
    are preserved, IDs avoid collisions, and numbering follows the strand.
    ``numbered_ids=False`` retains the single-intron tRNAscan ID/attribute style.
    """
    output = [line.rstrip('\n') for line in lines]
    parent_types = {kind.lower() for kind in parent_types}
    parents, used_ids = {}, set()
    exons, introns = defaultdict(list), defaultdict(set)
    for line in output:
        if not line.strip() or line.startswith('#'):
            continue
        fields = line.split('\t')
        if len(fields) != 9:
            continue
        attrs = parse_attributes(fields[8])
        identifier = attrs.get('ID')
        if identifier:
            used_ids.add(identifier)
        kind = fields[2].lower()
        locus = (fields[0], int(fields[3]), int(fields[4]), fields[6])
        if kind in parent_types and identifier:
            parents[identifier] = (locus, fields[1])
        elif kind in ('exon', 'intron'):
            for parent in attrs.get('Parent', '').split(','):
                if parent:
                    if kind == 'exon':
                        exons[parent].append(locus)
                    else:
                        introns[parent].add(locus)
    for parent_id, ((seq, start, end, strand), source) in parents.items():
        merged_exons = []
        for chrom, a, b, exon_strand in sorted(exons[parent_id], key=lambda x: x[1]):
            if chrom != seq or exon_strand != strand or not start <= a <= b <= end:
                raise ValueError(f'Exon incompatible with parent {parent_id}')
            if merged_exons and a <= merged_exons[-1][1] + 1:
                merged_exons[-1] = (merged_exons[-1][0], max(b, merged_exons[-1][1]))
            else:
                merged_exons.append((a, b))
        gaps = [(left[1] + 1, right[0] - 1) for left, right in zip(merged_exons, merged_exons[1:])]
        if strand == '-':
            gaps.reverse()
        for number, (a, b) in enumerate(gaps, 1):
            if (seq, a, b, strand) in introns[parent_id]:
                continue
            identifier = f'{parent_id}.intron{number}' if numbered_ids else f'{parent_id}.intron'
            while identifier in used_ids:
                number += 1
                identifier = f'{parent_id}.intron{number}'
            used_ids.add(identifier)
            attrs = f'ID={identifier};Parent={parent_id}' + ('' if numbered_ids else ';')
            output.append('\t'.join([seq, source, 'intron', str(a), str(b), '.', strand, '.', attrs]))
    return output

def flush_group(group, output):
    """
    Output the current gene group.
    
    Group is a dictionary with keys:
      'gene'     : the gene (or pseudogene) line,
      'exons'    : list of exon lines belonging to that gene,
      'gene_type': type from the gene's attribute (e.g. "tRNA" or "pseudogene")
    
    If gene_type is "tRNA" and there are exactly 2 exon lines,
    compute an intron and insert it immediately after the gene line.
    """
    if not group:
        return
    gene_line = group['gene']
    gene_type = group['gene_type'].lower()
    # Output the gene line first.
    output.append(gene_line)
    # For tRNA groups with exactly 2 exons, add an intron line.
    if gene_type == "trna" and len(group['exons']) == 2:
        fields = gene_line.split("\t")
        group_lines = [gene_line] + group['exons']
        completed = add_introns(group_lines, (fields[2],), numbered_ids=False)
        output.extend(completed[len(group_lines):])
    # Output exon lines (in their original order)
    for exon in group['exons']:
        output.append(exon)

def process_lines(lines):
    """
    Process input lines, grouping gene (or pseudogene) and their exons together.
    
    For tRNA groups with exactly two exon lines, computes an intron line from the 
    gap between the exons and inserts it immediately after the gene line.
    Other records are output unchanged.
    """
    output = []
    current_group = None
    for line in lines:
        line = line.rstrip("\n")
        if not line.strip() or len(line.split("\t")) < 9:
            output.append(line)
            continue
        fields = line.split("\t")
        feature = fields[2].lower()
        attrs = parse_attributes(fields[8])
        # Start a new group when a gene (or pseudogene) record is encountered.
        if feature in ("trna", "pseudogene"):
            flush_group(current_group, output)
            current_group = {
                'gene': line,
                'exons': [],
                'gene_type': attrs.get("gene_biotype", feature)
            }
        elif feature == "exon":
            # If there's an active group and this exon belongs to it, add it.
            if current_group:
                parent = parse_attributes(fields[8]).get("Parent", "")
                gene_id = parse_attributes(current_group['gene'].split("\t")[8]).get("ID", "")
                if parent == gene_id:
                    current_group['exons'].append(line)
                else:
                    flush_group(current_group, output)
                    current_group = None
                    output.append(line)
            else:
                output.append(line)
        else:
            flush_group(current_group, output)
            current_group = None
            output.append(line)
    flush_group(current_group, output)
    return output

def main():
    parser = argparse.ArgumentParser(
        description="Add intron lines to tRNA groups that have exactly two exons. "
                    "Pseudogene groups are left unchanged."
    )
    parser.add_argument("-i", "--input", help="Input file (default: STDIN)", default=None)
    parser.add_argument("-o", "--output", help="Output file (default: STDOUT)", default=None)
    args = parser.parse_args()

    # Read input either from file or STDIN.
    if args.input:
        with open(args.input, 'r') as f:
            lines = f.readlines()
    else:
        lines = sys.stdin.readlines()
    
    processed = process_lines(lines)
    
    # Write output to file or STDOUT.
    if args.output:
        with open(args.output, 'w') as f:
            f.write("\n".join(processed) + "\n")
    else:
        for line in processed:
            print(line)

if __name__ == "__main__":
    main()
