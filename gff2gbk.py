#!/usr/bin/env python3
"""
Mitochondrial FASTA + GFF/GenBank to GenBank converter.
GFF inputs use RefSeq-style names; GenBank inputs preserve existing annotations.
An optional five-column feature table supports NCBI organelle submissions.
Run python gff2gbk.py --help for input notes and a Japanese-eel example.
"""

import sys
import os
import argparse
from copy import deepcopy
from datetime import datetime
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature, FeatureLocation, ExactPosition

# Standard mitochondrial gene mappings following RefSeq conventions
MITO_GENE_MAP = {
    # NADH dehydrogenase genes
    'ND1': {'gene': 'ND1', 'product': 'NADH dehydrogenase subunit 1'},
    'ND2': {'gene': 'ND2', 'product': 'NADH dehydrogenase subunit 2'},
    'ND3': {'gene': 'ND3', 'product': 'NADH dehydrogenase subunit 3'},
    'ND4': {'gene': 'ND4', 'product': 'NADH dehydrogenase subunit 4'},
    'ND4L': {'gene': 'ND4L', 'product': 'NADH dehydrogenase subunit 4L'},
    'ND5': {'gene': 'ND5', 'product': 'NADH dehydrogenase subunit 5'},
    'ND6': {'gene': 'ND6', 'product': 'NADH dehydrogenase subunit 6'},
    
    # Cytochrome oxidase genes
    'COX1': {'gene': 'COX1', 'product': 'cytochrome c oxidase subunit I'},
    'COX2': {'gene': 'COX2', 'product': 'cytochrome c oxidase subunit II'},
    'COX3': {'gene': 'COX3', 'product': 'cytochrome c oxidase subunit III'},
    'COI': {'gene': 'COX1', 'product': 'cytochrome c oxidase subunit I'},
    'COII': {'gene': 'COX2', 'product': 'cytochrome c oxidase subunit II'},
    'COIII': {'gene': 'COX3', 'product': 'cytochrome c oxidase subunit III'},
    
    # Cytochrome b
    'CYTB': {'gene': 'CYTB', 'product': 'cytochrome b'},
    'COB': {'gene': 'CYTB', 'product': 'cytochrome b'},
    
    # ATP synthase
    'ATP6': {'gene': 'ATP6', 'product': 'ATP synthase F0 subunit 6'},
    'ATP8': {'gene': 'ATP8', 'product': 'ATP synthase F0 subunit 8'},
    
    # Ribosomal RNAs - FIXED: gene should be same as note
    'RRN12': {'gene': '12S ribosomal RNA', 'product': 's-rRNA', 'note': '12S ribosomal RNA'},
    'RRN16': {'gene': '16S ribosomal RNA', 'product': 'l-rRNA', 'note': '16S ribosomal RNA'},
    'RRNS': {'gene': '12S ribosomal RNA', 'product': 's-rRNA', 'note': '12S ribosomal RNA'},
    'RRNL': {'gene': '16S ribosomal RNA', 'product': 'l-rRNA', 'note': '16S ribosomal RNA'},
    '12S': {'gene': '12S ribosomal RNA', 'product': 's-rRNA', 'note': '12S ribosomal RNA'},
    '16S': {'gene': '16S ribosomal RNA', 'product': 'l-rRNA', 'note': '16S ribosomal RNA'},
    'S-RRNA': {'gene': '12S ribosomal RNA', 'product': 's-rRNA', 'note': '12S ribosomal RNA'},
    'L-RRNA': {'gene': '16S ribosomal RNA', 'product': 'l-rRNA', 'note': '16S ribosomal RNA'},
}

# tRNA amino acid mappings - MODIFIED to match RefSeq format
TRNA_MAP = {
    'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
    'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
    'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
    'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val'
}

def parse_gene_info(feature_type, qualifiers):
    """Parse gene information following RefSeq standards"""
    
    # Get name from various qualifier fields
    name = None
    for key in ['gene', 'Name', 'ID', 'product']:
        if key in qualifiers:
            name = qualifiers[key]
            if isinstance(name, list):
                name = name[0]
            break
    
    if not name:
        name = feature_type
    
    name = name.upper().strip()
    
    # Handle standard mitochondrial genes
    if name in MITO_GENE_MAP:
        return MITO_GENE_MAP[name]
    
    # Handle tRNA genes - MODIFIED LOGIC: gene and product should be same
    if 'TRN' in name or 'TRNA' in name:
        # Extract amino acid and codon from various formats
        if '(' in name:
            # Format: trnL2(taa) or TRN-A(UGC)
            aa_part = name.split('(')[0]
            codon_part = name.split('(')[1].split(')')[0].upper()
            
            # Extract amino acid letter
            if 'TRN' in aa_part:
                aa = aa_part.replace('TRN', '').replace('TRNA', '').replace('-', '').strip()
                # Remove numbers (like L2 -> L)
                aa = ''.join([c for c in aa if c.isalpha()])
                if len(aa) >= 1:
                    aa = aa[0]  # Take first letter
                    if aa in TRNA_MAP:
                        trna_name = f'tRNA-{TRNA_MAP[aa]}'
                        return {'gene': trna_name, 'product': trna_name}
        elif '-' in name:
            # Format: TRNA-ALA
            parts = name.split('-')
            if len(parts) > 1:
                aa = parts[1][:3]
                if aa in ['ALA', 'ARG', 'ASN', 'ASP', 'CYS', 'GLN', 'GLU', 'GLY', 'HIS', 'ILE',
                         'LEU', 'LYS', 'MET', 'PHE', 'PRO', 'SER', 'THR', 'TRP', 'TYR', 'VAL']:
                    trna_name = f'tRNA-{aa.capitalize()}'
                    return {'gene': trna_name, 'product': trna_name}
    
    # Default fallback
    return {'gene': name, 'product': name}

def create_refseq_features(gff_file, seq_record):
    """Create RefSeq-style features from GFF"""

    if os.path.splitext(gff_file)[1].lower() in ('.gb', '.gbk', '.gbf', '.genbank'):
        annotation = SeqIO.read(gff_file, 'genbank')
        if annotation.id != seq_record.id or str(annotation.seq).upper() != str(seq_record.seq).upper():
            raise ValueError('GenBank sequence ID and sequence must match the input FASTA')
        features = deepcopy(annotation.features)
        for feature in features:
            # MitoZ can describe an incomplete TAA stop in a note without
            # providing the corresponding transl_except qualifier.
            note = ' '.join(feature.qualifiers.get('note', []))
            if feature.type != 'CDS' or 'TAA stop codon is completed' not in note:
                continue
            offset = int(feature.qualifiers.get('codon_start', ['1'])[0]) - 1
            coding = feature.extract(seq_record.seq)[offset:]
            remainder = len(coding) % 3
            if remainder and not feature.qualifiers.get('transl_except'):
                if str(coding[-remainder:]).upper() not in ('T', 'TA'):
                    raise ValueError('Incomplete-stop note does not match the CDS sequence')
                positions = list(feature.location)[-remainder:]
                start, end = min(positions) + 1, max(positions) + 1
                location = str(start) if start == end else f'{start}..{end}'
                if feature.location.strand == -1:
                    location = f'complement({location})'
                feature.qualifiers['transl_except'] = [f'(pos:{location},aa:TERM)']
        return features
    
    features = []
    
    with open(gff_file, 'r') as handle:
        for line_num, line in enumerate(handle, 1):
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            
            parts = line.split('\t')
            if len(parts) < 8:
                continue
            
            try:
                seqid, source, feature_type, start, end, score, strand, phase = parts[:8]
                attributes = parts[8] if len(parts) > 8 else ""
                
                # Only process features matching our sequence
                if seqid != seq_record.id:
                    continue
                
                # Parse attributes
                attr_dict = {}
                if attributes:
                    for attr in attributes.split(';'):
                        if '=' in attr:
                            key, value = attr.split('=', 1)
                            attr_dict[key.strip()] = value.strip().strip('"')
                
                # Create location
                start_pos = int(start) - 1
                end_pos = int(end)
                strand_val = -1 if strand == '-' else 1
                location = FeatureLocation(start_pos, end_pos, strand=strand_val)
                
                # Get gene information
                gene_info = parse_gene_info(feature_type, attr_dict)
                
                # Create appropriate qualifiers based on feature type
                qualifiers = {}
                
                if feature_type.lower() == 'gene':
                    if gene_info['gene']:
                        qualifiers['gene'] = gene_info['gene']
                    
                elif feature_type.lower() == 'cds':
                    if gene_info['gene']:
                        qualifiers['gene'] = gene_info['gene']
                    qualifiers['codon_start'] = '1'
                    qualifiers['transl_table'] = '2'  # Mitochondrial genetic code
                    qualifiers['product'] = gene_info['product']
                    
                    # Add note for special cases
                    if 'partial' in str(attr_dict.get('Note', '')).lower():
                        if start_pos == 0:  # Starts at beginning
                            qualifiers['note'] = 'start codon not determined'
                        qualifiers['transl_except'] = f'(pos:{end_pos},aa:TERM)'
                        qualifiers['note'] = qualifiers.get('note', '') + '; TAA stop codon is completed by the addition of 3\' A residues to the mRNA'
                    
                elif feature_type.lower() == 'trna':
                    # FIXED: both gene and product should be same for tRNA
                    if gene_info['gene']:
                        qualifiers['gene'] = gene_info['gene']
                    qualifiers['product'] = gene_info['product']
                    
                    # Add codon recognition if available - MODIFIED
                    if 'codon_recognized' in attr_dict:
                        qualifiers['codon_recognized'] = attr_dict['codon_recognized']
                    elif '(' in str(attr_dict.get('Name', '')):
                        # Extract from name like trnL(taa)
                        name_val = attr_dict['Name']
                        if '(' in name_val:
                            codon = name_val.split('(')[1].split(')')[0].upper()
                            if len(codon) == 3:
                                qualifiers['codon_recognized'] = codon
                    
                elif feature_type.lower() == 'rrna':
                    # FIXED: gene should be filled with note content
                    if gene_info['gene']:
                        qualifiers['gene'] = gene_info['gene']
                    qualifiers['product'] = gene_info['product']
                    if 'note' in gene_info:
                        qualifiers['note'] = gene_info['note']
                
                else:
                    # For other feature types, preserve original qualifiers
                    qualifiers.update(attr_dict)
                    if gene_info['gene']:
                        qualifiers['gene'] = gene_info['gene']
                    if 'product' not in qualifiers:
                        qualifiers['product'] = gene_info['product']
                
                # Create feature
                feature = SeqFeature(
                    location=location,
                    type=feature_type,
                    qualifiers=qualifiers
                )
                features.append(feature)
                
            except Exception as e:
                print(f"Warning: Error processing line {line_num}: {e}")
                continue
    
    return features

def write_feature_table(record, output_file):
    """Write organelle annotations without accession IDs assigned by NCBI."""
    qualifiers = ('gene', 'product', 'codon_start', 'transl_table',
                  'transl_except', 'note', 'exception', 'pseudo')
    os.makedirs(os.path.dirname(output_file) or '.', exist_ok=True)
    with open(output_file, 'w') as handle:
        handle.write(f'>Feature {record.id}\n')
        for feature in record.features:
            if feature.type == 'source':
                continue  # Source metadata is entered separately in SP-GenBank.
            for index, part in enumerate(feature.location.parts):
                if (not isinstance(part.start, ExactPosition) or
                        not isinstance(part.end, ExactPosition) or part.ref or
                        part.strand not in (-1, 1)):
                    raise ValueError('Feature table export requires exact, local, stranded locations')
                start, end = int(part.start) + 1, int(part.end)
                if part.strand == -1:
                    start, end = end, start
                key = feature.type if index == 0 else ''
                handle.write(f'{start}\t{end}\t{key}\n')
            for key in qualifiers:
                values = feature.qualifiers.get(key, [])
                for value in values if isinstance(values, list) else [values]:
                    value = ' '.join(str(value).split())
                    handle.write(f'\t\t\t{key}\t{value}\n')


def create_refseq_genbank(fasta_file, gff_file, output_file, organism, division="VRT", feature_table=None):
    """Create RefSeq-style GenBank file"""
    
    # Load sequence
    with open(fasta_file, 'r') as handle:
        sequences = list(SeqIO.parse(handle, 'fasta'))
    
    if not sequences:
        print("Error: No sequences found in FASTA file")
        return
    
    if len(sequences) > 1:
        print(f"Found {len(sequences)} sequences:")
        for i, seq in enumerate(sequences):
            print(f"  {i+1}. {seq.id} ({len(seq.seq):,} bp)")
        
        choice = input("Enter sequence number to use (or press Enter for first): ").strip()
        if choice.isdigit() and 1 <= int(choice) <= len(sequences):
            seq_record = sequences[int(choice) - 1]
        else:
            seq_record = sequences[0]
        print(f"Using: {seq_record.id}")
    else:
        seq_record = sequences[0]
    
    print(f"Sequence: {seq_record.id} ({len(seq_record.seq):,} bp)")
    
    # Create features
    features = create_refseq_features(gff_file, seq_record)
    for feature in features:
        if feature.type == 'source':
            feature.qualifiers['organism'] = [organism]
    print(f"Created {len(features)} features")
    
    # Detect genome type
    is_mitochondrial = (
        len(seq_record.seq) < 25000 and
        any('ND' in str(f.qualifiers.get('gene', '')) or 
            'COX' in str(f.qualifiers.get('gene', '')) for f in features)
    )
    
    # Create GenBank record
    gb_record = SeqRecord(
        seq_record.seq,
        id=seq_record.id,
        name=seq_record.id[:10],  # GenBank name limit
        description=f"{organism} mitochondrion, complete genome" if is_mitochondrial else f"{organism}",
        features=features
    )
    
    # Set RefSeq-style annotations
    gb_record.annotations = {
        "molecule_type": "DNA",
        "organism": organism,
        "topology": "circular" if is_mitochondrial else "linear",
        "data_file_division": division,
        "date": datetime.now().strftime("%d-%b-%Y").upper(),
        "accessions": [seq_record.id],
        "sequence_version": 1,
        "keywords": ["RefSeq"] if not is_mitochondrial else [],
        "source": f"mitochondrion {organism}" if is_mitochondrial else organism,
    }
    
    # Add taxonomy (basic eukaryotic hierarchy)
    if is_mitochondrial:
        if division == "VRT":  # Vertebrate
            gb_record.annotations["taxonomy"] = [
                "Eukaryota", "Metazoa", "Chordata", "Craniata", "Vertebrata", 
                "Euteleostomi", "Actinopterygii"
            ]
        elif division == "INV":  # Invertebrate
            gb_record.annotations["taxonomy"] = [
                "Eukaryota", "Metazoa"
            ]
        else:
            gb_record.annotations["taxonomy"] = ["Eukaryota"]
    else:
        gb_record.annotations["taxonomy"] = ["Eukaryota"]
    
    # Add source feature if not present
    has_source = any(f.type == "source" for f in gb_record.features)
    if not has_source:
        source_qualifiers = {
            "organism": organism,
            "mol_type": "genomic DNA"
        }
        
        if is_mitochondrial:
            source_qualifiers["organelle"] = "mitochondrion"
        
        source_feature = SeqFeature(
            location=FeatureLocation(0, len(gb_record.seq)),
            type="source",
            qualifiers=source_qualifiers
        )
        gb_record.features.insert(0, source_feature)
    
    # Write GenBank file
    try:
        os.makedirs(os.path.dirname(output_file) or '.', exist_ok=True)
        with open(output_file, 'w') as handle:
            SeqIO.write(gb_record, handle, 'genbank')
        if feature_table:
            write_feature_table(gb_record, feature_table)
            print(f'NCBI feature table created: {feature_table}')
        
        print(f"\nRefSeq-style GenBank file created: {output_file}")
        print(f"Features: {len(gb_record.features)}")
        print(f"Topology: {gb_record.annotations['topology']}")
        print(f"Division: {gb_record.annotations['data_file_division']}")
        
        # Feature summary
        feature_counts = {}
        for f in gb_record.features:
            ftype = f.type
            feature_counts[ftype] = feature_counts.get(ftype, 0) + 1
        
        print("\nFeature summary:")
        for ftype, count in sorted(feature_counts.items()):
            print(f"  {ftype}: {count}")
        
    except Exception as e:
        print(f"Error writing GenBank file: {e}")
        sys.exit(1)

def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=r"""
Japanese-eel example (run from /home/abieskawa/output/japanese_eel):
  conda run -n assembly_annotation python /home/abieskawa/output/Annotation-Toolkit/gff2gbk.py \
    06_mitoz_adjusted/JPeel5_2_mito_adjusted.fa \
    06_mitoz_adjusted/mitoz.JPeel5_2_mito_adjusted.fa.result/mitoz_JPeel5_2_mito_adjusted.fa_mitoscaf.fa.gbf \
    06_mitoz_adjusted/JPeel6_5_mito.gbk \
    "Anguilla japonica" VRT --feature-table 06_mitoz_adjusted/JPeel6_5_mito.tbl

Input and output notes:
  - Use the mitochondrial-only FASTA. Its ID must match the first GFF column
    (MT in this case). Multiple FASTA records prompt for a sequence choice.
  - Prefer the original MitoZ GenBank (.gb/.gbk/.gbf) annotation: it preserves
    strands, products, translations, and incomplete-stop notes. The sequence
    and ID must match the FASTA. No temporary corrected GFF is needed.
  - The mitochondrial FASTA still uses JPeel5_2 because its sequence was
    retained when the nuclear assembly changed.
  - Check feature coordinates, strands, and gene names before conversion.
    This script formats existing annotations; it does not repair or rotate them.
  - CDS/tRNA/rRNA rows need recognizable gene or Name attributes, e.g. ND1,
    COX1, trnP(ugg), RRN12. Generic CDS-1/tRNA-1 labels are not resolved through
    Parent attributes.
  - GFF-derived CDS records use genetic code 2 and codon_start 1. GenBank
    input preserves those qualifiers. Division changes metadata only.
  - Existing output files are overwritten; preserve the original MitoZ input.
  - For an organelle-only NCBI submission, upload the FASTA and the optional
    five-column .tbl in SP-GenBank, and supply source metadata there.
    The .gbk is for review; successful conversion is not NCBI validation.
  - Division codes: VRT (vertebrate), INV (invertebrate), PLN (plant),
    BCT (bacterial), UNC (unclassified).
""")
    parser.add_argument('fasta', help='Mitochondrial FASTA')
    parser.add_argument('annotation', help='GFF or original annotated GenBank file')
    parser.add_argument('output', help='Output GenBank file (.gbk)')
    parser.add_argument('organism', help='Quoted organism name')
    parser.add_argument('division', nargs='?', default='VRT')
    parser.add_argument('--feature-table', help='Optional NCBI five-column .tbl output')
    args = parser.parse_args()
    fasta_file, gff_file = args.fasta, args.annotation
    output_file, organism, division = args.output, args.organism, args.division
    
    # Check files exist
    for f in [fasta_file, gff_file]:
        if not os.path.exists(f):
            print(f"Error: File not found: {f}")
            sys.exit(1)
    
    print(f"Creating RefSeq-style GenBank file for: {organism}")
    print(f"Division: {division}")
    print("-" * 50)
    
    create_refseq_genbank(fasta_file, gff_file, output_file, organism, division, args.feature_table)

if __name__ == "__main__":
    main()
