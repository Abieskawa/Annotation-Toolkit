import contextlib
import importlib.machinery
import importlib.util
import io
from pathlib import Path
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

source = Path(__file__).resolve().parents[1] / '06_annotation_qc' / 'eva_annotation.py'
if len(sys.argv) > 1 and Path(sys.argv[1]).is_file():
    source = Path(sys.argv.pop(1))
loader = importlib.machinery.SourceFileLoader('evaluator_under_test', str(source))
spec = importlib.util.spec_from_loader(loader.name, loader)
eva = importlib.util.module_from_spec(spec)
loader.exec_module(eva)
pd = eva.pd

def fixture(folder, split_only_lnc=False, biotypes=True):
    rows = []
    def add(seq, kind, start, end, identifier, parent=None, biotype=None):
        attrs = 'ID=' + identifier
        if parent:
            attrs += ';Parent=' + parent
        if biotypes and biotype:
            attrs += ';gene_biotype=' + biotype
        rows.append(f'{seq}\tfixture\t{kind}\t{start}\t{end}\t.\t+\t.\t{attrs}')
    add('chr1', 'gene', 2, 30, 'pc', biotype='protein_coding')
    for tid, start, end in (('pc.t1', 2, 15), ('pc.t2', 3, 16)):
        add('chr1', 'mRNA', start, end, tid, 'pc')
        add('chr1', 'exon', start, end, tid + '.exon', tid)
        add('chr1', 'start_codon', start, start + 2, tid + '.start', tid)
        add('chr1', 'stop_codon', end - 2, end, tid + '.stop', tid)
    lnc_seq = 'MT' if split_only_lnc else 'chr1'
    lnc_pos = 20 if split_only_lnc else 50
    add(lnc_seq, 'gene', lnc_pos, lnc_pos, 'lnc', biotype='lncRNA')
    add(lnc_seq, 'lnc_RNA', lnc_pos, lnc_pos, 'lnc.t1', 'lnc')
    add(lnc_seq, 'exon', lnc_pos, lnc_pos, 'lnc.e1', 'lnc.t1')
    add('chr1', 'gene', 70, 80, 'other', biotype='misc_RNA')
    add('chr1', 'mRNA', 70, 80, 'other.t1', 'other')
    add('chr1', 'exon', 70, 80, 'other.e1', 'other.t1')
    add('chr1', 'biological_region', 91, 92, 'region1')
    add('chr1', 'biological_region', 92, 94, 'region2')
    add('chr1', 'pseudogene', 100, 101, 'pseudo1')
    add('chr1', 'pseudogene', 105, 107, 'pseudo2')
    add('MT', 'gene', 2, 10, 'mtpc', biotype='protein_coding')
    add('MT', 'mRNA', 2, 10, 'mtpc.t1', 'mtpc')
    add('MT', 'exon', 2, 10, 'mtpc.e1', 'mtpc.t1')
    (folder / 'fixture.gff').write_text('\n'.join(rows) + '\n')
    (folder / 'fixture.fa').write_text('>chr1\n' + 'A' * 120 + '\n>MT\n' + 'A' * 30 + '\n>unannotated\n' + 'A' * 50 + '\n')
    return SimpleNamespace(gff=str(folder / 'fixture.gff'), fasta=str(folder / 'fixture.fa'),
                           basename='test', outdir=str(folder / 'new_output'), protein=None,
                           split_scaffolds=None, hist_bin_size=None)

def run_fixture(folder, split=None, split_only_lnc=False, biotypes=True):
    args = fixture(folder, split_only_lnc=split_only_lnc, biotypes=biotypes)
    args.split_scaffolds = split
    # These small tests isolate reporting logic. The real-data rerun invokes real gff3_QC.
    Path(args.outdir).mkdir(exist_ok=True)
    with patch.object(eva.subprocess, 'run', return_value=subprocess.CompletedProcess([], 0)) as qc:
        with patch.object(eva, 'plot_bar'), contextlib.redirect_stdout(io.StringIO()):
            eva.run_structural(args)
    assert qc.call_count == 1
    return (Path(args.outdir) / 'test_additional_validation.txt').read_text()

class EvaluatorRegressionTests(unittest.TestCase):
    def test_histogram_boundary_values_are_counted_once(self):
        values = [1, 9, 10, 11, 19, 20, 21]
        centers, counts, labels = eva.custom_binning(values, 10)
        self.assertEqual(counts, [2, 3, 2])
        self.assertEqual(sum(counts), len(values))
        self.assertEqual(labels, ['<10', '10-19', '20-29'])

    def test_histogram_median_uses_matching_bins(self):
        for value, expected in ((9.5, 0), (10, 1), (19.5, 1), (20, 2)):
            with self.subTest(value=value):
                self.assertEqual(eva.find_bin_index(value, 10), expected)

    def test_histogram_rejects_nonpositive_width(self):
        for width in (0, -1):
            with self.subTest(width=width), self.assertRaises(ValueError):
                eva.custom_binning([], width)

    def test_automatic_bins_remain_bounded_for_identical_lengths(self):
        width = eva.auto_bin_size([1000000] * 4)
        self.assertLessEqual(1000000 / width, eva.MAX_READABLE_BINS)

    def test_automatic_bins_remain_bounded_for_one_gene(self):
        width = eva.auto_bin_size([1000000])
        self.assertLessEqual(1000000 / width, eva.MAX_READABLE_BINS)

    def test_single_base_gene_is_one_base(self):
        frame = pd.DataFrame([{'gene_biotype': 'lncRNA', 'start': 7, 'end': 7}])
        self.assertEqual(eva.biotype_length_stats(frame, 'lncRNA'), (1, 1))

    def test_single_exon_gene_can_have_multiple_isoforms(self):
        tx = pd.DataFrame([{'ID': 'a.1', 'Parent': 'a'}, {'ID': 'a.2', 'Parent': 'a'}])
        exons = pd.DataFrame([{'ID': 'e1', 'Parent': 'a.1'}, {'ID': 'e2', 'Parent': 'a.2'}])
        self.assertEqual(eva.compute_transcript_exon_stats({'a'}, tx, exons), (2, 2, 1))

    def test_multi_exon_isoform_excludes_gene_from_single_exon_count(self):
        tx = pd.DataFrame([{'ID': 'a.1', 'Parent': 'a'}, {'ID': 'a.2', 'Parent': 'a'}])
        exons = pd.DataFrame([{'ID': 'e1', 'Parent': 'a.1'}, {'ID': 'e2', 'Parent': 'a.2'}, {'ID': 'e3', 'Parent': 'a.2'}])
        self.assertEqual(eva.compute_transcript_exon_stats({'a'}, tx, exons), (2, 3, 0))

    def test_spliced_lengths_are_inclusive(self):
        exons = pd.DataFrame([{'Parent': 'tx', 'start': 1, 'end': 1}, {'Parent': 'tx', 'start': 10, 'end': 11}])
        self.assertEqual(eva.transcript_spliced_lengths(exons, {'tx'}), [3])

    def test_union_coverage_does_not_double_count_overlap(self):
        frame = pd.DataFrame([{'seqid': seq, 'start': start, 'end': end} for seq, start, end in
                              [('chr1', 1, 1), ('chr1', 1, 3), ('chr1', 4, 5), ('chr2', 1, 1)]])
        self.assertEqual(eva.calculate_total_interval_bp(frame), 6)

    def test_split_codon_with_three_bases_is_valid(self):
        mrna = {'ID': 'tx', 'seqid': 'chr1', 'start': 1, 'end': 30, 'strand': '+'}
        frame = pd.DataFrame([{'Parent': 'tx', 'seqid': 'chr1', 'strand': '+', 'start': s, 'end': e} for s, e in [(10, 10), (20, 21)]])
        self.assertEqual(eva.check_codon(mrna, frame.groupby('Parent'), 'start'), '')

    def test_malformed_two_base_codon_is_reported(self):
        mrna = {'ID': 'tx', 'seqid': 'chr1', 'start': 1, 'end': 30, 'strand': '+'}
        frame = pd.DataFrame([{'Parent': 'tx', 'seqid': 'chr1', 'strand': '+', 'start': 10, 'end': 11}])
        self.assertIn('expected 3', eva.check_codon(mrna, frame.groupby('Parent'), 'start'))

    def test_codon_checks_exclude_split_scaffolds(self):
        for biotypes in (True, False):
            with self.subTest(biotypes=biotypes), tempfile.TemporaryDirectory() as temp:
                report = run_fixture(Path(temp), split=['MT'], biotypes=biotypes)
                self.assertNotIn('mRNA mtpc.t1 has no', report)
                expected = 0 if biotypes else 1  # Unclassified other.t1 has no codon records.
                self.assertIn(f'Start codon issues: {expected}\n', report)
                self.assertIn(f'Stop codon issues: {expected}\n', report)

    def test_codon_checks_include_all_scaffolds_without_split(self):
        with tempfile.TemporaryDirectory() as temp:
            report = run_fixture(Path(temp))
        self.assertIn('mRNA mtpc.t1 has no start codon defined.', report)
        self.assertIn('mRNA mtpc.t1 has no stop codon defined.', report)

    def test_no_split_report_and_full_fasta_denominator(self):
        with tempfile.TemporaryDirectory() as temp:
            report = run_fixture(Path(temp))
        self.assertIn('Genome size: 200\n', report)
        self.assertIn('Median lncRNA gene length: 1 bp', report)
        self.assertIn('Protein-coding genes: 2\n', report)
        self.assertIn('mRNAs (transcripts, unique): 3\n', report)
        self.assertIn('Single-exon protein-coding genes: 2\n', report)
        self.assertIn('Median mRNA (transcript, spliced) length: 14 bp', report)
        self.assertIn('Average mRNA (transcript, spliced) length: 12.3333 bp', report)

    def test_split_report_scopes_and_unannotated_scaffold(self):
        with tempfile.TemporaryDirectory() as temp:
            report = run_fixture(Path(temp), split=['MT'])
        self.assertIn('Genome size (Non-Split): 170\n', report)
        self.assertIn('Genome size (Split): 30\n', report)
        self.assertIn('mRNAs (transcripts, unique): 2\n', report)
        self.assertIn('Average mRNA (transcript, spliced) length: 14.0000 bp', report)
        self.assertIn('Single-exon protein-coding genes: 1\n', report)

    def test_lncRNA_present_only_on_split_scaffold_is_reported(self):
        with tempfile.TemporaryDirectory() as temp:
            report = run_fixture(Path(temp), split=['MT'], split_only_lnc=True)
        self.assertIn('lncRNA genes: 1\n', report)
        self.assertIn('Median lncRNA transcript (spliced) length: 1 bp', report)

    def test_missing_biotype_report_does_not_crash(self):
        with tempfile.TemporaryDirectory() as temp:
            report = run_fixture(Path(temp), biotypes=False)
        self.assertIn('Genes (unique): 4\n', report)
        self.assertIn('No gene_biotype attribute available', report)

    def test_missing_output_directory_is_created(self):
        with tempfile.TemporaryDirectory() as temp:
            args = fixture(Path(temp))
            with patch.object(eva.subprocess, 'run', return_value=subprocess.CompletedProcess([], 0)):
                with patch.object(eva, 'plot_bar'), contextlib.redirect_stdout(io.StringIO()):
                    eva.run_structural(args)
            self.assertTrue((Path(args.outdir) / 'test_additional_validation.txt').is_file())

    def test_non_gene_coverage_uses_union_and_inclusive_mean(self):
        with tempfile.TemporaryDirectory() as temp:
            report = run_fixture(Path(temp))
        pseudo = report.split('Pseudogene Coverage:\n', 1)[1].split('\n\n', 1)[0]
        region = report.split('Biological Region Coverage:\n', 1)[1].split('-------------------------', 1)[0]
        self.assertIn('Total bp: 5\n', pseudo)
        self.assertIn('Average length: 2.5000 bp', pseudo)
        self.assertIn('Total bp: 4\n', region)
        self.assertIn('Average length: 2.5000 bp', region)

    def test_current_protein_suffix_mapping(self):
        for pid in ('gene.p', 'gene.p1', 'gene.p12'):
            self.assertEqual(eva.protein_id_to_gene_id(pid), 'gene')
        self.assertEqual(eva.protein_id_to_gene_id('gene.with.dots.p2'), 'gene.with.dots')

if __name__ == '__main__':
    unittest.main(verbosity=2)
