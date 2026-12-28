import contextlib
import importlib.util
import io
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

spec = importlib.util.spec_from_file_location('eva_functional', Path(__file__).resolve().parents[1] / '06_annotation_qc' / 'eva_annotation.py')
eva = importlib.util.module_from_spec(spec)
spec.loader.exec_module(eva)


def interpro_row(pid, ipr='-', go='-', description='description'):
    return '\t'.join([pid, 'md5', '3', 'Pfam', 'PF001', description, '1', '3', '1e-5', 'T', 'date', ipr, 'description', go, '-'])


class FunctionalEvaluatorTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.protein = self.root / 'proteins.fa'
        self.protein.write_text('>gene.with.dots.p\nMAA\n>gene.with.dots.p1\nM\n>other.p2\nMA\n')
        self.args = SimpleNamespace(protein=str(self.protein), gff=None,
                                    outprefix=str(self.root / 'out'), outdir=str(self.root), distance_bin_width=0.01)

    def run_mode(self, mode):
        with contextlib.redirect_stdout(io.StringIO()):
            mode(self.args)

    def ids(self, name):
        return {line.split('\t')[0] for line in (self.root / name).read_text().splitlines()}

    def interpro(self, rows):
        path = self.root / 'interpro.tsv'
        path.write_text('\n'.join(rows) + '\n')
        self.args.interpro_tsv = str(path)

    def diamond(self, rows):
        path = self.root / 'diamond.tsv'
        path.write_text('qseqid\tstitle\n' + '\n'.join(rows) + '\n')
        self.args.diamond_tsv = str(path)

    def fantasia(self, rows):
        path = self.root / 'fantasia.csv'
        eva.pd.DataFrame(rows, columns=['accession', 'go_id', 'organism', 'distance', 'reliability_index', 'identity', 'similarity', 'alignment_score']).to_csv(path, index=False)
        self.args.fantasia_csv = str(path)

    def test_interpro_counts_both_suffixes_and_collapses_only_gene_level(self):
        self.interpro([interpro_row('gene.with.dots.p', 'IPR000001'),
                       interpro_row('gene.with.dots.p1', 'IPR000002', 'GO:0000001')])
        self.run_mode(eva.run_interpro)
        self.assertEqual(self.ids('out_annotated_protein_ipr.tsv'), {'gene.with.dots.p', 'gene.with.dots.p1'})
        self.assertEqual(self.ids('out_annotated_gene_ipr.tsv'), {'gene.with.dots'})

    def test_interpro_uses_annotation_columns_not_description_text(self):
        self.interpro([interpro_row('gene.with.dots.p', description='IPR-like GO:0000001 motif')])
        self.run_mode(eva.run_interpro)
        self.assertEqual(self.ids('out_annotated_protein_ipr.tsv'), set())
        self.assertEqual(self.ids('out_annotated_protein_go.tsv'), set())

    def test_interpro_rejects_results_from_other_fasta(self):
        self.interpro([interpro_row('stale.p', 'IPR000001')])
        with self.assertRaisesRegex(ValueError, 'FASTA'):
            self.run_mode(eva.run_interpro)

    def test_nr_species_comes_from_terminal_bracket(self):
        self.diamond(['gene.with.dots.p\tXP_1 dehydrogenase [NADP] [Anguilla japonica]'])
        self.run_mode(eva.run_nr)
        report = (self.root / 'out_diamond_nr_summary.txt').read_text()
        self.assertIn('1. Anguilla japonica (1 hits)', report)
        self.assertNotIn('1. NADP', report)

    def test_nr_repeated_rows_count_a_protein_once_per_species(self):
        row = 'gene.with.dots.p\tXP_1 enzyme [Anguilla japonica]'
        self.diamond([row, row])
        self.run_mode(eva.run_nr)
        self.assertIn('Anguilla japonica (1 hits)', (self.root / 'out_diamond_nr_summary.txt').read_text())

    def test_nr_top_three_combined_counts_unique_proteins(self):
        self.diamond(['gene.with.dots.p\tXP_1 enzyme [Species A]',
                      'gene.with.dots.p\tXP_2 enzyme [Species B]',
                      'other.p2\tXP_3 enzyme [Species C]'])
        self.run_mode(eva.run_nr)
        self.assertIn('Top three species total hits: 2', (self.root / 'out_diamond_nr_summary.txt').read_text())

    def test_nr_rejects_results_from_other_fasta(self):
        self.diamond(['stale.p\tXP_1 enzyme [Species]'])
        with self.assertRaisesRegex(ValueError, 'FASTA'):
            self.run_mode(eva.run_nr)

    def test_nr_keeps_conservative_gene_definition_for_mixed_isoforms(self):
        self.diamond(['gene.with.dots.p\tXP_1 enzyme [Species]',
                      'gene.with.dots.p1\tXP_2 hypothetical protein [Species]',
                      'other.p2\tXP_3 enzyme [Species]'])
        self.run_mode(eva.run_nr)
        self.assertEqual(self.ids('out.informative_gene_list.tsv'), {'other'})

    def test_kaas_preserves_dotted_gene_ids_and_counts_unique_queries(self):
        path = self.root / 'query.ko'
        path.write_text('gene.with.dots.p\tK00001\ngene.with.dots.p1\ngene.with.dots.p\tK00001\nother.p2\tK00002\n')
        self.args.query = str(path)
        self.run_mode(eva.run_kaas)
        self.assertEqual(self.ids('kaas_annotated_genes.tsv'), {'gene.with.dots', 'other'})
        self.assertIn('Protein sequences:               3', (self.root / 'kaas_summary.txt').read_text())

    def test_fantasia_valid_go_terms_and_unique_protein_counts(self):
        self.fantasia([['gene.with.dots.p', 'GO:0000001', 'Species A', .1, .9, .5, .6, 50],
                       ['gene.with.dots.p', 'GO:0000002', 'Species A', .1, .9, .5, .6, 50],
                       ['other.p2', '-', 'Species B', .2, .8, .4, .5, 40]])
        with patch.object(eva, 'plot_metric_distribution'):
            self.run_mode(eva.run_fantasia)
        self.assertEqual(self.ids('out_annotated_protein_go.tsv'), {'gene.with.dots.p'})
        self.assertEqual(self.ids('out_annotated_gene_go.tsv'), {'gene.with.dots'})
        report = (self.root / 'out_summary.txt').read_text()
        self.assertIn('Species A: 1 proteins', report)
        self.assertIn('gene.with.dots.p1 (1 aa)', report)

    def test_fantasia_top_three_combined_counts_unique_proteins(self):
        self.fantasia([['gene.with.dots.p', 'GO:0000001', 'Species A', .1, .9, .5, .6, 50],
                       ['gene.with.dots.p', 'GO:0000002', 'Species B', .2, .8, .4, .5, 40]])
        with patch.object(eva, 'plot_metric_distribution'):
            self.run_mode(eva.run_fantasia)
        self.assertIn('Top 3 combined: 1 proteins', (self.root / 'out_summary.txt').read_text())

    def test_fantasia_metric_uses_closest_hit_independent_of_row_order(self):
        self.fantasia([['gene.with.dots.p', 'GO:0000002', 'Species B', .2, .8, .4, .5, 40],
                       ['gene.with.dots.p', 'GO:0000001', 'Species A', .1, .9, .5, .6, 50]])
        with patch.object(eva, 'plot_metric_distribution') as plot:
            self.run_mode(eva.run_fantasia)
        self.assertEqual(plot.call_args_list[0].args[0], [.1])

    def test_fantasia_rejects_results_from_other_fasta(self):
        self.fantasia([['stale.p', 'GO:0000001', 'Species', .1, .9, .5, .6, 50]])
        with patch.object(eva, 'plot_metric_distribution'), self.assertRaisesRegex(ValueError, 'FASTA'):
            self.run_mode(eva.run_fantasia)

    def test_fantasia_no_go_does_not_advertise_nonexistent_plots(self):
        self.fantasia([['gene.with.dots.p', '-', 'Species', .1, .9, .5, .6, 50]])
        self.run_mode(eva.run_fantasia)
        report = (self.root / 'out_summary.txt').read_text()
        self.assertIn('Proteins with GO: 0 (0.0000%)', report)
        self.assertNotIn('_distribution.png', report)
        self.assertEqual(self.ids('out_annotated_protein_go.tsv'), set())

    def test_metric_histogram_rejects_nonpositive_bin_width(self):
        for width in (0, -1):
            with self.subTest(width=width), self.assertRaises(ValueError):
                eva.plot_metric_distribution([.1], str(self.root / 'plot.png'), width, 'distance')

    def test_optional_gff_mapping_respects_parentage_with_repeated_symbols(self):
        path = self.root / 'mapping.gff'
        path.write_text('chr\ttest\tCDS\t1\t3\t.\t+\t0\tID=c1;Parent=rna-1;protein_id=XP_1\n'
                        'chr\ttest\tmRNA\t1\t3\t.\t+\t.\tID=rna-1;Parent=gene-1\n'
                        'chr\ttest\tgene\t1\t3\t.\t+\t.\tID=gene-1;gene=shared\n'
                        'chr\ttest\tgene\t10\t12\t.\t+\t.\tID=gene-2;gene=shared\n'
                        'chr\ttest\tCDS\t10\t12\t.\t+\t0\tID=c2;Parent=gene-2;protein_id=XP_2\n')
        self.assertEqual(eva.build_protein_to_gene_map_from_gff(path), {'XP_1': 'gene-1', 'XP_2': 'gene-2'})


if __name__ == '__main__':
    unittest.main(verbosity=2)
