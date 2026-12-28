import contextlib
import io
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / '03_rna_evidence'))
import lncRNA_braker_multimap_overlap as multimap


class MultimapStreamingTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def intersection(self, name, gene):
        return f'chr1\t1\t10\t{name}\t1\t+\tchr1\t0\t20\t{gene}\t0\t+\t9\n'

    def test_tool_output_is_streamed_without_conda_capture(self):
        with patch.object(multimap.subprocess, 'run') as run, contextlib.redirect_stdout(io.StringIO()):
            multimap.bam_to_bed('sample.bam', self.root / 'reads.bed', 'conda', 'tools')
            multimap.bedtools_intersect_wo('reads.bed', 'genes.bed', self.root / 'hits.tsv', 'conda', 'tools')
            multimap.run_star_multimap_filtered('S', 'r1.fq', 'r2.fq', 'index', self.root, 2, 'conda', 'rna')
        self.assertEqual(run.call_count, 3)
        for call in run.call_args_list:
            self.assertIn('--no-capture-output', call.args[0])
            self.assertTrue(call.kwargs['check'])
        self.assertIn('set -o pipefail;', run.call_args.args[0][-1])

    def test_bedtools_failure_is_propagated(self):
        error = subprocess.CalledProcessError(1, ['bedtools'])
        with patch.object(multimap.subprocess, 'run', side_effect=error), contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(subprocess.CalledProcessError):
                multimap.bam_to_bed('sample.bam', self.root / 'reads.bed', 'conda', 'tools')

    def test_both_mates_use_the_same_bam_qname(self):
        path = self.root / 'hits.tsv'
        path.write_text(self.intersection('read/1', 'g1') + self.intersection('read/2', 'g2'))
        self.assertEqual(dict(multimap.load_read_gene_hits(path)), {'read': {'g1', 'g2'}})
        path.write_text(self.intersection('original/1/2', 'g'))
        self.assertEqual(dict(multimap.load_read_gene_hits(path)), {'original/1': {'g'}})

    def test_truncated_intersection_is_rejected(self):
        path = self.root / 'hits.tsv'
        path.write_text('chr1\t1\t10\tpartial\n')
        with self.assertRaisesRegex(ValueError, 'Malformed bedtools intersection'):
            multimap.load_read_gene_hits(path)

    def test_qname_denominator_streams_and_deduplicates_mates(self):
        process = MagicMock()
        process.stdout = io.StringIO('read\t99\tchr1\nread\t147\tchr1\nother\t99\tchr1\n')
        process.wait.return_value = 0
        with patch.object(multimap.subprocess, 'Popen', return_value=process) as popen, contextlib.redirect_stdout(io.StringIO()):
            self.assertEqual(multimap.count_distinct_qnames('sample.bam', 'conda', 'tools'), {'read', 'other'})
        self.assertIn('--no-capture-output', popen.call_args.args[0])

    def test_reuse_bam_does_not_run_star_and_checks_integrity(self):
        sample_dir = self.root / 'S'
        sample_dir.mkdir()
        (sample_dir / 'S.multimapped.bam').write_bytes(b'fixture')
        with patch.object(multimap, 'run_star_multimap_filtered', side_effect=AssertionError('STAR launched')), \
             patch.object(multimap.subprocess, 'run') as run, \
             patch.object(multimap, 'bam_to_bed'), patch.object(multimap, 'bedtools_intersect_wo'), \
             patch.object(multimap, 'load_read_gene_hits', side_effect=[{'read': {'L'}}, {'read': {'B'}}]), \
             patch.object(multimap, 'count_distinct_qnames', return_value={'read'}), contextlib.redirect_stdout(io.StringIO()):
            result = multimap.process_sample('S', 'r1', 'r2', 'index', 'lnc.bed', 'pc.bed',
                                             {('L', 'B'): 10}, self.root, 2, 'conda', 'rna', 'tools', reuse_bam=True)
        self.assertIn('quickcheck', run.call_args.args[0])
        self.assertIn('--no-capture-output', run.call_args.args[0])
        self.assertEqual(result['total_multimapped_reads'], 1)
        self.assertEqual(result['explained_multimapped_reads'], 1)

    def test_corrupt_reused_bam_stops_before_postprocessing(self):
        sample_dir = self.root / 'S'
        sample_dir.mkdir()
        (sample_dir / 'S.multimapped.bam').write_bytes(b'bad fixture')
        with patch.object(multimap.subprocess, 'run', side_effect=subprocess.CalledProcessError(1, ['samtools'])), \
             patch.object(multimap, 'run_star_multimap_filtered') as star, \
             patch.object(multimap, 'bam_to_bed') as convert, contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(subprocess.CalledProcessError):
                multimap.process_sample('S', 'r1', 'r2', 'index', 'lnc', 'pc', {},
                                        self.root, 2, 'conda', 'rna', 'tools', reuse_bam=True)
        star.assert_not_called()
        convert.assert_not_called()


if __name__ == '__main__':
    unittest.main()
