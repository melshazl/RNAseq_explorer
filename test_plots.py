"""Numerical and rendering checks for the app's main plot families."""
from pathlib import Path
import os
import unittest
import numpy as np
import pandas as pd

from rnaseq import plots
from rnaseq.data import load_results

SAMPLE_DIR = Path(os.environ['RNA_SEQ_ANNOTATED_TEST_ROOT']) if os.environ.get('RNA_SEQ_ANNOTATED_TEST_ROOT') else Path(__file__).parent / 'fixtures' / 'annotated'


def matrix_fixture():
    return pd.DataFrame([[10., 11., 100., 110.], [50., 45., 8., 9.], [5., 7., 20., 25.],
                         [80., 100., 70., 60.]],
                        index=['g1', 'g2', 'g3', 'g4'], columns=['a1', 'a2', 'b1', 'b2'])


def results_fixture():
    return pd.DataFrame({'gene_id': ['g1', 'g2', 'g3', 'g4'], 'gene': ['one', 'two', 'three', 'four'],
                         'baseMean': [20., 40., 50., 10.], 'log2FoldChange': [2., -3., .1, np.nan],
                         'pvalue': [0., .0001, .5, np.nan], 'padj': [0., .001, .8, np.nan]})


class PlotTests(unittest.TestCase):
    def assert_figure(self, figure):
        self.assertTrue(len(figure.data))
        self.assertGreater(len(figure.to_json()), 100)
        self.assertIn('<html>', figure.to_html(include_plotlyjs=True, full_html=True).lower())

    def test_volcano_zero_pvalue_never_creates_infinite_coordinates(self):
        figure = plots.volcano(results_fixture())
        self.assert_figure(figure)
        for trace in figure.data:
            if trace.y is not None:
                self.assertTrue(np.isfinite(np.asarray(trace.y, dtype=float)).all())

    def test_minimal_results_keep_significance_without_mean_counts(self):
        data = results_fixture().drop(columns=['baseMean', 'gene', 'pvalue'])
        for figure in [plots.volcano(data), plots.top_genes(data)]:
            self.assert_figure(figure)
        with self.assertRaisesRegex(ValueError, '(?i)mean|count'):
            plots.ma_plot(data)

    def test_main_expression_figures_are_exportable(self):
        matrix = matrix_fixture()
        metadata = pd.DataFrame({'group': ['A', 'A', 'B', 'B'], 'time': ['T1', 'T2', 'T1', 'T2']},
                                index=matrix.columns)
        figures = [plots.ma_plot(results_fixture()), plots.top_genes(results_fixture()),
                   plots.expression_heatmap(matrix), plots.pca_plot(matrix, metadata=metadata, color_by='group'),
                   plots.correlation_heatmap(matrix), plots.gene_expression(matrix, ['g1', 'g2']),
                   plots.normalized_scatter(matrix, ['a1', 'a2'], ['b1', 'b2']),
                   plots.trajectories(matrix, ['g1'], metadata, time_column='time', group_column='group')]
        for figure in figures:
            with self.subTest(title=figure.layout.title.text):
                self.assert_figure(figure)

    def test_pca_refuses_uninformative_expression_matrix(self):
        matrix = pd.DataFrame(np.ones((5, 4)), columns=['a', 'b', 'c', 'd'])
        with self.assertRaises(ValueError):
            plots.pca_plot(matrix)

    def test_pca_is_invariant_to_gene_row_order(self):
        matrix = matrix_fixture()
        first = plots.pca_plot(matrix)
        second = plots.pca_plot(matrix.iloc[::-1])
        def pair_distances(figure):
            points = np.concatenate([np.column_stack((np.asarray(t.x, float), np.asarray(t.y, float)))
                                     for t in figure.data])
            return np.linalg.norm(points[:, None, :] - points[None, :, :], axis=2)
        np.testing.assert_allclose(pair_distances(first), pair_distances(second), atol=1e-8)

    def test_custom_title_and_axis_labels_are_applied(self):
        figure = plots.style_figure(plots.volcano(results_fixture()), title='My comparison',
                                    x_label='Effect size', y_label='Evidence', font_size=18)
        self.assertEqual(figure.layout.title.text, 'My comparison')
        self.assertEqual(figure.layout.xaxis.title.text, 'Effect size')
        self.assertEqual(figure.layout.yaxis.title.text, 'Evidence')
        self.assertEqual(figure.layout.font.size, 18)

    def test_negative_expression_matrix_is_rejected(self):
        matrix = matrix_fixture()
        matrix.iloc[0, 0] = -1
        with self.assertRaises(ValueError):
            plots.pca_plot(matrix)


@unittest.skipUnless(SAMPLE_DIR.is_dir(), 'Local annotated result directory is not bundled')
class ProvidedPlotIntegrationTests(unittest.TestCase):
    def test_every_supplied_comparison_generates_volcano_and_ma(self):
        for path in sorted(SAMPLE_DIR.glob('*.tsv')):
            with self.subTest(file=path.name):
                table = load_results(path)
                for figure in [plots.volcano(table.data), plots.ma_plot(table.data)]:
                    self.assertTrue(len(figure.data))
                    figure.to_json()

    def test_real_samples_produce_pca_correlation_and_heatmap(self):
        table = load_results(SAMPLE_DIR / 'DiffGene_results_A_vs_B_annotated.tsv')
        matrix = table.normalized_counts
        for figure in [plots.pca_plot(matrix), plots.correlation_heatmap(matrix),
                       plots.expression_heatmap(matrix, top_n=30)]:
            self.assertTrue(len(figure.data))
            figure.to_json()


if __name__ == '__main__':
    unittest.main()
