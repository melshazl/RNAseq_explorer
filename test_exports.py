"""Reconcile exported CSV/ZIP contents with original and displayed results."""
from io import BytesIO
import hashlib
import json
from pathlib import Path
import os
import unittest
import zipfile

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

from rnaseq.data import classify_results, load_results
from rnaseq.pages import build_export_files, build_export_bundle
from rnaseq.plots import pca_coordinates, volcano

SAMPLE_DIR = Path(os.environ['RNA_SEQ_ANNOTATED_TEST_ROOT']) if os.environ.get('RNA_SEQ_ANNOTATED_TEST_ROOT') else Path(__file__).parent / 'fixtures' / 'annotated'


def csv(files, name, index_col=None):
    return pd.read_csv(BytesIO(files[name]), index_col=index_col)


@unittest.skipUnless(SAMPLE_DIR.is_dir(), 'Local annotated result directory is not bundled')
class ExportIntegrationTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        path = SAMPLE_DIR / 'DiffGene_results_A_T1_vs_A_T2_annotated.tsv'
        cls.result = load_results(path)
        cls.original = cls.result.data.copy(deep=True)
        shown = cls.result.data.copy(deep=True)
        shown['log2FoldChange'] *= -1
        cls.shown = classify_results(shown, alpha=.01, min_abs_lfc=.75, min_base_mean=10.)
        cls.display_counts = cls.result.normalized_counts.iloc[:120, ::-1].copy()
        cls.display_metadata = cls.result.sample_metadata.loc[cls.display_counts.columns].copy()
        cls.display_metadata['group'] = ['Edited group ' + str(i % 2) for i in range(len(cls.display_metadata))]
        cls.raw = pd.DataFrame([[100, 110], [250, 260]], index=['example_gene_1', 'example_gene_2'], columns=['example_library_1', 'example_library_2'])
        cls.raw.index.name = 'gene_id'
        cls.factors = pd.Series([.9, 1.1], index=cls.raw.columns, name='size_factor')
        cls.state = {
            'display_data': cls.shown,
            'display_counts': cls.display_counts,
            'display_metadata': cls.display_metadata,
            'thresholds': {'padj_strictly_below': .01, 'absolute_log2FC_at_least': .75, 'baseMean_at_least': 10.},
            'display_contrast': {'numerator': 'A_T2', 'denominator': 'A_T1', 'reversed': True, 'direction_confirmed': True},
            'sources': [{'name': path.name, 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()}],
            'technical': True,
            'reference': 'AM946981.2',
            'extra_settings': {'mode': 'imported_results', 'raw_counts': cls.raw,
                               'metadata': cls.display_metadata, 'size_factors': cls.factors,
                               'settings': {'normalization': 'provided', 'fixture_table': cls.raw}},
            'current_figure': volcano(cls.shown).to_json(),
        }
        cls.files = build_export_files(cls.result, cls.state)
        cls.bundle = build_export_bundle(cls.result, cls.state)

    def test_original_and_reversed_display_are_separate_numeric_tables(self):
        original = csv(self.files, 'original_results.csv')
        processed = csv(self.files, 'processed_results.csv')
        self.assertEqual(len(original), 4424)
        self.assertEqual(len(processed), 4424)
        self.assertEqual(processed['gene_id'].tolist(), self.original['gene_id'].tolist())
        for column in ['log2FoldChange', 'padj', 'baseMean']:
            self.assertTrue(pd.api.types.is_numeric_dtype(processed[column]))
        np.testing.assert_allclose(original['log2FoldChange'], self.original['log2FoldChange'], equal_nan=True)
        np.testing.assert_allclose(processed['log2FoldChange'], -original['log2FoldChange'], equal_nan=True)
        np.testing.assert_allclose(processed['padj'], original['padj'], equal_nan=True)
        self.assertEqual(int(processed['padj'].isna().sum()), 107)
        assert_frame_equal(self.result.data, self.original)

    def test_threshold_selected_rows_reconcile_with_processed_status(self):
        selected = csv(self.files, 'threshold_selected_genes.csv')
        expected = self.shown[self.shown['status'].isin(['Higher', 'Lower'])]
        self.assertEqual(selected['gene_id'].tolist(), expected['gene_id'].tolist())
        self.assertTrue(selected['padj'].lt(.01).all())
        self.assertTrue(selected['log2FoldChange'].abs().ge(.75).all())
        self.assertTrue(selected['baseMean'].ge(10).all())
        manifest = json.loads(self.files['manifest.json'])
        self.assertEqual(manifest['threshold_selected_genes'], len(selected))

    def test_normalized_and_edited_sample_tables_remain_distinct(self):
        original = csv(self.files, 'normalized_counts.csv', index_col='gene_id')
        displayed = csv(self.files, 'displayed_normalized_counts.csv', index_col='gene_id')
        self.assertEqual(original.shape, self.result.normalized_counts.shape)
        self.assertEqual(displayed.shape, self.display_counts.shape)
        np.testing.assert_allclose(original.to_numpy(), self.result.normalized_counts.to_numpy())
        np.testing.assert_allclose(displayed.to_numpy(), self.display_counts.to_numpy())
        self.assertEqual(displayed.columns.tolist(), self.display_counts.columns.tolist())
        meta = csv(self.files, 'displayed_sample_metadata.csv', index_col='sample_id')
        self.assertEqual(meta.index.tolist(), displayed.columns.tolist())
        self.assertEqual(meta['group'].tolist(), self.display_metadata['group'].tolist())
        original_meta = csv(self.files, 'sample_metadata.csv', index_col='sample_id')
        self.assertEqual(original_meta['group'].tolist(), self.result.sample_metadata['group'].tolist())

    def test_pca_and_correlations_use_the_displayed_sample_values(self):
        exported = csv(self.files, 'pca_coordinates.csv', index_col='sample_id')
        expected, fraction = pca_coordinates(self.display_counts)
        self.assertEqual(exported.index.tolist(), self.display_counts.columns.tolist())
        np.testing.assert_allclose(exported.to_numpy(), expected.to_numpy(), atol=1e-10)
        variance = csv(self.files, 'pca_explained_variance.csv')
        np.testing.assert_allclose(variance['fraction_explained'], fraction)
        corr = csv(self.files, 'sample_correlations.csv', index_col='sample_id')
        np.testing.assert_allclose(corr.to_numpy(), np.log2(self.display_counts + 1).corr().to_numpy(), atol=1e-12)

    def test_manifest_is_small_structured_provenance_and_hashes_every_output(self):
        manifest = json.loads(self.files['manifest.json'])
        self.assertLess(len(self.files['manifest.json']), 20000)
        self.assertEqual(manifest['reference'], 'AM946981.2')
        self.assertTrue(manifest['technical_replicates'])
        self.assertTrue(manifest['display_contrast']['reversed'])
        self.assertEqual(manifest['source_files'], self.state['sources'])
        self.assertIn('not independent', manifest['technical_caveat'])
        summary = manifest['analysis_settings']['settings']['fixture_table']
        self.assertEqual(summary, {'rows': 2, 'columns': self.raw.columns.tolist()})
        self.assertNotIn('raw_counts', manifest['analysis_settings'])
        self.assertNotIn('metadata', manifest['analysis_settings'])
        for name, entry in manifest['files'].items():
            self.assertEqual(entry['sha256'], hashlib.sha256(self.files[name]).hexdigest())
            self.assertEqual(entry['bytes'], len(self.files[name]))

    def test_separate_raw_counts_metadata_and_size_factors_preserve_values(self):
        raw = csv(self.files, 'raw_counts.csv', index_col='gene_id')
        np.testing.assert_array_equal(raw.to_numpy(), self.raw.to_numpy())
        self.assertTrue(all(pd.api.types.is_integer_dtype(raw[column]) for column in raw))
        factors = csv(self.files, 'size_factors.csv', index_col='sample_id')
        np.testing.assert_allclose(factors['size_factor'], self.factors)
        self.assertEqual(factors.index.tolist(), self.raw.columns.tolist())
        metadata = csv(self.files, 'analysis_metadata.csv', index_col='sample_id')
        self.assertEqual(metadata.index.tolist(), self.display_metadata.index.tolist())

    def test_zip_contains_reconcilable_files_and_an_offline_plot(self):
        with zipfile.ZipFile(BytesIO(self.bundle)) as archive:
            self.assertEqual(set(archive.namelist()), set(self.files))
            self.assertIsNone(archive.testzip())
            self.assertIn(b'<html>', archive.read('last_plot.html').lower())
            self.assertIn(b'plotly.js', archive.read('last_plot.html').lower())
            self.assertIn('data', json.loads(archive.read('last_plot.json')))
            zipped = pd.read_csv(BytesIO(archive.read('processed_results.csv')))
            self.assertEqual(zipped['gene_id'].tolist(), self.shown['gene_id'].tolist())
            manifest = json.loads(archive.read('manifest.json'))
            for name, entry in manifest['files'].items():
                self.assertEqual(entry['sha256'], hashlib.sha256(archive.read(name)).hexdigest())

    def test_export_without_explore_uses_saved_thresholds(self):
        files = build_export_files(self.result, {'thresholds': self.state['thresholds'], 'technical': True})
        data = csv(files, 'processed_results.csv')
        expected = classify_results(self.result.data, alpha=.01, min_abs_lfc=.75, min_base_mean=10.)
        self.assertEqual(data['status'].tolist(), expected['status'].tolist())
        self.assertNotIn('displayed_normalized_counts.csv', files)


if __name__ == '__main__':
    unittest.main()
