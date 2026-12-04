"""Data integrity checks, including every supplied annotated comparison."""
from io import StringIO
from pathlib import Path
import os
import unittest

import numpy as np
import pandas as pd

from rnaseq.data import ValidationError, classify_results, load_counts, load_metadata, load_results
from rnaseq.differential import validate_design, collapse_technical_replicates, normalize_counts

SAMPLE_DIR = Path(os.environ['RNA_SEQ_ANNOTATED_TEST_ROOT']) if os.environ.get('RNA_SEQ_ANNOTATED_TEST_ROOT') else Path(__file__).parent / 'fixtures' / 'annotated'


def result_input(**overrides):
    data = {'ID': ['g1', 'g2', 'g3'], 'gene': ['one', 'two', 'three'],
            'baseMean': [10., 20., 0.], 'log2FoldChange': [2., -2., np.nan],
            'pvalue': [.001, .002, np.nan], 'padj': [.01, .02, np.nan]}
    data.update(overrides)
    return StringIO(pd.DataFrame(data).to_csv(sep='\t', index=False))


class ResultValidationTests(unittest.TestCase):
    def test_csv_and_tsv_preserve_gene_identifiers(self):
        table = load_results(result_input(), filename='test.tsv')
        self.assertEqual(table.data['gene_id'].tolist(), ['g1', 'g2', 'g3'])
        second = load_results(StringIO(table.data.to_csv(index=False)), filename='test.csv')
        self.assertEqual(second.data['gene_id'].tolist(), ['g1', 'g2', 'g3'])

    def test_duplicate_gene_ids_are_actionable_error(self):
        with self.assertRaisesRegex(ValidationError, '(?i)duplicat'):
            load_results(result_input(ID=['g1', 'g1', 'g3']), filename='test.tsv')

    def test_adjusted_pvalue_out_of_range_is_rejected(self):
        with self.assertRaises(ValidationError):
            load_results(result_input(padj=[.01, 1.1, np.nan]), filename='test.tsv')

    def test_missing_adjusted_pvalues_remain_not_tested(self):
        table = load_results(result_input(), filename='test.tsv')
        called = classify_results(table.data, alpha=.05, min_abs_lfc=1.)
        self.assertEqual(called['status'].tolist(), ['Higher', 'Lower', 'Not tested'])
        self.assertTrue(pd.isna(called.iloc[2]['padj']))

    def test_effect_size_and_abundance_filters_are_applied(self):
        table = load_results(result_input(), filename='test.tsv')
        called = classify_results(table.data, min_abs_lfc=3.)
        self.assertEqual(int(called['status'].isin(['Higher', 'Lower']).sum()), 0)
        called = classify_results(table.data, min_base_mean=15.)
        self.assertNotEqual(called.iloc[0]['status'], 'Higher')
        self.assertEqual(called.iloc[1]['status'], 'Lower')

    def test_missing_required_columns_are_explained(self):
        with self.assertRaises(ValidationError):
            load_results(StringIO('ID\tbaseMean\ng1\t10\n'), filename='wrong.tsv')


class RawInputValidationTests(unittest.TestCase):
    def test_raw_counts_are_aligned_by_gene_and_sample(self):
        table = load_counts(StringIO('gene_id,s2,s1\ng1,5,3\ng2,2,4\n'), filename='counts.csv')
        self.assertEqual(table.index.tolist(), ['g1', 'g2'])
        self.assertEqual(table.columns.tolist(), ['s2', 's1'])
        self.assertEqual(int(table.loc['g2', 's1']), 4)

    def test_fractional_normalized_counts_are_rejected_as_raw(self):
        with self.assertRaisesRegex(ValidationError, '(?i)integer|whole|normaliz'):
            load_counts(StringIO('gene_id,s1,s2\ng1,1.5,4\n'), filename='counts.csv')

    def test_negative_counts_are_rejected(self):
        with self.assertRaises(ValidationError):
            load_counts(StringIO('gene_id,s1,s2\ng1,-1,4\n'), filename='counts.csv')

    def test_duplicate_sample_metadata_is_rejected(self):
        with self.assertRaisesRegex(ValidationError, '(?i)duplicat'):
            load_metadata(StringIO('sample_id,condition\ns1,A\ns1,B\n'), filename='metadata.csv')

    def test_confounded_batch_design_is_rejected(self):
        counts = pd.DataFrame([[10, 12, 14, 16], [20, 22, 24, 26]],
                              index=['g1', 'g2'], columns=['a1', 'a2', 'b1', 'b2'])
        metadata = pd.DataFrame({'condition': ['A', 'A', 'B', 'B'],
                                 'batch': ['r2', 'r2', 'r3', 'r3']}, index=counts.columns)
        with self.assertRaisesRegex(ValidationError, '(?i)confound|rank|separat'):
            validate_design(counts, metadata, 'condition', 'B', 'A', covariates=('batch',))

    def test_unreplicated_contrast_is_rejected(self):
        counts = pd.DataFrame([[10, 12, 14]], index=['g1'], columns=['a', 'b1', 'b2'])
        metadata = pd.DataFrame({'condition': ['A', 'B', 'B']}, index=counts.columns)
        with self.assertRaisesRegex(ValidationError, '(?i)replicat|two|2'):
            validate_design(counts, metadata, 'condition', 'B', 'A')


class TechnicalReplicateTests(unittest.TestCase):
    def fixture(self):
        counts = pd.DataFrame([[10, 20, 30, 40], [2, 4, 6, 8]],
                              index=['g1', 'g2'], columns=['a1', 'a2', 'b1', 'b2'])
        metadata = pd.DataFrame({'condition': ['A', 'A', 'B', 'B'],
                                 'biological_sample_id': ['cultureA_T1', 'cultureA_T1', 'cultureB_T1', 'cultureB_T1'],
                                 'cultivation_id': ['cultureA', 'cultureA', 'cultureB', 'cultureB']},
                                index=counts.columns)
        return counts, metadata

    def test_technical_counts_are_summed_preserving_total_reads(self):
        counts, metadata = self.fixture()
        collapsed, meta = collapse_technical_replicates(counts, metadata)
        self.assertEqual(collapsed.shape, (2, 2))
        self.assertEqual(int(collapsed.loc['g1', 'cultureA_T1']), 30)
        self.assertEqual(int(collapsed.loc['g1', 'cultureB_T1']), 70)
        self.assertEqual(int(collapsed.to_numpy().sum()), int(counts.to_numpy().sum()))
        self.assertEqual(meta.index.tolist(), collapsed.columns.tolist())

    def test_uncollapsed_technical_replicates_cannot_inflate_sample_count(self):
        counts, metadata = self.fixture()
        with self.assertRaises(ValidationError):
            validate_design(counts, metadata, 'condition', 'B', 'A')

    def test_one_cultivation_per_condition_still_cannot_be_tested_after_collapse(self):
        counts, metadata = self.fixture()
        collapsed, meta = collapse_technical_replicates(counts, metadata)
        with self.assertRaises(ValidationError):
            validate_design(collapsed, meta, 'condition', 'B', 'A')

    def test_descriptive_normalization_does_not_create_statistics(self):
        counts, _ = self.fixture()
        normalized, factors = normalize_counts(counts)
        self.assertEqual(normalized.index.tolist(), counts.index.tolist())
        self.assertEqual(normalized.columns.tolist(), counts.columns.tolist())
        self.assertTrue(np.isfinite(normalized.to_numpy()).all())
        self.assertTrue((factors > 0).all())
        np.testing.assert_allclose(normalized.iloc[:, 0], normalized.iloc[:, 3])
        self.assertNotIn('padj', normalized.columns)

    def test_htseq_summary_rows_are_excluded_from_normalization(self):
        counts, _ = self.fixture()
        counts.loc['__no_feature'] = [10000, 20000, 30000, 40000]
        normalized, _ = normalize_counts(counts)
        self.assertNotIn('__no_feature', normalized.index)


@unittest.skipUnless(SAMPLE_DIR.is_dir(), 'Local annotated result directory is not bundled')
class ProvidedFileIntegrationTests(unittest.TestCase):
    def test_all_provided_comparisons_load(self):
        files = sorted(SAMPLE_DIR.glob('*.tsv'))
        self.assertEqual(len(files), 71)
        for path in files:
            with self.subTest(file=path.name):
                table = load_results(path)
                self.assertEqual(len(table.data), 4424)
                self.assertTrue(table.data['gene_id'].is_unique)
                self.assertFalse(any(str(c).startswith('PC') for c in table.normalized_counts.columns))
                self.assertTrue(all(str(c).startswith(('R2_', 'R3_')) for c in table.normalized_counts.columns))
                self.assertFalse(set(table.normalized_counts.columns) & set(table.group_means.columns))
                called = classify_results(table.data)
                missing = table.data['padj'].isna() | table.data['log2FoldChange'].isna()
                self.assertTrue((called.loc[missing, 'status'] == 'Not tested').all())
                self.assertEqual(int(missing.sum()), 107)
                self.assertTrue(np.isfinite(table.normalized_counts.to_numpy()).all())

    def test_normalized_sample_values_are_consistent_between_comparisons(self):
        first = load_results(SAMPLE_DIR / 'DiffGene_results_A_T1_vs_A_T2_annotated.tsv')
        second = load_results(SAMPLE_DIR / 'DiffGene_results_A_T1_vs_B_T1_annotated.tsv')
        common = first.normalized_counts.index.intersection(second.normalized_counts.index)
        np.testing.assert_allclose(first.normalized_counts.loc[common, 'R2_S2_1'],
                                   second.normalized_counts.loc[common, 'R2_S2_1'])


if __name__ == '__main__':
    unittest.main()
