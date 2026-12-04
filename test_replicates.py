"""Technical libraries may be absent or occur in arbitrary unequal numbers."""
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal

from io import StringIO
from rnaseq.data import ValidationError, load_counts
from rnaseq.differential import validate_design, normalize_counts
from rnaseq.replicates import prepare_replicates


def mixed_libraries():
    names = ['single_library', 'pair_one', 'pair_two', 'five_a', 'five_b', 'five_c', 'five_d', 'five_e']
    counts = pd.DataFrame([np.arange(1, 9), np.arange(11, 19), np.arange(21, 29)],
                          index=pd.Index(['gene_1', 'gene_2', 'gene_3'], name='gene_id'), columns=names)
    metadata = pd.DataFrame({
        'condition': ['A', 'B', 'B', 'C', 'C', 'C', 'C', 'C'],
        'time': ['T1'] * 8,
        'biological_sample_id': ['cultureA_T1', 'cultureB_T1', 'cultureB_T1'] + ['cultureC_T1'] * 5,
        'cultivation_id': ['cultureA', 'cultureB', 'cultureB'] + ['cultureC'] * 5,
        'technical_replicate_id': ['1', '1', '2', '1', '2', '3', '4', '5'],
    }, index=pd.Index(names, name='sample_id'))
    return counts, metadata


class NoTechnicalReplicatesTests(unittest.TestCase):
    def test_one_total_library_is_valid_for_descriptive_expression(self):
        counts=load_counts(StringIO("gene_id,only_library\ng1,10\ng2,20\n"),filename="single.csv")
        metadata=pd.DataFrame({"condition":["A"]},index=["only_library"])
        prepared=prepare_replicates(counts,metadata,"none")
        norm,factors=normalize_counts(prepared.counts)
        np.testing.assert_allclose(norm,counts)
        self.assertEqual(factors.tolist(),[1.])
        with self.assertRaises(ValidationError):
            validate_design(prepared.counts,prepared.metadata,"condition","A","B")

    def test_zero_extra_technical_libraries_retains_each_sample(self):
        counts, metadata = mixed_libraries()
        metadata = metadata.drop(columns=['biological_sample_id', 'cultivation_id', 'technical_replicate_id'])
        prepared = prepare_replicates(counts, metadata, 'none')
        assert_frame_equal(prepared.counts, counts)
        self.assertEqual(prepared.metadata.index.tolist(), counts.columns.tolist())
        self.assertEqual(prepared.metadata['biological_sample_id'].tolist(), counts.columns.tolist())
        self.assertTrue((prepared.summary['libraries_per_sample'] == 1).all())
        self.assertTrue((prepared.summary['technical_repeats'] == 0).all())
        self.assertEqual(prepared.settings['mode'], 'none')
        self.assertEqual(prepared.settings['input_libraries'], 8)
        self.assertEqual(prepared.settings['output_samples'], 8)
        self.assertFalse(prepared.settings['technical_libraries_collapsed'])

    def test_unique_user_supplied_biological_ids_are_preserved(self):
        counts, metadata = mixed_libraries()
        metadata = metadata.drop(columns=['technical_replicate_id'])
        metadata['biological_sample_id'] = ['custom_' + str(i) for i in range(len(metadata))]
        prepared = prepare_replicates(counts, metadata, 'none')
        self.assertEqual(prepared.metadata['biological_sample_id'].tolist(), metadata['biological_sample_id'].tolist())
        np.testing.assert_array_equal(prepared.counts.to_numpy(), counts.to_numpy())

    def test_conflicting_no_technical_declaration_is_rejected(self):
        counts, metadata = mixed_libraries()
        with self.assertRaisesRegex(ValidationError, '(?i)technical|duplicat|biological'):
            prepare_replicates(counts, metadata, 'none')


class UnequalTechnicalReplicateTests(unittest.TestCase):
    def test_one_two_and_five_libraries_collapse_without_equal_group_assumption(self):
        counts, metadata = mixed_libraries()
        original_counts, original_metadata = counts.copy(deep=True), metadata.copy(deep=True)
        prepared = prepare_replicates(counts, metadata, 'technical')
        self.assertEqual(prepared.counts.columns.tolist(), ['cultureA_T1', 'cultureB_T1', 'cultureC_T1'])
        self.assertEqual(prepared.counts.shape, (3, 3))
        np.testing.assert_array_equal(prepared.counts['cultureA_T1'], counts['single_library'])
        np.testing.assert_array_equal(prepared.counts['cultureB_T1'], counts[['pair_one', 'pair_two']].sum(axis=1))
        np.testing.assert_array_equal(prepared.counts['cultureC_T1'], counts.iloc[:, 3:].sum(axis=1))
        np.testing.assert_array_equal(prepared.counts.sum(axis=1), counts.sum(axis=1))
        self.assertEqual(prepared.summary.loc['cultureA_T1', 'libraries_per_sample'], 1)
        self.assertEqual(prepared.summary.loc['cultureB_T1', 'libraries_per_sample'], 2)
        self.assertEqual(prepared.summary.loc['cultureC_T1', 'libraries_per_sample'], 5)
        self.assertEqual(prepared.summary.loc['cultureA_T1', 'technical_repeats'], 0)
        self.assertEqual(prepared.summary.loc['cultureB_T1', 'technical_repeats'], 1)
        self.assertEqual(prepared.summary.loc['cultureC_T1', 'technical_repeats'], 4)
        self.assertEqual(prepared.metadata.index.tolist(), prepared.counts.columns.tolist())
        self.assertEqual(prepared.settings['libraries_per_biological_sample'], {'cultureA_T1': 1, 'cultureB_T1': 2, 'cultureC_T1': 5})
        self.assertEqual(prepared.settings['input_libraries'], 8)
        self.assertEqual(prepared.settings['output_samples'], 3)
        self.assertTrue(prepared.settings['technical_libraries_collapsed'])
        assert_frame_equal(counts, original_counts)
        assert_frame_equal(metadata, original_metadata)

    def test_all_singletons_are_valid_in_technical_mode(self):
        counts, metadata = mixed_libraries()
        columns = ['single_library', 'pair_one', 'five_a']
        prepared = prepare_replicates(counts[columns], metadata.loc[columns], 'technical')
        self.assertEqual(prepared.counts.shape[1], 3)
        np.testing.assert_array_equal(prepared.counts.to_numpy(), counts[columns].to_numpy())
        self.assertTrue((prepared.summary['libraries_per_sample'] == 1).all())
        self.assertTrue((prepared.summary['technical_repeats'] == 0).all())

    def test_arbitrary_library_names_need_no_numeric_suffix(self):
        counts, metadata = mixed_libraries()
        renamed = {'pair_one': 'my first sample', 'pair_two': 'other-library@q', 'five_e': 'z'}
        counts = counts.rename(columns=renamed)
        metadata = metadata.rename(index=renamed)
        prepared = prepare_replicates(counts, metadata, 'technical')
        self.assertEqual(prepared.summary['libraries_per_sample'].tolist(), [1, 2, 5])

    def test_library_order_does_not_change_summed_sample_values(self):
        counts, metadata = mixed_libraries()
        first = prepare_replicates(counts, metadata, 'technical')
        order = list(reversed(counts.columns))
        second = prepare_replicates(counts[order], metadata.loc[order], 'technical')
        assert_frame_equal(first.counts.sort_index(axis=1), second.counts.sort_index(axis=1))

    def test_technical_mode_requires_explicit_biological_sample_ids(self):
        counts, metadata = mixed_libraries()
        with self.assertRaisesRegex(ValidationError, '(?i)biological_sample_id'):
            prepare_replicates(counts, metadata.drop(columns='biological_sample_id'), 'technical')

    def test_blank_biological_id_is_rejected(self):
        counts, metadata = mixed_libraries()
        metadata.loc['pair_one', 'biological_sample_id'] = ' '
        with self.assertRaises(ValidationError):
            prepare_replicates(counts, metadata, 'technical')

    def test_inconsistent_time_within_one_biological_sample_is_rejected(self):
        counts, metadata = mixed_libraries()
        metadata.loc['pair_two', 'time'] = 'T2'
        with self.assertRaisesRegex(ValidationError, '(?i)inconsistent|same|time'):
            prepare_replicates(counts, metadata, 'technical')

    def test_inconsistent_condition_within_one_biological_sample_is_rejected(self):
        counts, metadata = mixed_libraries()
        metadata.loc['pair_two', 'condition'] = 'another condition'
        with self.assertRaises(ValidationError):
            prepare_replicates(counts, metadata, 'technical')

    def test_missing_library_metadata_is_rejected(self):
        counts, metadata = mixed_libraries()
        with self.assertRaisesRegex(ValidationError, '(?i)match|missing|sample'):
            prepare_replicates(counts, metadata.iloc[:-1], 'technical')

    def test_extra_library_metadata_is_rejected(self):
        counts, metadata = mixed_libraries()
        metadata.loc['not in counts'] = metadata.iloc[0]
        with self.assertRaises(ValidationError):
            prepare_replicates(counts, metadata, 'technical')

    def test_collapsing_technical_libraries_does_not_create_independent_cultivations(self):
        samples = ['A_T1_a', 'A_T1_b', 'A_T2_a', 'A_T2_b', 'B_T1_a', 'B_T1_b', 'B_T2_a', 'B_T2_b']
        counts = pd.DataFrame([np.arange(1, 9), np.arange(11, 19)], index=['g1', 'g2'], columns=samples)
        metadata = pd.DataFrame({'condition': ['A'] * 4 + ['B'] * 4,
                                 'time': ['T1', 'T1', 'T2', 'T2'] * 2,
                                 'biological_sample_id': ['A_T1'] * 2 + ['A_T2'] * 2 + ['B_T1'] * 2 + ['B_T2'] * 2,
                                 'cultivation_id': ['culture_A'] * 4 + ['culture_B'] * 4}, index=samples)
        prepared = prepare_replicates(counts, metadata, 'technical')
        self.assertEqual(prepared.counts.shape[1], 4)
        with self.assertRaisesRegex(ValidationError, '(?i)independent cultivation|biological replicat'):
            validate_design(prepared.counts, prepared.metadata, 'condition', 'B', 'A')


class UnknownReplicateTests(unittest.TestCase):
    def test_unknown_mode_preserves_libraries_and_blocks_inference(self):
        counts, metadata = mixed_libraries()
        prepared = prepare_replicates(counts, metadata, 'unknown')
        assert_frame_equal(prepared.counts, counts)
        self.assertEqual(prepared.metadata.index.tolist(), counts.columns.tolist())
        self.assertEqual(prepared.metadata['condition'].tolist(), metadata['condition'].tolist())
        self.assertEqual(len(prepared.summary), len(counts.columns))
        self.assertEqual(prepared.settings['mode'], 'unknown')
        self.assertFalse(prepared.settings['inference_allowed'])
        self.assertFalse(prepared.settings['technical_libraries_collapsed'])
        self.assertTrue(prepared.warnings)

    def test_unknown_mode_does_not_invent_cultivation_ids(self):
        counts, metadata = mixed_libraries()
        metadata = metadata.drop(columns=['cultivation_id', 'biological_sample_id', 'technical_replicate_id'])
        prepared = prepare_replicates(counts, metadata, 'unknown')
        self.assertNotIn('cultivation_id', prepared.metadata.columns)
        self.assertFalse(prepared.settings['inference_allowed'])

    def test_unknown_mode_still_requires_matching_sample_ids(self):
        counts, metadata = mixed_libraries()
        with self.assertRaises(ValidationError):
            prepare_replicates(counts, metadata.iloc[:-1], 'unknown')

    def test_unsupported_replicate_mode_is_rejected(self):
        counts, metadata = mixed_libraries()
        with self.assertRaises(ValidationError):
            prepare_replicates(counts, metadata, 'guess from suffix')


class MixedExampleTests(unittest.TestCase):
    def test_synthetic_mixed_example_preserves_original_counts_and_biological_replication(self):
        from rnaseq.data import load_metadata
        root=Path(__file__).resolve().parents[1]/"examples"
        counts=load_counts(root/"mixed_libraries_counts.csv")
        metadata=load_metadata(root/"mixed_libraries_metadata.csv")
        original=load_counts(root/"counts.csv")
        original_meta=load_metadata(root/"metadata.csv")
        prepared=prepare_replicates(counts,metadata,"technical")
        self.assertEqual(prepared.settings["input_libraries"],16)
        self.assertEqual(prepared.summary.libraries_per_sample.tolist(),[1,2,5,1,2,5])
        self.assertEqual(prepared.settings["output_samples"],6)
        np.testing.assert_array_equal(prepared.counts.to_numpy(),original.to_numpy())
        actual,_=normalize_counts(prepared.counts)
        expected,_=normalize_counts(original)
        np.testing.assert_allclose(actual.to_numpy(),expected.to_numpy())
        validate_design(prepared.counts,prepared.metadata,"condition","treated","control")


if __name__ == '__main__':
    unittest.main()
