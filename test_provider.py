"""Tests of the provider-specific sample sheet and technical-library mapping."""
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
import numpy as np

from rnaseq.data import ValidationError
from rnaseq.differential import collapse_technical_replicates, normalize_counts, validate_design
from rnaseq.provider import load_provider_counts, load_provider_metadata, _RAW_RELATIVE, _local_path

PROVIDER = Path(__file__).resolve().parents[2] / 'RNASeq' / 'Microsynth Files'


class ProviderMetadataTests(unittest.TestCase):
    def setUp(self):
        self.temporary = TemporaryDirectory()
        self.base = Path(self.temporary.name)
        sheets = {
            'Treatment': [('R2-S2-1', 'A'), ('R3-S3-1', 'B_5')],
            'Time': [('R2-S2-1', 'T1'), ('R3-S3-1', 'T1_5')],
            'Treatment_Time': [('R2-S2-1', 'A_T1'), ('R3-S3-1', 'B_T1_5')],
        }
        for label, rows in sheets.items():
            (self.base / f'Bioinfo_Exp_design_{label}.tsv').write_text(
                ''.join(f'{sample}\t{group}\n' for sample, group in rows), encoding='utf-8')

    def tearDown(self):
        self.temporary.cleanup()

    def test_raw_provider_labels_and_technical_identity_are_preserved(self):
        metadata = load_provider_metadata(self.base)
        self.assertEqual(metadata.loc['R3-S3-1', 'treatment'], 'B_5')
        self.assertEqual(metadata.loc['R3-S3-1', 'time'], 'T1_5')
        self.assertEqual(metadata.loc['R3-S3-1', 'group'], 'B_T1_5')
        self.assertEqual(metadata.loc['R3-S3-1', 'cultivation_id'], 'R3')
        self.assertEqual(metadata.loc['R3-S3-1', 'biological_sample_id'], 'R3-S3')
        self.assertEqual(metadata['replicate_type'].unique().tolist(), ['technical'])

    def test_uploaded_underscore_names_are_mapped_by_identity_and_order(self):
        metadata = load_provider_metadata(self.base, ['R3_S3_1', 'R2_S2_1'])
        self.assertEqual(metadata.index.tolist(), ['R3_S3_1', 'R2_S2_1'])
        self.assertEqual(metadata['group'].tolist(), ['B_T1_5', 'A_T1'])

    def test_unknown_sample_names_are_not_guessed(self):
        with self.assertRaisesRegex(ValidationError, 'sample_unknown'):
            load_provider_metadata(self.base, ['sample_unknown'])

    def test_inconsistent_sample_sheets_are_rejected(self):
        (self.base / 'Bioinfo_Exp_design_Time.tsv').write_text('R2-S2-1\tT1\n', encoding='utf-8')
        with self.assertRaisesRegex(ValidationError, '(?i)different sample'):
            load_provider_metadata(self.base)

    def test_counts_align_metadata_and_record_all_source_hashes(self):
        raw = self.base / _RAW_RELATIVE
        raw.parent.mkdir(parents=True)
        raw.write_text('GeneID\tR3-S3-1\tR2-S2-1\ng1\t50\t20\n', encoding='utf-8')
        counts, metadata, sources = load_provider_counts(self.base)
        self.assertEqual(counts.columns.tolist(), metadata.index.tolist())
        self.assertEqual(metadata['group'].tolist(), ['B_T1_5', 'A_T1'])
        self.assertEqual(len(sources), 4)
        self.assertTrue(all(len(source['sha256']) == 64 for source in sources))


@unittest.skipUnless(_local_path(PROVIDER / _RAW_RELATIVE).is_file(), 'Local provider delivery is not bundled')
class RealProviderIntegrationTests(unittest.TestCase):
    def test_thirtytwo_technical_libraries_form_eleven_samples_in_two_cultivations(self):
        counts, metadata, sources = load_provider_counts(PROVIDER)
        self.assertEqual(counts.shape, (4429, 32))
        collapsed, meta = collapse_technical_replicates(counts, metadata)
        self.assertEqual(collapsed.shape, (4429, 11))
        self.assertEqual(int(collapsed.to_numpy().sum()), int(counts.to_numpy().sum()))
        self.assertEqual(meta['cultivation_id'].nunique(), 2)
        self.assertEqual(int(meta['technical_libraries_summed'].sum()), 32)
        normalized, size_factors = normalize_counts(collapsed)
        self.assertEqual(normalized.shape, (4424, 11))
        self.assertTrue(np.isfinite(normalized.to_numpy()).all())
        self.assertTrue((size_factors > 0).all())
        self.assertFalse(normalized.index.str.startswith('__').any())
        with self.assertRaisesRegex(ValidationError, '(?i)independent cultivation|biological replicat'):
            validate_design(collapsed, meta, 'treatment', 'A', 'B')
        self.assertEqual(len(sources), 4)


if __name__ == '__main__':
    unittest.main()
