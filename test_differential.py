"""Scientific smoke test using independently simulated biological replicates."""
import importlib.util
import unittest

import numpy as np
import pandas as pd

from rnaseq.differential import run_differential, normalize_counts


@unittest.skipUnless(importlib.util.find_spec("pydeseq2"), "Install requirements.txt for the count-model smoke test")
class DifferentialSmokeTests(unittest.TestCase):
    def test_descriptive_normalization_matches_pydeseq2(self):
        from pydeseq2.dds import DeseqDataSet
        counts = pd.DataFrame([
            [10, 20, 30, 40], [40, 80, 120, 160],
            [0, 30, 50, 70], [10, 0, 30, 20],
            [0, 1, 0, 1], [1, 1, 1, 1], [0, 0, 0, 0],
        ], index=[f"gene_{i}" for i in range(7)],
           columns=[f"sample_{i}" for i in range(4)])
        metadata = pd.DataFrame({"condition": ["A", "A", "B", "B"]}, index=counts.columns)
        for method in ("ratio", "poscounts"):
            with self.subTest(method=method):
                expected = DeseqDataSet(counts=counts.T, metadata=metadata, design="~ condition", quiet=True, n_cpus=1)
                expected.fit_size_factors(fit_type=method)
                norm, factors = normalize_counts(counts, method=method)
                np.testing.assert_allclose(norm.to_numpy(), expected.layers["normed_counts"].T)
                np.testing.assert_allclose(factors.to_numpy(), expected.obs["size_factors"].to_numpy())

    def test_recovers_known_effect_and_keeps_sample_alignment(self):
        rng = np.random.default_rng(2395)
        genes = pd.Index([f"synthetic_{i}" for i in range(300)], name="gene_id")
        samples = [f"culture_{i}" for i in range(8)]
        means = rng.uniform(100, 1000, size=(300, 1)) * np.ones((1, 8))
        means[:40, 4:] *= 4
        depth = np.array([.8, 1.2, .9, 1.1, .8, 1.2, .9, 1.1])
        means *= depth[None, :]
        counts = pd.DataFrame(rng.negative_binomial(30, 30 / (30 + means)), index=genes, columns=samples)
        metadata = pd.DataFrame({
            "condition": ["control"]*4 + ["treated"]*4,
            "batch": ["one", "two"]*4,
            "cultivation_id": samples,
            "biological_sample_id": [s+"_T1" for s in samples],
            "group": ["keep original group"]*8,
        }, index=samples).iloc[::-1]
        analysis = run_differential(
            counts, metadata, "condition", "treated", "control",
            covariates=("batch",), min_count=10, min_samples=2,
        )
        result = analysis.result.data.set_index("gene_id")
        self.assertEqual(analysis.normalized_counts.shape, counts.shape)
        self.assertEqual(analysis.metadata.index.tolist(), counts.columns.tolist())
        self.assertTrue((analysis.metadata["group"] == "keep original group").all())
        self.assertTrue(np.isfinite(analysis.normalized_counts.to_numpy()).all())
        self.assertTrue((analysis.size_factors > 0).all())
        self.assertGreater(result.loc[genes[:40], "log2FoldChange"].median(), 1.5)
        self.assertLess(abs(result.loc[genes[40:], "log2FoldChange"].median()), .35)
        self.assertGreater(int(result.loc[genes[:40], "padj"].lt(.05).sum()), 20)
        self.assertEqual(analysis.result.direction["numerator"], "treated")
        self.assertEqual(analysis.result.direction["denominator"], "control")
        self.assertTrue(analysis.result.direction["verified"])
        self.assertEqual(analysis.settings["contrast"], ["condition", "treated", "control"])
        self.assertFalse(analysis.settings["lfc_shrinkage"])


if __name__ == "__main__":
    unittest.main()

