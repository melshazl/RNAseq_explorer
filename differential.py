"""Fit categorical bulk RNA-seq comparisons with PyDESeq2."""
from __future__ import annotations

from dataclasses import dataclass
import importlib.metadata
import re
import warnings as python_warnings
from typing import Sequence

import numpy as np
import pandas as pd

from .data import ResultTable, ValidationError


@dataclass
class AnalysisResult:
    result: ResultTable
    normalized_counts: pd.DataFrame
    metadata: pd.DataFrame
    settings: dict
    size_factors: pd.Series


def validate_design(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    factor: str,
    numerator: str,
    denominator: str,
    covariates: Sequence[str] = (),
) -> tuple[pd.DataFrame, str]:
    """Align samples and reject confounded/saturated categorical additive models.

    Every selected factor is categorical, including time. This function does not
    infer biological independence; the user must establish that separately.
    """
    if counts.empty:
        raise ValidationError("No count data remain. Upload a gene-by-sample count matrix.")
    if counts.index.has_duplicates or counts.columns.has_duplicates:
        raise ValidationError("Duplicate gene or sample IDs in the count matrix. Give each a unique ID.")
    if metadata.index.has_duplicates:
        raise ValidationError("Duplicate sample IDs in metadata. Use exactly one row per sample.")
    absent = counts.columns.difference(metadata.index).tolist()
    extra = metadata.index.difference(counts.columns).tolist()
    if absent or extra:
        pieces = []
        if absent:
            pieces.append("Missing metadata for: " + ", ".join(map(str, absent[:8])))
        if extra:
            pieces.append("Metadata sample IDs absent from counts: " + ", ".join(map(str, extra[:8])))
        raise ValidationError(". ".join(pieces) + ". IDs must match exactly, including hyphens and underscores.")
    if numerator == denominator:
        raise ValidationError("Choose two different groups to compare.")
    if factor in covariates or len(set(covariates)) != len(covariates):
        raise ValidationError("Do not select the comparison factor twice. Each adjustment factor may appear once.")
    if "biological_sample_id" in metadata:
        bio = metadata["biological_sample_id"]
        if bio.isna().any() or bio.astype(str).str.strip().eq("").any():
            raise ValidationError("Fill every biological_sample_id before analysis.")
        if bio.astype(str).duplicated().any():
            raise ValidationError("Several columns are technical replicates of one biological sample. Collapse technical replicate raw counts by biological_sample_id before fitting; technical replicates do not increase the number of biological replicates.")
    if "cultivation_id" in metadata and factor in metadata:
        culture = metadata["cultivation_id"]
        if culture.isna().any() or culture.astype(str).str.strip().eq("").any():
            raise ValidationError("Fill cultivation_id for every sample.")
        for level in (str(numerator), str(denominator)):
            n_cultures = metadata.loc[metadata[factor].astype(str).eq(level), "cultivation_id"].nunique()
            if n_cultures < 2:
                raise ValidationError(f"Group '{level}' contains only {n_cultures} independent cultivation. Technical replicates and repeated time points from one cultivation do not provide biological replication. Use descriptive normalized expression or obtain independent cultivations.")
        if culture.astype(str).duplicated().any() and "cultivation_id" not in covariates:
            raise ValidationError("Samples repeatedly measure the same cultivation. Include cultivation_id as a paired/culture adjustment factor for within-cultivation comparisons, or subset one sample per cultivation. A between-cultivation treatment effect confounded with culture requires a different design.")
    columns = list(covariates) + [factor]
    if any(not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", c) for c in columns):
        raise ValidationError("Factor column names must use letters, digits, and underscores and start with a letter. Rename columns such as 'run batch' to 'run_batch'.")
    missing = [c for c in columns if c not in metadata]
    if missing:
        raise ValidationError("Metadata is missing selected factors: " + ", ".join(missing))
    meta = metadata.reindex(counts.columns).copy()
    for col in columns:
        if meta[col].isna().any() or meta[col].astype(str).str.strip().eq("").any():
            raise ValidationError(f"Metadata factor '{col}' has missing values. Annotate every included sample.")
        meta[col] = meta[col].astype(str).str.strip()
        if meta[col].nunique() < 2:
            raise ValidationError(f"'{col}' has only one group in the selected samples. Remove it as an adjustment factor or include more groups.")
    levels = meta[factor].value_counts()
    for level in (str(numerator), str(denominator)):
        if level not in levels:
            raise ValidationError(f"Group '{level}' is absent from metadata factor '{factor}'.")
        if levels[level] < 2:
            raise ValidationError(f"Group '{level}' has only {levels[level]} sample. Differential expression needs at least two independent biological replicates per compared group; technical replicates do not count.")
    # Same treatment coding as an additive categorical formula with an intercept.
    design_matrix = np.column_stack([
        np.ones(len(meta)),
        *[pd.get_dummies(meta[c], drop_first=True, dtype=float).to_numpy() for c in columns],
    ])
    rank = np.linalg.matrix_rank(design_matrix)
    if rank < design_matrix.shape[1]:
        raise ValidationError(
            "The selected factors are confounded: their effects cannot be separated. "
            "For example, if all A samples are in run R2 and all B samples in run R3, "
            "a model cannot distinguish run from A/B. Remove a redundant adjustment, "
            "or obtain samples crossing both factors. An unadjusted A/B result still includes any run effect."
        )
    if len(meta) <= design_matrix.shape[1]:
        raise ValidationError(
            "Too many factor levels for the number of samples: no residual degrees of freedom remain. "
            "Remove an unnecessary adjustment factor or obtain additional independent biological replicates."
        )
    return meta, "~ " + " + ".join(columns)


def run_differential(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    factor: str,
    numerator: str,
    denominator: str,
    covariates: Sequence[str] = (),
    min_count: int = 10,
    min_samples: int = 2,
    alpha: float = .05,
    normalization: str = "ratio",
    independent_filter: bool = True,
    cooks_filter: bool = True,
) -> AnalysisResult:
    """Run one explicit contrast. Input orientation is genes by samples."""
    if not 0 < alpha < 1:
        raise ValidationError("Adjusted p-value threshold must be between zero and one.")
    if not isinstance(min_count, (int, np.integer)) or min_count < 0:
        raise ValidationError("Minimum read count must be a nonnegative integer.")
    if not isinstance(min_samples, (int, np.integer)) or not 1 <= min_samples <= counts.shape[1]:
        raise ValidationError("Minimum sample count must be at least one and no greater than the number of included samples.")
    if normalization not in {"ratio", "poscounts"}:
        raise ValidationError("Choose ratio or poscounts normalization.")
    try:
        array = counts.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("Raw counts must be numeric nonnegative integers.") from exc
    if not np.isfinite(array).all() or (array < 0).any() or not np.equal(array, np.floor(array)).all():
        raise ValidationError("Raw counts must be finite nonnegative integers. Normalized counts/TPM/FPKM are unsuitable.")
    if (array.sum(axis=0) == 0).any():
        raise ValidationError("A sample has zero total reads. Correct/remove that sample and its metadata row.")
    summary_rows = counts.index.astype(str).str.startswith("__")
    n_summary = int(summary_rows.sum())
    counts = counts.loc[~summary_rows].copy()
    meta, design = validate_design(counts, metadata, factor, numerator, denominator, covariates)
    # Always remove all-zero genes, even when the optional low-count threshold is 0.
    keep = ((counts >= min_count).sum(axis=1) >= min_samples) & (counts.sum(axis=1) > 0)
    filtered = counts.loc[keep].astype("int64")
    if filtered.shape[0] < 10:
        raise ValidationError("Fewer than 10 genes pass the count filter. Check the count matrix or reduce the filtering threshold.")
    if filtered.sum(axis=0).eq(0).any():
        raise ValidationError("A sample has no reads after low-count filtering. Reduce the filter or check that sample.")
    if normalization == "ratio" and not filtered.gt(0).all(axis=1).any():
        raise ValidationError("Every retained gene has a zero in at least one sample, so ratio normalization is unavailable. Choose poscounts normalization for this sparse matrix.")
    try:
        from pydeseq2.dds import DeseqDataSet
        from pydeseq2.ds import DeseqStats
    except ImportError as exc:
        raise ValidationError("Raw-count fitting needs PyDESeq2. Install the project's requirements, then restart the app. Existing provider results can still be viewed.") from exc
    with python_warnings.catch_warnings(record=True) as captured:
        python_warnings.simplefilter("always")
        try:
            dds = DeseqDataSet(
                counts=filtered.T,
                metadata=meta,
                design=design,
                size_factors_fit_type=normalization,
                refit_cooks=True,
                n_cpus=1,
                quiet=True,
            )
            dds.deseq2()
            stats = DeseqStats(
                dds,
                contrast=[factor, str(numerator), str(denominator)],
                alpha=alpha,
                independent_filter=bool(independent_filter),
                cooks_filter=bool(cooks_filter),
                n_cpus=1,
                quiet=True,
            )
            stats.summary()
        except (ValueError, KeyError, RuntimeError, np.linalg.LinAlgError) as exc:
            raise ValidationError(
                "The statistical model could not be fitted. Check sample groups, confounding, "
                "replicate counts, and sparse/constant counts. Details: " + str(exc)[:350]
            ) from exc
    norm = pd.DataFrame(
        np.asarray(dds.layers["normed_counts"]).T,
        index=pd.Index(dds.var_names, name="gene_id"),
        columns=pd.Index(dds.obs_names, name="sample_id"),
    )
    data = stats.results_df.copy()
    data.index.name = "gene_id"
    data = data.reset_index()
    means = pd.DataFrame(index=norm.index)
    for level in meta[factor].unique():
        means[level] = norm.loc[:, meta.index[meta[factor].eq(level)]].mean(axis=1)
    plot_metadata = meta.copy()
    if "group" in plot_metadata and factor != "group":
        original_group_name = "input_group"
        while original_group_name in plot_metadata:
            original_group_name = "_" + original_group_name
        plot_metadata[original_group_name] = plot_metadata["group"]
    plot_metadata["group"] = plot_metadata[factor]
    warning_text = list(dict.fromkeys(str(w.message) for w in captured))
    warning_text = [text for text in warning_text if not text.startswith(("The default of observed=", "is_categorical_dtype is deprecated"))]
    dropped = int((~keep).sum())
    notes = [
        f"{n_summary} HTSeq summary rows (IDs starting with __) were excluded from gene analysis.",
        f"{dropped} genes were excluded before fitting (low counts or all zero). "
        f"The model tested {len(data)} retained genes. Low-count filter: >= {min_count} reads in >= {min_samples} samples.",
        "Time and adjustment factors are categorical. This is an additive model without interactions. "
        "Repeated samples from the same culture need an appropriate culture/subject adjustment and sufficient independent cultures.",
        "Log2 fold changes are unshrunken. The display fold-change cutoff is applied after the zero-effect Wald test.",
    ]
    if int(data["padj"].isna().sum()):
        notes.append(f"{int(data['padj'].isna().sum())} retained genes have no adjusted p-value due to filtering or outlier handling; these are 'Not tested'.")
    notes.extend(warning_text[:12])
    version = importlib.metadata.version("pydeseq2")
    settings = {
        "method": "PyDESeq2",
        "pydeseq2_version": version,
        "design": design,
        "contrast": [factor, str(numerator), str(denominator)],
        "factor_types": {c: "categorical" for c in list(covariates) + [factor]},
        "normalization": normalization,
        "min_count": int(min_count),
        "min_samples": int(min_samples),
        "genes_input": len(counts),
        "summary_rows_excluded": n_summary,
        "genes_tested": len(data),
        "genes_filtered": dropped,
        "alpha": float(alpha),
        "independent_filter": bool(independent_filter),
        "cooks_filter": bool(cooks_filter),
        "refit_cooks": True,
        "lfc_shrinkage": False,
        "n_cpus": 1,
        "samples": counts.columns.tolist(),
        "warnings": notes,
    }
    result = ResultTable(
        data=data,
        normalized_counts=norm,
        group_means=means,
        sample_metadata=plot_metadata,
        comparison=(str(numerator), str(denominator)),
        direction={"verified": True, "numerator": str(numerator), "denominator": str(denominator), "agreement": None, "genes_used": len(data)},
        warnings=notes,
        name=f"{numerator}_vs_{denominator}",
    )
    size_factors = pd.Series(np.asarray(dds.obs["size_factors"]), index=norm.columns, name="size_factor")
    return AnalysisResult(result, norm, meta.copy(), settings, size_factors)


def _validated_raw_array(counts: pd.DataFrame) -> np.ndarray:
    if counts.empty:
        raise ValidationError("The raw count matrix is empty.")
    if counts.index.has_duplicates or counts.columns.has_duplicates:
        raise ValidationError("Gene and sample IDs must be unique.")
    try:
        array = counts.to_numpy(dtype=float)
    except (TypeError, ValueError) as exc:
        raise ValidationError("Raw counts must be numeric nonnegative integers.") from exc
    if not np.isfinite(array).all() or (array < 0).any() or not np.equal(array, np.floor(array)).all():
        raise ValidationError("Use finite nonnegative integer raw counts. Normalized, fractional, TPM, and FPKM values cannot be used here.")
    return array


def collapse_technical_replicates(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    biological_id: str = "biological_sample_id",
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw technical libraries for each sampled biological unit.

    A biological_sample_id identifies one cultivation at one sampling time.
    cultivation_id identifies the independent cultivation across sampling times.
    """
    _validated_raw_array(counts)
    if metadata.index.has_duplicates:
        raise ValidationError("Metadata contains duplicate sample IDs.")
    if set(counts.columns) != set(metadata.index):
        raise ValidationError("Count columns and metadata sample IDs must match exactly before collapsing technical replicates.")
    if biological_id not in metadata:
        raise ValidationError(f"Metadata needs '{biological_id}' to identify technical libraries from the same cultivation and sampling time.")
    meta = metadata.reindex(counts.columns).copy()
    if meta[biological_id].isna().any() or meta[biological_id].astype(str).str.strip().eq("").any():
        raise ValidationError(f"Fill '{biological_id}' for every technical library.")
    meta[biological_id] = meta[biological_id].astype(str).str.strip()
    ignored = {"sample_id", "technical_replicate", "technical_replicate_id", "technical_replicate_number", "technical_id", "library_id", "count_file", "original_sample_id"}
    informative = [c for c in meta if c not in ignored]
    output_meta, output_counts = [], {}
    for bio, part in meta.groupby(biological_id, sort=False):
        for col in informative:
            if part[col].nunique(dropna=False) > 1:
                raise ValidationError(
                    f"Biological sample '{bio}' has inconsistent '{col}' metadata across technical replicates. "
                    "Technical libraries may be summed only when they describe the same cultivation, sampling time, and condition."
                )
        record = part.iloc[0][informative].to_dict()
        record["technical_libraries_summed"] = len(part)
        record["source_sample_ids"] = ";".join(map(str, part.index))
        record["sample_id"] = bio
        output_meta.append(record)
        output_counts[bio] = counts.loc[:, part.index].sum(axis=1)
    collapsed = pd.DataFrame(output_counts, index=counts.index)
    collapsed.columns.name = "sample_id"
    new_meta = pd.DataFrame(output_meta).set_index("sample_id")
    return collapsed, new_meta


def normalize_counts(counts: pd.DataFrame, method: str = "ratio") -> tuple[pd.DataFrame, pd.Series]:
    """Exploratory size-factor normalization without fitting a statistical model.

    ratio: median of ratios to the geometric mean across all samples, using
    genes positive in every sample. poscounts: geometric means with zero logs
    omitted and divided by total sample count, medians over positive entries,
    and size factors rescaled to geometric mean one (PyDESeq2 0.5.4 convention).
    Genes with zero log-geometric means are excluded from poscounts fitting.
    HTSeq summary features are removed. All-zero gene rows are retained as zero.
    """
    _validated_raw_array(counts)
    gene_counts = counts.loc[~counts.index.astype(str).str.startswith("__")].copy()
    if gene_counts.empty:
        raise ValidationError("No gene rows remain after removing count-summary rows.")
    array = gene_counts.to_numpy(dtype=float)
    if (array.sum(axis=0) <= 0).any():
        raise ValidationError("A sample has zero gene reads. Correct/remove it before normalization.")
    with np.errstate(divide="ignore", invalid="ignore"):
        if method == "ratio":
            positive_genes = (array > 0).all(axis=1)
            if not positive_genes.any():
                raise ValidationError("Ratio normalization needs genes with nonzero counts in every sample. Choose poscounts for this sparse matrix.")
            log_mean = np.log(array[positive_genes]).mean(axis=1)
            # exp(median(log ratios)) matches DESeq2 estimateSizeFactorsForMatrix.
            factors = np.exp(np.median(np.log(array[positive_genes]) - log_mean[:, None], axis=0))
        elif method == "poscounts":
            log_counts = np.zeros_like(array)
            np.log(array, out=log_counts, where=array > 0)
            log_mean = log_counts.sum(axis=1) / array.shape[1]
            # Match PyDESeq2 0.5.4: exclude genes with zero log-geometric
            # means (all positive entries are 1), in addition to all-zero genes.
            eligible = np.isfinite(log_mean) & (log_mean > 0)
            factors = np.empty(array.shape[1])
            for j in range(array.shape[1]):
                positive = (array[:, j] > 0) & eligible
                if not positive.any():
                    raise ValidationError("poscounts cannot estimate a sample size factor: no eligible positive-count genes remain. Check this low-depth sample or choose ratio normalization if appropriate.")
                factors[j] = np.exp(np.median(np.log(array[positive, j]) - log_mean[positive]))
            factors /= np.exp(np.log(factors).mean())
        else:
            raise ValidationError("Choose ratio or poscounts normalization.")
    if not np.isfinite(factors).all() or (factors <= 0).any():
        raise ValidationError("Size factors could not be estimated. Check sparse counts and choose an appropriate normalization.")
    normalized = pd.DataFrame(array / factors[None, :], index=gene_counts.index, columns=gene_counts.columns)
    normalized.index.name = "gene_id"
    return normalized, pd.Series(factors, index=gene_counts.columns, name="size_factor")

