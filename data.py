"""Provider tables, counts, metadata, and clear input validation."""
from __future__ import annotations
import csv
from dataclasses import dataclass, field
from io import StringIO
from pathlib import Path
import re
from typing import Any
import numpy as np
import pandas as pd

class ValidationError(ValueError):
    """An input problem suitable for display to beginners."""

@dataclass
class ResultTable:
    data: pd.DataFrame
    normalized_counts: pd.DataFrame = field(default_factory=pd.DataFrame)
    group_means: pd.DataFrame = field(default_factory=pd.DataFrame)
    sample_metadata: pd.DataFrame = field(default_factory=pd.DataFrame)
    comparison: tuple[str, str] | None = None
    direction: dict[str, Any] = field(default_factory=dict)
    warnings: list[str] = field(default_factory=list)
    name: str = "Uploaded results"
    identifier_kind: str = "gene_ids"
    analysis_design_check: dict[str, Any] = field(default_factory=dict)

def read_table(source: Any, filename: str | None = None) -> pd.DataFrame:
    name = filename or getattr(source, "name", str(source) if isinstance(source, (str, Path)) else "table")
    if Path(name).suffix.lower() in {".xlsx", ".xls", ".fastq", ".fq", ".bam", ".gz"}:
        raise ValidationError("Upload a plain CSV or TSV table. Save Excel as CSV first. FASTQ/BAM reads need upstream quantification.")
    if isinstance(source, (str, Path)):
        raw = Path(source).read_bytes()
    elif isinstance(source, bytes):
        raw = source
    elif hasattr(source, "getvalue"):
        raw = source.getvalue()
    elif hasattr(source, "read"):
        raw = source.read()
    else:
        raise ValidationError("Choose a readable CSV or TSV file.")
    if isinstance(raw, bytes):
        try:
            raw = raw.decode("utf-8-sig")
        except UnicodeDecodeError as exc:
            raise ValidationError("Export the file as CSV UTF-8 or tab-separated UTF-8 text.") from exc
    if not raw or not raw.strip():
        raise ValidationError("This file is empty. Include column headers and data rows.")
    if len(raw) > 100 * 1024 * 1024:
        raise ValidationError("This table exceeds 100 MB. Upload gene-level tables rather than sequence reads.")
    first = next(line for line in raw.splitlines() if line.strip())
    try:
        sep = csv.Sniffer().sniff(first, delimiters="\t,;").delimiter
    except csv.Error as exc:
        raise ValidationError("No separate columns found. Use comma, tab, or semicolon separators and a header row.") from exc
    headers = [h.strip() for h in next(csv.reader([first], delimiter=sep))]
    if any(not h for h in headers):
        raise ValidationError("A column header is empty. Give every column a unique name, including the ID column.")
    dup = pd.Index(headers)[pd.Index(headers).duplicated()].unique().tolist()
    if dup:
        raise ValidationError("Duplicate column names: " + ", ".join(dup[:5]) + ". Every sample needs a unique name.")
    try:
        df = pd.read_csv(StringIO(raw), sep=sep, dtype=str, keep_default_na=False)
    except (pd.errors.ParserError, ValueError) as exc:
        raise ValidationError("Rows have inconsistent column counts. Check separators and quoting.") from exc
    df.columns = [c.strip() for c in df.columns]
    df = df.mask(df.apply(lambda column: column.str.fullmatch(r"\s*(?:NA|NaN|nan|null|NULL)?\s*", na=False)))
    if df.empty:
        raise ValidationError("The table contains a header but no data rows.")
    return df

def _ids(df: pd.DataFrame, aliases: tuple[str, ...], kind: str) -> pd.DataFrame:
    found = next((c for c in aliases if c in df), None)
    if found is None:
        raise ValidationError(f"Missing {kind} ID column. Name it '{aliases[0]}'.")
    ids = df[found].astype("string").str.strip()
    if ids.isna().any() or ids.eq("").any():
        raise ValidationError(f"Some {kind} IDs are blank. Fill in every ID.")
    dup = ids[ids.duplicated()].unique().tolist()
    if dup:
        raise ValidationError(f"Duplicate {kind} IDs: " + ", ".join(dup[:5]) + ". Use unique IDs; do not silently merge entries.")
    df = df.copy()
    df[aliases[0]] = ids.astype(str)
    return df

def _numeric(series: pd.Series, name: str, allow_missing: bool = False) -> pd.Series:
    value = pd.to_numeric(series, errors="coerce")
    bad = series.notna() & value.isna()
    if bad.any():
        raise ValidationError(f"Column '{name}' has a non-number ('{str(series[bad].iloc[0])[:40]}'). Use decimal points; leave unavailable statistics blank or NA.")
    if not allow_missing and value.isna().any():
        raise ValidationError(f"Column '{name}' has missing counts. Every gene/sample count must be present.")
    if np.isinf(value.to_numpy(dtype=float)).any():
        raise ValidationError(f"Column '{name}' contains infinity. Supply finite values or NA for unavailable statistics.")
    return value.astype(float)

def comparison_from_filename(filename: str) -> tuple[str, str] | None:
    stem = re.sub(r"\.(csv|tsv|txt)$", "", Path(filename).name, flags=re.I)
    stem = re.sub(r"^DiffGene_results_", "", stem, flags=re.I)
    stem = re.sub(r"_annotated$", "", stem, flags=re.I)
    if "_vs_" not in stem:
        return None
    left, right = stem.split("_vs_", 1)
    return (left, right) if left and right else None

def infer_direction(data: pd.DataFrame, group_means: pd.DataFrame, comparison: tuple[str, str] | None) -> dict[str, Any]:
    answer = {"verified": False, "numerator": None, "denominator": None, "agreement": None, "genes_used": 0}
    if comparison is None or not all(c in group_means for c in comparison):
        return answer
    a, b = comparison
    means = group_means.reindex(data["gene_id"])
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.log2(means[a].to_numpy(dtype=float) / means[b].to_numpy(dtype=float))
    lfc = data["log2FoldChange"].to_numpy(dtype=float)
    valid = np.isfinite(ratio) & np.isfinite(lfc) & (np.abs(lfc) >= .25) & (np.abs(ratio) >= .25)
    if "baseMean" in data:
        valid &= data["baseMean"].to_numpy(dtype=float) >= 10
    answer["genes_used"] = int(valid.sum())
    if valid.sum() >= 20:
        agreement = float((np.sign(ratio[valid]) == np.sign(lfc[valid])).mean())
        if agreement >= .8:
            answer.update(numerator=a, denominator=b, agreement=agreement)
        elif agreement <= .2:
            answer.update(numerator=b, denominator=a, agreement=1-agreement)
    return answer

def load_results(source: Any, filename: str | None = None) -> ResultTable:
    name = Path(filename or getattr(source, "name", str(source) if isinstance(source, (str, Path)) else "Uploaded results")).name
    df = read_table(source, filename)
    name_column = next((c for c in ("gene", "gene_name", "gene_symbol", "Gene", "GeneName") if c in df), None)
    if name_column and name_column != "gene": df["gene"] = df[name_column]
    has_ids = any(c in df for c in ("gene_id", "ID", "Geneid", "GeneID", "locus_tag"))
    df = _ids(df, ("gene_id", "ID", "Geneid", "GeneID", "locus_tag", "gene"), "gene")
    identifier_kind = "gene_ids" if has_ids else "gene_symbols"
    missing = [c for c in ("log2FoldChange", "padj") if c not in df]
    if missing:
        raise ValidationError("Missing result columns: " + ", ".join(missing) + ". Upload a differential-expression table, or choose Raw counts for integer read counts. padj means adjusted p-value.")
    warnings = []
    for col in ("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"):
        if col in df:
            df[col] = _numeric(df[col], col, allow_missing=True)
    for col in ("pvalue", "padj"):
        if col in df and ((df[col].dropna() < 0) | (df[col].dropna() > 1)).any():
            raise ValidationError(f"'{col}' must be between 0 and 1 or NA; do not upload -log10 p-values.")
    for col in ("baseMean", "lfcSE"):
        if col in df and df[col].lt(0).any():
            raise ValidationError(f"'{col}' cannot be negative.")
    if "baseMean" not in df:
        warnings.append("No baseMean column: the MA plot is unavailable. Volcano, Top genes and radial plots can still use the supplied fold changes and adjusted p-values.")
    n_missing = int(df["padj"].isna().sum())
    if n_missing:
        warnings.append(f"{n_missing} genes have missing adjusted p-values. They remain 'Not tested', rather than becoming significant or zero.")
    comp = comparison_from_filename(name)
    groups = [c for c in (comp or ()) if c in df]
    # Verify adjacent library blocks and group summaries from the contents,
    # even when the file has been renamed. Do not treat statistics or a group
    # average as an extra library.
    checked_means={};blocks={};block=[]
    statistics={"baseMean","log2FoldChange","lfcSE","stat","pvalue","padj","gene_id","ID","Geneid","GeneID","gene","gene_name","gene_symbol","locus_tag"}
    for col in df:
        if re.fullmatch(r".+[-_]\d+",col) and col not in groups:
            block.append(col);continue
        if block and col not in statistics:
            values=df[block].apply(pd.to_numeric,errors="coerce");mean=pd.to_numeric(df[col],errors="coerce")
            ok=not values.isna().all().any() and not mean.isna().all() and np.allclose(values.mean(axis=1,skipna=False),mean,rtol=1e-5,atol=1e-3,equal_nan=True)
            if col in groups or ok:checked_means[col]=bool(ok)
            if ok:
                blocks[col]=list(block)
                if col not in groups:groups.append(col)
        block=[]
    index = pd.Index(df["gene_id"], name="gene_id")
    means = pd.DataFrame(index=index)
    for col in groups:
        vals = _numeric(df[col], col, allow_missing=True)
        if vals.lt(0).any():raise ValidationError(f"Group mean '{col}' contains negative counts.")
        means[col] = vals.to_numpy()
    known=[c for c in df if re.fullmatch(r"R\d+_S\d+_\d+",c) or re.match(r"^(?:norm(?:alized)?_?count[s]?_|sample_)",c,re.I)]
    discovered=set(c for block in blocks.values() for c in block)
    samples=[c for c in df if c in known or c in discovered]
    counts = pd.DataFrame(index=index)
    for col in samples:
        vals = _numeric(df[col], col, allow_missing=True)
        if vals.lt(0).any():
            raise ValidationError(f"Sample '{col}' contains negative normalized counts.")
        counts[col] = vals.to_numpy()
    if samples:
        incomplete = int(np.count_nonzero(counts.isna().to_numpy().any(axis=1)))
        if incomplete:
            counts = counts.dropna(axis=0, how="any")
            warnings.append(f"{incomplete} genes have incomplete normalized counts and are excluded from sample plots. Original result rows and NA values are preserved.")
    metadata = pd.DataFrame(index=pd.Index(samples, name="sample_id"))
    mapping, waiting = {}, []
    for col in df:
        if col in samples:
            waiting.append(col)
        if col in groups:
            mapping.update({s: col for s in waiting})
            waiting = []
    metadata["group"] = [mapping.get(s, s.rsplit("_", 1)[0]) for s in samples]
    metadata.attrs["inferred_groups"]=True
    metadata.attrs["group_mean_checks"]=checked_means
    if samples:
        warnings.append("Sample groups were inferred from column order and filename. Check the sample sheet; names alone do not prove biological independence.")
    else:
        warnings.append("No recognized normalized sample columns. Sample plots need columns named, for example, R2_S2_1 or sample_1.")
    pc = [c for c in df if re.fullmatch(r"PC\d+", c)]
    if pc:
        warnings.append(f"Excluded {len(pc)} gene-level PC columns. Sample PCA is recomputed from normalized sample counts.")
    direction = infer_direction(df, means, comp)
    if direction["numerator"]:
        warnings.append(f"Group means suggest positive log2 fold change means {direction['numerator']} / {direction['denominator']} ({direction['agreement']:.1%} sign agreement). Confirm the contrast with the provider.")
    else:
        warnings.append("Fold-change direction is unverified. Confirm the numerator and denominator with the provider.")
    return ResultTable(df, counts, means, metadata, comp, direction, warnings, name, identifier_kind)

def classify_results(data: pd.DataFrame, alpha: float = .05, min_abs_lfc: float = 1., min_base_mean: float = 0.) -> pd.DataFrame:
    if not 0 < alpha < 1:
        raise ValidationError("Adjusted p-value threshold must be between zero and one.")
    if min_abs_lfc < 0 or min_base_mean < 0:
        raise ValidationError("Expression and fold-change thresholds cannot be negative.")
    if min_base_mean > 0 and "baseMean" not in data:
        raise ValidationError("Mean-expression filtering needs baseMean. Set the threshold to zero for this file.")
    df = data.copy()
    tested = df["padj"].notna() & df["log2FoldChange"].notna()
    mean_pass = df["baseMean"].ge(min_base_mean) if "baseMean" in df else pd.Series(True, index=df.index)
    significant = tested & df["padj"].lt(alpha) & df["log2FoldChange"].abs().ge(min_abs_lfc) & mean_pass & df["log2FoldChange"].ne(0)
    df["status"] = "Not significant"
    df.loc[~tested, "status"] = "Not tested"
    df.loc[significant & df["log2FoldChange"].gt(0), "status"] = "Higher"
    df.loc[significant & df["log2FoldChange"].lt(0), "status"] = "Lower"
    df["passes_mean_filter"] = mean_pass
    return df

def load_counts(source: Any, filename: str | None = None) -> pd.DataFrame:
    df = _ids(read_table(source, filename), ("gene_id", "ID", "Geneid", "GeneID"), "gene")
    if any(c in df for c in ("log2FoldChange", "padj", "baseMean", "TPM", "FPKM")):
        raise ValidationError("This is processed data. Use Existing results for DEG tables. Raw analysis requires unnormalized integer read counts, not TPM/FPKM or normalized counts.")
    cols = [c for c in df if c not in {"gene_id", "ID", "Geneid", "GeneID"}]
    if len(cols) < 1:
        raise ValidationError("Include gene_id plus at least one sample column. One library supports descriptive expression; differential testing needs independent biological replicates.")
    counts = pd.DataFrame(index=pd.Index(df["gene_id"], name="gene_id"))
    for col in cols:
        values = _numeric(df[col], col)
        if values.lt(0).any() or not np.equal(values, np.floor(values)).all():
            raise ValidationError(f"'{col}' contains negative or fractional counts. Supply nonnegative integer raw counts; normalized/TPM/FPKM data cannot be fitted.")
        if values.ge(float(np.iinfo(np.int64).max)).any():
            raise ValidationError(f"'{col}' contains counts too large to process. Check number formatting.")
        counts[col] = values.to_numpy(dtype=np.int64)
    if counts.sum(axis=0).eq(0).any():
        raise ValidationError("Samples have zero total reads: " + ", ".join(counts.columns[counts.sum(axis=0).eq(0)]) + ". Correct/remove them and their metadata rows.")
    return counts

def load_metadata(source: Any, filename: str | None = None) -> pd.DataFrame:
    df = _ids(read_table(source, filename), ("sample_id", "sample", "Sample", "SampleID"), "sample")
    return df.drop(columns=[c for c in ("sample", "Sample", "SampleID") if c in df]).set_index("sample_id")

def validate_accession(accession: str) -> str:
    accession = accession.strip()
    if accession and not re.fullmatch(r"(?:[A-Z]{1,6}_?\d{5,12})(?:\.\d+)?", accession):
        raise ValidationError("Use a GenBank/RefSeq nucleotide accession from your provider's alignment report, optionally including its version (.1). A strain name alone is insufficient.")
    return accession

