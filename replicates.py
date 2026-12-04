"""Explicit experimental-unit handling without assuming a replicate count."""
from dataclasses import dataclass, field
import pandas as pd
from .data import ValidationError
from .differential import _validated_raw_array, collapse_technical_replicates

@dataclass
class ReplicatePreparation:
    counts: pd.DataFrame
    metadata: pd.DataFrame
    summary: pd.DataFrame
    settings: dict
    warnings: list[str] = field(default_factory=list)


def prepare_replicates(counts, metadata, mode):
    """Prepare none/technical/unknown library layouts for downstream analysis.

    One biological_sample_id identifies a culture at one time. Its number of
    libraries may be one or any larger number and need not match other samples.
    Related times are tracked separately through cultivation_id.
    """
    if mode not in {"none", "technical", "unknown"}:
        raise ValidationError("Choose a supported technical replicate layout.")
    _validated_raw_array(counts)
    if metadata.index.has_duplicates:
        raise ValidationError("Use one sample-sheet row per unique library sample_id.")
    absent = counts.columns.difference(metadata.index)
    extra = metadata.index.difference(counts.columns)
    if len(absent) or len(extra):
        raise ValidationError("Count columns and sample_id values must match exactly before processing technical replicates.")
    meta = metadata.reindex(counts.columns).copy()
    meta.index.name = "sample_id"
    notes = []
    if mode == "unknown":
        labels = pd.Series(meta.index.astype(str), index=meta.index)
        notes.append("Replicate structure is unconfirmed. Each library is shown separately; no technical libraries are summed and biological differential-expression testing is unavailable.")
    else:
        if "biological_sample_id" not in meta:
            if mode == "technical":
                raise ValidationError("Identify technical repeats with biological_sample_id: use the same ID for libraries from one cultivation at one sampling time. Any number of libraries is allowed.")
            meta["biological_sample_id"] = meta.index.astype(str)
        labels = meta["biological_sample_id"]
        if labels.isna().any() or labels.astype(str).str.strip().eq("").any():
            raise ValidationError("Fill biological_sample_id for every library. Technical repeats share an ID; a library without repeats gets its own unique ID.")
        labels = labels.astype(str).str.strip()
        meta["biological_sample_id"] = labels
        if mode == "none" and labels.duplicated().any():
            raise ValidationError("You selected no technical replicates, but biological_sample_id is repeated. Choose technical replicates to combine these libraries, or correct the IDs if they represent separate biological samples.")
    rows = []
    for identifier, libraries in labels.groupby(labels, sort=False):
        n = len(libraries)
        rows.append({"biological_sample_id":identifier,"libraries_per_sample":n,
                     "technical_repeats":n-1,"source_sample_ids":";".join(map(str,libraries.index))})
    summary = pd.DataFrame(rows).set_index("biological_sample_id")
    if mode == "unknown": summary.index.name = "library_id"
    if mode == "technical":
        prepared_counts, prepared_meta = collapse_technical_replicates(counts, meta)
        if not summary.libraries_per_sample.gt(1).any():
            notes.append("Each biological sample currently has one library. This is allowed; no repeated libraries need combining.")
    else:
        prepared_counts, prepared_meta = counts.copy(), meta
    settings = {"mode":mode,"summary_unit":"library" if mode=="unknown" else "biological_sample",
                "input_libraries":counts.shape[1],"output_samples":prepared_counts.shape[1],
                "libraries_combined":counts.shape[1]-prepared_counts.shape[1],
                "technical_libraries_collapsed":bool(mode=="technical" and summary.libraries_per_sample.gt(1).any()),
                "inference_allowed":mode!="unknown",
                "libraries_per_biological_sample":summary.libraries_per_sample.to_dict() if mode!="unknown" else {}}
    return ReplicatePreparation(prepared_counts, prepared_meta, summary, settings, notes)
