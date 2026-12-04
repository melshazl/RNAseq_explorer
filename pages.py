"""Beginner guidance, methods, and reproducible in-memory exports."""
from __future__ import annotations
from datetime import datetime, timezone
from io import BytesIO
import hashlib
import importlib.metadata
import json
from pathlib import Path
import platform
import zipfile

import numpy as np
import pandas as pd
import streamlit as st

from .data import classify_results
from .plots import pca_coordinates

TECHNICAL_CAVEAT = (
    "Technical libraries from one collected culture/time sample are not independent biological replicates. "
    "Combine their raw counts before fitting a biological comparison. Imported p-values do not verify "
    "that the provider used independent cultivations or the correct model. Repeated sampling times "
    "from one cultivation do not create independent cultivation replicates. Use recorded sample "
    "identities to check the design; expression-only exploration remains descriptive."
)
from .methods import METHOD_REFERENCES as METHOD_LINKS


def start_page():
    st.title("Explore gene activity, step by step")
    st.markdown("This app was developed around **Microsynth's RNA-seq tables**, originally for *E. coli*. Files from other providers work when they contain the required columns. Only uploaded measurements are used; the example files are synthetic.")
    st.write("RNA-seq measures RNA abundance. Use these plots to compare gene expression between conditions or sampling times. Expression differences alone do not establish DNA mutations or genetic drift.")
    st.markdown("1. **Load & compare:** describe your files and samples, download matching examples, upload the tables, and click Check and load. Successful loading opens the results automatically; the top navigation lets you return to your checks.\n2. **Explore results:** choose a plot directly, set shared cutoffs, then select files, titles and columns. Missing plot inputs are explained for each file.\n3. Download the figure and its underlying data directly below that plot.")
    st.warning("Built-in functional groups are for *E. coli* BL21(DE3), AM946981.2. They are exploratory; review the memberships before scientific reporting. For other references, upload a matching class table in the sidebar.")
    st.page_link('app_pages/load.py',label='Get started: load my files',icon=':material/upload_file:')
    from .workflow_guide import workflow_guide
    workflow_guide()
    st.subheader("What do I call my samples?")
    st.write("A biological sample means one cultivation collected at one time. An independent cultivation is a biological replicate. A technical repeat is another sequencing library made from that same collected material. Technical repeats are optional and their number can differ between samples.")
    st.code("sample_id,condition,time,biological_sample_id,cultivation_id\nlibrary_1,ramp,30min,cultureA_30min,cultureA\nlibrary_2,ramp,30min,cultureA_30min,cultureA\nlibrary_3,ramp,60min,cultureA_60min,cultureA\nlibrary_4,constant,30min,cultureB_30min,cultureB",language="text")
    st.write("Upload library_1 and library_2 separately, as separate count columns or separate files. They share biological_sample_id because they repeat the same culture/time sample. library_3 has another biological_sample_id because it was collected later, but keeps cultivation_id=cultureA. The app combines raw technical counts before normalizing them. Never average them yourself.")
    st.write("'Control' and 'treated' in the examples are placeholder group names: control is the reference/baseline, and treated is the condition compared against it. Replace them with meaningful names such as ramp and constant. Neither word is a required label.")
    st.info("One library per biological sample is fine. More technical libraries do not create more independent cultivations. Biological gene-change tests need independent biological replication; descriptive activity plots remain available without it.")
    st.subheader("Which plot helps?")
    st.markdown("- **Volcano / top genes:** which genes have larger activity changes?\n- **MA:** do changes depend on gene abundance?\n- **PCA / correlation:** which samples look alike overall?\n- **Gene expression / time course:** what happened to selected genes?\n- **Heatmap:** where are relative activity patterns similar?\n- **Radial gene functions:** what fraction of genes in selected functional groups change?\n- **File selection and layout:** choose a plot type, then switch uploaded files on/off, edit their display titles, order equal-sized panels, and set Columns beside the selection buttons. Download one plot or the whole selection.")

def processing_page():
    from .methods import processing_guide
    processing_guide()


def _json_safe(value):
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, dict):
        return {str(k): _json_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set, np.ndarray, pd.Index)):
        return [_json_safe(v) for v in value]
    if isinstance(value, (datetime, pd.Timestamp)):
        return value.isoformat()
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, pd.DataFrame):
        return {"rows": len(value), "columns": list(map(str, value.columns))}
    if isinstance(value, pd.Series):
        return _json_safe(value.to_dict())
    if isinstance(value, bytes):
        return {"byte_length": len(value), "sha256": hashlib.sha256(value).hexdigest()}
    return str(value)


def _csv(data, *, index=False, index_label=None):
    return data.to_csv(index=index, index_label=index_label).encode("utf-8-sig")


def _versions():
    out = {"python": platform.python_version()}
    for package in ["streamlit", "pandas", "numpy", "plotly", "kaleido", "pydeseq2"]:
        try:
            out[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            out[package] = "not installed"
    return out


def build_export_files(result, state=None):
    """Return the active result's downloadable files; all work stays in memory."""
    state = st.session_state if state is None else state
    shown = state.get("display_data")
    if not isinstance(shown, pd.DataFrame):
        shown = result.data.copy()
        thresholds = state.get("thresholds") or {}
        if {"log2FoldChange", "padj"}.issubset(shown):
            shown = classify_results(shown,
                alpha=float(thresholds.get("padj_strictly_below", thresholds.get("alpha", .05))),
                min_abs_lfc=float(thresholds.get("absolute_log2FC_at_least", thresholds.get("min_abs_lfc", thresholds.get("min_lfc",.5)))),
                min_base_mean=float(thresholds.get("baseMean_at_least", thresholds.get("min_base_mean",0.))))
    files = {"processed_results.csv": _csv(shown), "original_results.csv": _csv(result.data)}
    if "status" in shown:
        selected = shown[shown.status.isin(["Higher", "Lower"])]
    else:
        selected = shown.iloc[0:0]
    files["threshold_selected_genes.csv"] = _csv(selected)
    original_matrix = result.normalized_counts
    if isinstance(original_matrix, pd.DataFrame) and not original_matrix.empty:
        files["normalized_counts.csv"] = _csv(original_matrix, index=True, index_label="gene_id")
    matrix = state.get("display_counts")
    if not isinstance(matrix,pd.DataFrame):
        matrix = original_matrix
    elif not matrix.empty:
        files["displayed_normalized_counts.csv"] = _csv(matrix,index=True,index_label="gene_id")
    if isinstance(result.group_means,pd.DataFrame) and not result.group_means.empty:
        files["group_means.csv"] = _csv(result.group_means,index=True,index_label="gene_id")
    metadata = result.sample_metadata
    if isinstance(metadata,pd.DataFrame) and not metadata.empty:
        files["sample_metadata.csv"] = _csv(metadata,index="sample_id" not in metadata,index_label="sample_id")
    displayed_meta = state.get("display_metadata")
    if isinstance(displayed_meta,pd.DataFrame) and not displayed_meta.empty:
        files["displayed_sample_metadata.csv"] = _csv(displayed_meta,index="sample_id" not in displayed_meta,index_label="sample_id")
    extra = state.get("extra_settings") or {}
    for key,filename,index_label in [("raw_counts","raw_counts.csv","gene_id"),("metadata","analysis_metadata.csv","sample_id"),("replicate_summary","replicate_grouping.csv","biological_sample_id")]:
        frame = extra.get(key) if isinstance(extra,dict) else None
        if isinstance(frame,pd.DataFrame) and not frame.empty:
            if key=="replicate_summary": index_label=frame.index.name or index_label
            files[filename] = _csv(frame,index=index_label not in frame,index_label=index_label)
    size_factors = extra.get("size_factors") if isinstance(extra,dict) else None
    if isinstance(size_factors,(pd.Series,dict)) and len(size_factors):
        factor_series = pd.Series(size_factors,name="size_factor")
        files["size_factors.csv"] = _csv(factor_series,index=True,index_label="sample_id")
    settings = {k:v for k,v in extra.items() if not isinstance(v,(pd.DataFrame,pd.Series))} if isinstance(extra,dict) else extra
    unavailable = {}
    if isinstance(matrix,pd.DataFrame) and not matrix.empty:
        try:
            coords, variance = pca_coordinates(matrix)
            files["pca_coordinates.csv"] = _csv(coords,index=True,index_label="sample_id")
            files["pca_explained_variance.csv"] = _csv(pd.DataFrame({"component":["PC1","PC2"],"fraction_explained":variance}))
        except ValueError as exc:
            unavailable["PCA"] = str(exc)
        if matrix.shape[1] >= 2 and matrix.shape[0] >= 2:
            values = np.log2(matrix+1)
            if np.isfinite(values.to_numpy()).all() and values.std(axis=0).gt(1e-12).all():
                files["sample_correlations.csv"] = _csv(values.corr(),index=True,index_label="sample_id")
            else:
                unavailable["sample_correlation"] = "Undefined for missing/nonfinite values or constant sample profiles."
    figure = state.get("current_figure")
    if figure:
        try:
            import plotly.io as pio
            from plotly.graph_objects import Figure
            fig = pio.from_json(figure) if isinstance(figure,str) else Figure(figure)
            files["last_plot.html"] = pio.to_html(fig,include_plotlyjs=True,full_html=True).encode("utf-8")
            files["last_plot.json"] = pio.to_json(fig).encode("utf-8")
        except (TypeError, ValueError) as exc:
            unavailable["last_plot"] = str(exc)
    technical = state.get("technical")
    descriptive = bool(extra.get("descriptive")) if isinstance(extra,dict) else False
    inference_note = ("Descriptive normalization only; no differential-expression test was performed in this run." if descriptive
        else "Biological treatment inference is unsupported: technical libraries do not provide independent cultivation replication." if technical
        else "Interpret test results only if biological samples are independent and the model matches the design; software cannot establish experimental independence.")
    manifest = {
        "export_schema_version":1,
        "app":"BL21(DE3) transcriptomics explorer",
        "created_at_utc":datetime.now(timezone.utc).isoformat(),
        "loaded_at":state.get("loaded_at"),
        "active_result_name":result.name,
        "source_files":state.get("sources",[]),
        "reference":state.get("reference"),
        "reference_note":"Reference metadata only; changing an accession does not remap reads or convert gene IDs.",
        "comparison_from_source":result.comparison,
        "display_contrast":state.get("display_contrast"),
        "direction_assessment":result.direction,
        "thresholds":state.get("thresholds",{}),
        "analysis_settings":settings,
        "technical_replicates":technical,
        "technical_caveat":TECHNICAL_CAVEAT,
        "biological_inference":inference_note,
        "warnings":result.warnings,
        "software_versions":_versions(),
        "rows_in_original_result":len(result.data),
        "rows_in_processed_result":len(shown),
        "sample_view_columns":list(matrix.columns) if isinstance(matrix,pd.DataFrame) else [],
        "threshold_selected_genes":len(selected),
        "sample_plot_transform":"log2(normalized count + 1); PCA centered across samples, top 2000 variable genes; heatmap may row-scale",
        "not_included":unavailable,
        "methods":METHOD_LINKS,
        "files":{name:{"sha256":hashlib.sha256(content).hexdigest(),"bytes":len(content)} for name,content in files.items()},
    }
    files["manifest.json"] = json.dumps(_json_safe(manifest),ensure_ascii=False,indent=2,allow_nan=False).encode("utf-8")
    return files


def build_export_bundle(result, state=None):
    """Return a ZIP byte string suitable for Streamlit download_button or tests."""
    files = build_export_files(result,state)
    stream = BytesIO()
    with zipfile.ZipFile(stream,"w",compression=zipfile.ZIP_DEFLATED) as archive:
        for name,content in files.items():
            archive.writestr(name,content)
    return stream.getvalue()


