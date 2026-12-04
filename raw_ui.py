"""Raw-count upload, descriptive normalization, and independent-replicate testing."""
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
import streamlit as st
from .data import ResultTable, ValidationError, load_counts, load_metadata, read_table
from .differential import normalize_counts, run_differential
from .replicates_ui import replicate_controls

IDS = {"sample_id", "sample", "Sample", "SampleID", "biological_sample_id", "technical_replicate", "technical_replicate_id", "technical_replicate_number", "technical_id", "library_id", "technical_libraries_summed", "source_sample_ids", "original_sample_id", "count_file", "replicate_type"}

def _source(upload):
    value = upload.getvalue()
    return {"name": upload.name, "sha256": hashlib.sha256(value).hexdigest(), "bytes": len(value)}

def _align(counts, meta):
    absent = sorted(set(counts.columns) - set(meta.index))
    extra = sorted(set(meta.index) - set(counts.columns))
    if absent or extra:
        raise ValidationError("Sample IDs must match exactly, including hyphens/underscores. Missing metadata for: " + ", ".join(absent[:8]) + ". Metadata IDs absent from counts: " + ", ".join(extra[:8]) + ".")
    return meta.reindex(counts.columns)

def _annotation(upload):
    from .reference import load_annotation
    return load_annotation(upload,upload.name)

def _annotate(result,annotation):
    from .reference_ui import apply_annotation
    apply_annotation(result,annotation)

def raw_input(*, navigate=False):
    from .session import remember
    st.subheader("Upload the files for your answers")
    st.write("Upload gene-level tables after reads have been aligned and counted. FASTQ/BAM processing happens upstream.")
    with st.expander("What files do I need?"):
        st.markdown(
            "**Counts:** CSV/TSV with one gene per row, a gene_id column (also ID/GeneID), and one column per library. "
            "Use original nonnegative whole read counts. Normalized counts, TPM, and FPKM cannot be fitted.\n\n"
            "**Sample sheet:** CSV/TSV with sample_id matching count-column names exactly, plus condition/time/batch factors. "
            "biological_sample_id identifies one cultivation at one sampling time. cultivation_id identifies the independent cultivation across time. "
            "Technical libraries from the same sampled material share biological_sample_id.\n\n"
            "No technical repeats are required. One or any number of libraries per sampled biological unit is supported, including unequal counts. Repeated time points from one culture do not create independent cultivations."
        )
        st.download_button("Count-table template", "gene_id,A1,A2,B1,B2\nB21_00001,120,130,240,250\nB21_00002,50,60,55,65\n", "counts_example.csv", "text/csv", key="raw_count_template")
        st.download_button("Sample-sheet template", "sample_id,condition,time,batch,biological_sample_id,cultivation_id\nA1,A,T1,run1,cultureA1_T1,cultureA1\nA2,A,T1,run1,cultureA2_T1,cultureA2\nB1,B,T1,run1,cultureB1_T1,cultureB1\nB2,B,T1,run1,cultureB2_T1,cultureB2\n", "sample_sheet_example.csv", "text/csv", key="raw_meta_template")
        st.caption("The templates show structure. A real model needs a genome-wide count table.")
    local = False
    annotation, sources = None, []
    try:
        c1, c2 = st.columns(2)
        count_files = c1.file_uploader("Read-count table(s): one separate column per library", type=["csv", "tsv", "txt", "counts"], accept_multiple_files=True, key="raw_counts_upload")
        meta_file = c2.file_uploader("Sample list: explains which culture/time each library belongs to", type=["csv", "tsv", "txt"], key="raw_meta_upload")
        examples=Path(__file__).resolve().parents[1]/"examples"
        mixed=st.session_state.get("planned_replicates") in {"The same number of technical repeats for every sample","Different numbers of technical repeats"}
        count_example="mixed_libraries_counts.csv" if mixed else "counts.csv"
        meta_example="mixed_libraries_metadata.csv" if mixed else "metadata.csv"
        c1.download_button("Example read-count table",(examples/count_example).read_bytes(),count_example,"text/csv",key="upload_count_example")
        c2.download_button("Example sample list",(examples/meta_example).read_bytes(),meta_example,"text/csv",key="upload_meta_example")
        st.caption("Use Add more files to add count tables. Replace file changes the sample list; the cross removes a selected file. Run Normalize counts or Fit differential expression again after changing inputs.")
        if mixed:st.caption("These synthetic examples demonstrate unequal library counts. For equal repeats, use the same column/row structure and add the specified number for each biological_sample_id.")
        annotation_file = st.file_uploader("Optional gene names: gene_id, gene, product", type=["csv", "tsv", "txt"], key="raw_annotation_upload")
        if not count_files or meta_file is None:
            st.info("Upload counts and a sample list. Each technical repeat stays separate: use its own column, or its own file with a unique column name. Do not average repeats before upload.")
            return
        if not isinstance(count_files,list): count_files=[count_files]
        from .upload_formats import load_library_counts,load_sample_sheet,align_sheet
        from .performance import session_value
        tables=session_value("raw_library_tables", [(f.name,_source(f)["sha256"]) for f in count_files], lambda: [load_library_counts(f,f.name) for f in count_files])
        if any(set(t.index)!=set(tables[0].index) for t in tables): raise ValidationError("Count files contain different gene IDs. Use the same reference and complete gene list in every file.")
        counts=pd.concat([t.reindex(tables[0].index) for t in tables],axis=1)
        if counts.columns.has_duplicates: raise ValidationError("Every library needs a unique column name, also across separate files.")
        meta=session_value("raw_sample_sheet",_source(meta_file)["sha256"],lambda:load_sample_sheet(meta_file,meta_file.name))
        sources=[_source(f) for f in count_files]+[_source(meta_file)]
        if annotation_file is not None:
            annotation=_annotation(annotation_file); sources.append(_source(annotation_file))
        meta = align_sheet(meta,counts.columns)
        summary = counts.index.astype(str).str.startswith("__")
        if summary.any():
            st.info(f"Excluded {int(summary.sum())} HTSeq mapping-summary rows (IDs starting with __); these are not genes.")
            counts = counts.loc[~summary].copy()
        if counts.empty:
            raise ValidationError("No gene counts remain. Select a gene-by-sample raw-count matrix.")
        st.caption(f"Loaded {len(counts):,} genes and {counts.shape[1]} library columns.")
        st.dataframe(meta.reset_index(), hide_index=True, width="stretch",alt='Library-to-sample assignments used to group raw counts before analysis.')
        st.caption("Check conditions, times, independent cultivations, and technical libraries before continuing.")
        dataset_key = hashlib.sha256("|".join(str(x.get("sha256","")) for x in sources).encode()).hexdigest()[:12]
        layout_key="replicate_layout_"+dataset_key
        if layout_key not in st.session_state and "planned_replicates" in st.session_state:
            from .replicates_ui import MODES
            planned=st.session_state.planned_replicates
            code="none" if planned=="One library per sample" else "technical"
            st.session_state[layout_key]=next(k for k,v in MODES.items() if v==code)
        prepared = replicate_controls(counts, meta, local=local, dataset_key=dataset_key)
        expected=st.session_state.get("planned_samples")
        if expected and prepared.settings["inference_allowed"] and prepared.counts.shape[1]!=expected:
            raise ValidationError(f"You described {expected} culture/time samples, but the sample list defines {prepared.counts.shape[1]}. Correct your answers or the biological_sample_id labels.")
        if st.session_state.get("planned_replicates")=="The same number of technical repeats for every sample" and not prepared.summary.libraries_per_sample.eq(st.session_state.get("planned_libraries",1)).all():
            raise ValidationError("The library counts in your sample list do not match the number you described. Correct the answers or the sample IDs.")
        counts, meta = prepared.counts, prepared.metadata
        factors = [c for c in meta if c not in IDS and not str(c).startswith("_") and meta[c].nunique(dropna=True) >= 2]
        preferred = next((c for c in ("condition_time", "group", "condition", "time") if c in factors), None)
        group_factor = st.selectbox("Group samples for plots", factors or ["Each sample separately"], index=factors.index(preferred) if preferred else 0, key="raw_group_factor")
        if st.checkbox("Use selected metadata groups only", key="raw_subset"):
            if not factors:
                raise ValidationError("Add a varying condition/time column before subsetting.")
            subset_factor = st.selectbox("Select samples using", factors, key="raw_subset_factor")
            levels = sorted(meta[subset_factor].dropna().astype(str).unique())
            chosen = st.multiselect("Keep these groups", levels, default=levels, key="raw_subset_levels")
            keep = meta.index[meta[subset_factor].astype(str).isin(chosen)]
            if not len(keep):
                raise ValidationError("No samples selected. Keep at least one metadata group.")
            counts, meta = counts.loc[:, keep], meta.loc[keep]
        normalization = st.selectbox("Adjust for different sequencing depths", ["poscounts", "ratio"], key="raw_normalization", help="poscounts handles sparse count matrices; ratio uses genes nonzero in every included sample.")
        modes = ["Normalize and explore (no statistical tests)"] + ([] if local or not prepared.settings["inference_allowed"] else ["Test differential expression"])
        mode = st.radio("What would you like to do?", modes, key="raw_mode")
        if mode == modes[0]:
            st.write("Creates normalized expression for PCA, correlations, heatmaps, and gene plots. No p-values or significance calls are calculated.")
            if st.button("Normalize counts", type="primary", key="raw_normalize_run"):
                norm, size = normalize_counts(counts, method=normalization)
                plot_meta = meta.copy()
                if "group" in plot_meta and group_factor != "group":
                    plot_meta["input_group"] = plot_meta["group"]
                plot_meta["group"] = meta[group_factor].astype(str) if group_factor in meta else meta.index.astype(str)
                means = pd.DataFrame(index=norm.index)
                for level in plot_meta["group"].unique():
                    means[level] = norm.loc[:, plot_meta.index[plot_meta["group"].eq(level)]].mean(axis=1)
                data = pd.DataFrame({"gene_id": norm.index, "baseMean": norm.mean(axis=1).to_numpy(), "log2FoldChange": np.nan, "padj": np.nan})
                result = ResultTable(data=data, normalized_counts=norm, group_means=means, sample_metadata=plot_meta, name="Descriptive normalized counts", warnings=["Descriptive expression only: no differential-expression statistics or p-values were calculated."] + prepared.warnings)
                _annotate(result, annotation)
                settings = {"method": "descriptive normalization", "normalization": normalization, "samples": counts.columns.tolist(), "group_factor": group_factor, "technical_libraries_collapsed": prepared.settings["technical_libraries_collapsed"], "replicate_layout": prepared.settings}
                remember(result, sources, technical=local, extra={"settings": settings, "analysis_settings": settings, "size_factors": size, "raw_counts": counts, "metadata": meta, "replicate_summary": prepared.summary, "descriptive": True})
                st.session_state["load_notice"]="Normalized counts are ready. No new significance tests were calculated."
                from .session import open_results
                if navigate:open_results()
                else:st.success("Normalized counts are ready.")
            return
        st.subheader("Set up the statistical comparison")
        st.info("Check the provider quality report before testing: read quality, mapping, remaining ribosomal RNA, sequencing depth, and batches. A PCA picture alone cannot confirm sample quality or independent biological replication.")
        st.info("Choose the group of interest and its reference below. Positive changes mean more activity in the group of interest. Optional adjustments can account for known batch or cultivation differences, provided the design allows their effects to be separated.")
        test_factors = [c for c in factors if c in meta and meta[c].nunique() >= 2]
        if not test_factors:
            raise ValidationError("No comparison factor has two groups in the selected samples.")
        factor = st.selectbox("Factor to compare", test_factors, key="raw_test_factor")
        levels = sorted(meta[factor].dropna().astype(str).unique())
        c1, c2 = st.columns(2)
        numerator = c1.selectbox("Numerator (group of interest)", levels, index=1 if len(levels)>1 else 0, key="raw_num")
        denominator = c2.selectbox("Denominator (reference group)", levels, key="raw_den")
        covariates = st.multiselect("Optional adjustments: batch or cultivation_id for paired samples", [c for c in test_factors if c != factor], key="raw_covariates", help="Confounded factors cannot be separated. Repeated samples from one cultivation need a cultivation adjustment or a different model.")
        low_filter = st.checkbox("Filter very low-count genes before fitting", value=True, key="raw_low_filter")
        c1, c2 = st.columns(2)
        min_count = c1.number_input("Minimum reads per gene/sample", min_value=0, value=10, step=1, disabled=not low_filter, key="raw_min_count")
        min_samples = c2.number_input("At least this many samples meet the threshold", min_value=1, max_value=max(1,len(meta)), value=min(2,len(meta)), step=1, disabled=not low_filter, key="raw_min_samples")
        alpha = st.number_input("Adjusted p-value threshold for independent filtering", min_value=.001, max_value=.25, value=.05, step=.01, key="raw_fit_alpha")
        independent = st.checkbox("Independent filtering of low-information genes", value=True, key="raw_independent_filter")
        cooks = st.checkbox("Exclude extreme count outliers (Cook's filter)", value=True, key="raw_cooks_filter")
        ack = st.checkbox("I confirm biological/technical replicate labels are correct. Compared groups have independent cultivations, and repeated samples are identified and modeled.", key="raw_independence_ack")
        st.caption("P-values test zero expression effect. Plot fold-change cutoffs are later display filters. Fold changes are unshrunken.")
        if st.button("Fit differential expression", type="primary", disabled=not ack, key="raw_de_run"):
            with st.spinner("Fitting normalization, dispersions, and the selected contrast..."):
                analysis = run_differential(counts, meta, factor, numerator, denominator, covariates=covariates, min_count=int(min_count) if low_filter else 0, min_samples=int(min_samples) if low_filter else 1, alpha=float(alpha), normalization=normalization, independent_filter=independent, cooks_filter=cooks)
            _annotate(analysis.result, annotation)
            analysis.settings["replicate_layout"] = prepared.settings
            remember(analysis.result, sources, technical=False, extra={"settings": analysis.settings, "analysis_settings": analysis.settings, "size_factors": analysis.size_factors, "raw_counts": counts, "metadata": analysis.metadata, "replicate_summary": prepared.summary, "descriptive": False})
            st.session_state["load_notice"]="Your statistical comparison is ready."
            from .session import open_results
            if navigate:open_results()
            else:st.success("Comparison ready.")
    except (ValidationError, OSError, pd.errors.ParserError) as exc:
        st.error(str(exc))
        st.info("Correct the file or setting described above and try again. This unsuccessful attempt has not replaced your saved result.")

