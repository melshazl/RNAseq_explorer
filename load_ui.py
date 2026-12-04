from pathlib import Path
import streamlit as st
from rnaseq.data import load_results
from rnaseq.session import remember,file_hash,open_results,request_results
from rnaseq.reference_ui import annotation_controls,apply_annotation,mapping_feedback
from rnaseq.upload_formats import load_sample_sheet,align_sheet
ROOT=Path(__file__).resolve().parents[1]

def load_page():
    st.title("Load & compare")
    st.write("This app follows the table formats supplied by Microsynth. Files from any provider work when they have the same required columns. Only your uploads are analysed; the download examples are synthetic practice data.")
    with st.expander("Step-by-step file guide and examples"):
        from rnaseq.workflow_guide import workflow_guide
        workflow_guide()
    st.subheader("1. Describe your files and samples")
    for key, retired in {"planned_replicates": {"Not sure yet"}, "planned_cultures": {"Not sure"}, "file_kind": {"I am not sure", "Sample activity values (already normalized; no p-values)"}}.items():
        if st.session_state.get(key) in retired:
            st.session_state[key] = None
    st.number_input("How many culture/time samples do you have? Count one culture collected at one time as one sample.",min_value=1,value=6,persist_state="session",key="planned_samples")
    st.selectbox("How many sequencing libraries were made from each sample?",["One library per sample","The same number of technical repeats for every sample","Different numbers of technical repeats"],persist_state="session",key="planned_replicates")
    st.caption("Keep every raw-count library in its own column: one combined table or several files are both allowed. For one headerless .counts file per library, its filename stem is the library ID. Match these IDs in the sample list; see the rules below.")
    from rnaseq.input_help import replicate_file_help,input_preview
    with st.expander("Where do repeats go? File and column rules"):
        replicate_file_help()
    if st.session_state.planned_replicates=="The same number of technical repeats for every sample":
        st.number_input("Libraries per culture/time sample",min_value=2,value=3,persist_state="session",key="planned_libraries")
    st.radio("Are these separate cultivations, or repeated measurements of the same cultivation?",["Separate cultivations","Repeated times from the same cultivations"],persist_state="session",key="planned_cultures")
    kind=st.radio("What columns are in the files you received?",["Whole read counts for each library (for example 12, 87, 430)","An analysis table including log2FoldChange and padj"],persist_state="session",key="file_kind")
    st.caption("Read counts tell us how many RNA reads were assigned to each gene. An analysis table already contains a tested comparison. Open a file in Excel to check the column headings; do not change the values.")
    if kind is not None:
        input_preview(kind)
    if any(st.session_state.get(key) is None for key in ("planned_replicates", "planned_cultures", "file_kind")):
        st.info("Choose the library arrangement, cultivation arrangement and file contents above before uploading. The example headers help you identify the right file.")
        return
    annotation_controls()
    st.subheader("2. Upload the matching files")
    st.caption("After selecting files, use Add more files for another table, Replace file for a single-file input, or the cross beside a filename to remove it.")
    if kind.startswith("Whole"):
        from rnaseq.raw_ui import raw_input
        raw_input(navigate=True)
        if st.session_state.get("result") is not None:st.button("View results",key="open_raw_results",on_click=request_results)
    else:
        c1,c2=st.columns(2)
        files=c1.file_uploader("Analysis tables: upload one version of each comparison",type=["csv","tsv","txt"],accept_multiple_files=True,key="result_uploads")
        example="DiffGene_results_example.tsv"
        c1.download_button("Example of this table format",(ROOT/"examples"/example).read_bytes(),example,"text/tab-separated-values")
        st.caption("The ID column can contain locus IDs or already supplied gene names such as dnaK. A separate gene, gene_name or gene_symbol column is also supported. Complete named tables keep their names and skip automatic name assignment. For sample plots, include normalized values in sample_<library name> columns (or Microsynth R2_S2_1-style columns). Sample-list IDs must match these column names exactly. Include baseMean for an MA plot.")
        meta=c2.file_uploader("Optional sample list for sample and time plots",type=["csv","tsv","txt"],key="result_metadata")
        c2.download_button("Example sample list",(ROOT/"examples/samples_complete_example.csv").read_bytes(),"samples_complete_example.csv","text/csv")
        st.caption("Sample lists must start with column headings, including sample_id. To check independent cultivations, also include biological_sample_id and cultivation_id. A suffix such as -1 does not prove biological independence.")
        if files:st.caption("After adding, replacing or removing files, click Check and load my tables to apply the current selection to your plots.")
        actions=st.columns([1.45,1,3],gap="small")
        if actions[0].button("Check and load my tables",type="primary",key="load_existing",disabled=not files):
            try:
                results=[load_results(f.getvalue(),f.name) for f in files]
                contrasts=[r.comparison for r in results if r.comparison is not None]
                if len(contrasts)!=len(set(contrasts)):raise ValueError("You uploaded multiple versions of the same comparison. Choose one analysis version; do not mix annotated and unannotated copies or results from different runs.")
                for r in results:apply_annotation(r)
                if meta:
                    sheet=load_sample_sheet(meta,meta.name)
                    for r in results:
                        attrs=dict(r.sample_metadata.attrs)
                        r.sample_metadata=align_sheet(sheet,r.normalized_counts.columns,allow_extra=True)
                        r.sample_metadata.attrs.update(attrs)
                        r.sample_metadata.attrs["inferred_groups"]=False
                from .import_checks import imported_design_check
                for r in results:r.analysis_design_check=imported_design_check(r)
                technical=st.session_state.get("planned_replicates") in {"The same number of technical repeats for every sample","Different numbers of technical repeats"}
                remember(results[0],[{"name":f.name,"sha256":file_hash(f.getvalue())} for f in files],technical=technical,extra={"mode":"imported_results","design_checks":[getattr(r,"analysis_design_check",{}) for r in results],"annotations":[{"comparison":r.name,**getattr(r,"annotation_report",{})} for r in results]})
                st.session_state["comparisons"]=results
                st.session_state["extra_settings"]["annotations"]=[getattr(r,"annotation_report",{}) for r in results]
                st.session_state["load_notice"]="Your tables are loaded. Review file checks using Load & compare at any time."
                open_results()
            except ValueError as e:
                st.error(str(e))
                st.caption("These uploads were not loaded. Any existing results still refer to the previous successful upload.")
        if st.session_state.get("result") is not None:actions[1].button("View results",key="open_results",on_click=request_results)
    result=st.session_state.get("result")
    if result is not None:
        st.subheader("3. Check the files before exploring")
        loaded=st.session_state.get("comparisons") or [result]
        if st.session_state.get("annotation_table_selection",0)>=len(loaded):st.session_state["annotation_table_selection"]=0
        selected=st.selectbox("Check gene names for",range(len(loaded)),format_func=lambda i:loaded[i].name,key="annotation_table_selection")
        result=loaded[selected]
        mapping_feedback(result,key=selected)
        from .import_checks import measurement_help,imported_design_check
        measurement_help(result)
        check=getattr(result,"analysis_design_check",None) or imported_design_check(result)
        for error in check.get("errors",[]):st.error(error)
        if not check.get("errors"):st.info(check["note"])
        for message in result.warnings: st.write(message)
        if not result.sample_metadata.empty:
            st.write("Sample list: edit display names, group labels, or times here. Keep sample_id unchanged.")
            frame=result.sample_metadata.rename_axis("sample_id").reset_index()
            edited=st.data_editor(frame,disabled=["sample_id"],hide_index=True,key="load_sample_editor_"+result.name,alt='Gene values and sample labels from the selected uploaded table.')
            candidate=edited.set_index("sample_id")
            from dataclasses import replace
            try:
                check=imported_design_check(replace(result,sample_metadata=candidate))
                candidate.attrs.update(result.sample_metadata.attrs)
                result.sample_metadata=candidate;result.analysis_design_check=check
            except ValueError as error:st.error(str(error))
        st.dataframe(result.data.head(8),hide_index=True,alt='Gene values and sample labels from the selected uploaded table.')

