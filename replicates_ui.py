"""Beginner controls for one or several libraries per sampled unit."""
import streamlit as st
from .replicates import prepare_replicates

MODES = {
    "No technical replicates (one library per biological sample)":"none",
    "Technical replicates (any number per biological sample)":"technical",
}


def replicate_controls(counts, metadata, *, local=False, dataset_key="upload"):
    st.subheader("How are your samples replicated?")
    st.write("A biological sample is one cultivation at one sampling time. It can have one library with no technical repeats, or any number of technical libraries. Different biological samples may have different numbers of libraries.")
    from .input_help import replicate_file_help
    with st.expander("Allowed file layouts and naming examples"):
        replicate_file_help()
    repeated = "biological_sample_id" in metadata and metadata.biological_sample_id.duplicated().any()
    default = 1 if local or repeated else None
    key = "replicate_layout_"+dataset_key
    if st.session_state.get(key) is not None and st.session_state[key] not in MODES:
        st.session_state[key] = None
    choice = st.radio("Technical replicate layout", list(MODES), index=default,
                      disabled=local, key=key,
                      help="Technical repeats measure the same sampled material. Independent cultivations are biological replicates, with or without technical repeats.")
    if choice is None:
        st.info("Choose whether any libraries repeat the same cultivation and sampling time before processing your counts.")
        st.stop()
    mode = MODES[choice]
    meta = metadata.copy()
    if mode == "technical":
        st.info("Give libraries from the same cultivation AND sampling time the same biological_sample_id. A sample with no technical repeats still gets its own ID. Counts will be summed within each ID before normalization; there is no required number of libraries.")
        if "biological_sample_id" not in meta:
            meta["biological_sample_id"] = ""
        columns = ["biological_sample_id"] + [c for c in ["condition","treatment","time","cultivation_id"] if c in meta]
        mapping = meta[columns].rename_axis("sample_id").reset_index()
        edited = st.data_editor(mapping, hide_index=True, num_rows="fixed",
            disabled=True if local else [c for c in mapping if c!="biological_sample_id"],
            key="replicate_mapping_"+dataset_key, width="stretch",alt='Technical-library assignments and sample counts before normalization.')
        meta["biological_sample_id"] = edited.set_index("sample_id")["biological_sample_id"].reindex(meta.index)
    elif mode == "none":
        st.caption("Each count-table column stays as one biological sample. No columns are combined. If biological_sample_id is absent, the library sample_id is used; no grouping is guessed from filename suffixes.")
    prepared = prepare_replicates(counts, meta, mode)
    for message in prepared.warnings:
        st.warning(message)
    st.markdown("**Library grouping before analysis**")
    summary = prepared.summary.rename_axis("biological_sample_id").reset_index()
    st.dataframe(summary, hide_index=True, width="stretch",alt='Technical-library assignments and sample counts before normalization.')
    sizes = prepared.summary.libraries_per_sample
    st.success(f"{counts.shape[1]} input libraries become {prepared.counts.shape[1]} sampled biological units. Libraries per unit: {int(sizes.min())} to {int(sizes.max())}.")
    if sizes.nunique()>1:
        st.caption("Unequal library counts across samples are supported. A single library is kept as-is; groups with several libraries are summed at the raw-count stage.")
    st.caption("One library per biological sample is valid. Technical libraries never increase the number of independent cultivations. Different sampling times from the same cultivation remain related.")
    return prepared
