"""RNA-seq explorer entrypoint: shared reference settings and native page routing."""
import streamlit as st
from rnaseq.reference_ui import reference_controls
from rnaseq.class_mapping_ui import class_mapping_controls
from rnaseq.version import VERSION,prepare_view_state
prepare_view_state(st.session_state)
st.set_page_config(layout="wide")
st.markdown("""<style>
[data-testid="stNumberInput"]{max-width:190px}
[data-testid="stSelectbox"]{max-width:420px}
.st-key-cutoff_controls{max-width:960px}
.st-key-figure_customization,.st-key-radial_slice_controls{max-width:820px}
.st-key-radial_slice_controls [data-testid="stHorizontalBlock"]{flex-wrap:wrap;gap:.5rem}
.st-key-radial_slice_controls [data-testid="stColumn"]{min-width:95px}
.st-key-cutoff_controls [data-testid="stTextInput"]{max-width:170px}
[data-testid="stTextInput"]{max-width:580px}
[data-testid="stColorPicker"]{max-width:230px}
button {border-radius:9px!important}
/* Streamlit 1.67 reduces the upload action to an icon after a selection.
   Keep a visible text action on every uploader, including optional inputs. */
[data-testid="stFileUploader"] button[aria-label="Add files"] {
    width:auto!important; height:auto!important; min-height:38px;
    min-width:130px; flex-shrink:0; padding:8px 12px!important;
    border:1px solid #147D78!important; color:#147D78;
}
[data-testid="stFileUploader"] button[aria-label="Add files"] > * {display:none}
[data-testid="stFileUploader"] button[aria-label="Add files"]::after {
    content:"Replace file"; font-size:14px; line-height:20px; white-space:nowrap;
}
[data-testid="stFileUploader"]:has(input[multiple]) button[aria-label="Add files"]::after {
    content:"Add more files";
}
</style>""",unsafe_allow_html=True)

pages = [
    st.Page("app_pages/start.py", title="Start here", icon=":material/home:", default=True),
    st.Page("app_pages/load.py", title="Load & compare", icon=":material/upload_file:", url_path="load"),
    st.Page("app_pages/results.py", title="Explore results", icon=":material/analytics:", url_path="results"),
    st.Page("app_pages/processing.py", title="How processing works", icon=":material/menu_book:", url_path="processing"),
]
current = st.navigation(pages, position="top")
if st.session_state.pop("pending_results_navigation", False):
    st.switch_page(pages[2])
with st.sidebar:
    st.markdown("## RNA-seq explorer")
    st.caption("Reference and gene classes")
    st.text_input("Reference accession used by your provider", value="AM946981.2", persist_state="session", key="reference", help="Use the reference that was used to assign reads. Changing it does not realign reads or transfer classes.")
    reference_controls()
    class_mapping_controls()
    st.caption(f"Release {VERSION} | 4 December 2026")
current.run()
