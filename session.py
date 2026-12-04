from datetime import datetime, timezone
import hashlib
import streamlit as st

def file_hash(content):
    return hashlib.sha256(content).hexdigest()

def csv_bytes(frame, index=False):
    return frame.to_csv(index=index).encode("utf-8-sig")

def remember(result, sources, *, technical=False, extra=None):
    st.session_state["computed_views"] = {}
    from .class_mapping import effective_accession
    st.session_state["dataset_reference"] = effective_accession(st.session_state.get("reference", ""), st.session_state.get("reference_info"))
    st.session_state["result"] = result
    st.session_state["sources"] = sources
    st.session_state["technical"] = technical
    st.session_state["extra_settings"] = extra or {}
    if hasattr(result,"annotation_report"):st.session_state["extra_settings"]["annotation"]=result.annotation_report
    if hasattr(result,"annotation_mapping"):st.session_state["extra_settings"]["annotation_mapping"]=result.annotation_mapping
    for key in ["image_export", "display_data", "thresholds", "display_contrast", "current_figure", "display_counts", "display_metadata", "comparisons", "figure_export", "grid_selection_export", "grid_single_export", "grid_layout", "grid_panel_keys", "visual_file_signature", "visual_file_settings", "visual_file_order", "visible_plot_json", "visible_plot_titles", "radial_figure_json"]:
        st.session_state.pop(key, None)
    st.session_state["loaded_at"] = datetime.now(timezone.utc).isoformat()


def open_results():
    st.switch_page('app_pages/results.py')


def request_results():
    """Callback defers switching until native pages have been registered."""
    st.session_state["pending_results_navigation"] = True
