"""One persistent sidebar upload shared by all radial comparisons."""
import streamlit as st
from .uploads import sidebar_upload
from .class_mapping import BL21_ACCESSION, bundled_bytes, effective_accession, read_class_table
from .data import ValidationError
from .session import file_hash

def class_mapping_controls():
    accession = effective_accession(st.session_state.get("reference", ""), st.session_state.get("reference_info"))
    st.caption("Built-in classes: *E. coli* BL21(DE3), AM946981.2 only. Other strains or organisms need a separate class table for radial plots. Other plots do not require classes.")
    uploaded = sidebar_upload("Optional gene-to-class table", type=["csv", "tsv", "txt"], key="class_mapping_upload", help="Replaces the built-in catalogue. Columns: accession, gene_id (or gene), class, subclass. class is the parent; subclass is the child.")
    st.session_state["class_mapping_override"] = None; st.session_state["class_mapping_error"] = None
    if uploaded is not None:
        content = uploaded.getvalue(); signature = (file_hash(content), accession)
        saved = st.session_state.get("class_mapping_parsed")
        try:
            if not saved or saved[0] != signature:
                saved = (signature, read_class_table(content, uploaded.name, accession)); st.session_state["class_mapping_parsed"] = saved
            table = saved[1]
            st.session_state["class_mapping_override"] = {"table": table, "source": uploaded.name, "sha256": signature[0], "accession": accession}
            st.success("\u2713 Custom classes selected: " + str(len(table[["class", "subclass"]].drop_duplicates())) + " subclasses.")
            st.caption("Format/reference checked. Biological correctness remains the responsibility of the table's source. Exact gene matches are checked in the radial view.")
        except (ValidationError, ValueError, UnicodeError) as error:
            st.session_state["class_mapping_error"] = str(error); st.error("\u2717 " + str(error))
            st.caption("Radial plotting is blocked until this upload is corrected or removed. The built-in catalogue will not silently replace it.")
    elif accession != BL21_ACCESSION: st.info("Upload a class table for this reference to use radial plots.")
    with st.expander("Class-table columns and examples"):
        st.caption("Choose one format. Stable gene IDs are preferred. With gene symbols, matches must be exact and unique. A gene may belong to several groups: use one row per membership. Parent and child names are your own labels.")
        st.code("accession,gene_id,class,subclass\nAM946981.2,B21_00014,Stress responses,Heat shock", language="text")
        st.code("accession,gene,class,subclass\nAM946981.2,dnaK,Stress responses,Heat shock", language="text")
        st.caption("Replace the accession and identifiers with those for your reference. This is separate from the optional ID-to-name table on Load & compare.")
        for filename, label in [("classes_template.csv", "Download ID-based class template"), ("classes_by_name_example.csv", "Download gene-name class example")]:
            st.download_button(label, bundled_bytes(filename), filename, "text/csv", on_click="ignore")
