from io import BytesIO
from pathlib import Path
from unittest.mock import patch
from streamlit.testing.v1 import AppTest
from rnaseq.reference import parse_genbank
from test_reference import genbank
ROOT=Path(__file__).resolve().parents[1]

def test_verified_accession_and_organism_are_displayed(monkeypatch):
    ref=parse_genbank(genbank(),"TEST123456.2", "NCBI nucleotide record")
    monkeypatch.setattr("rnaseq.reference_ui.cached_reference",lambda accession:ref)
    a=AppTest.from_string('import streamlit as st\nst.text_input("Accession",value="TEST123456.2",key="reference")\nfrom rnaseq.reference_ui import reference_controls\nreference_controls()').run()
    assert not a.exception
    assert any("Verified at NCBI" in x.value for x in a.success)
    assert any("Test organism strain X" in x.value for x in a.markdown)

def test_uploaded_genbank_verifies_offline():
    f=BytesIO(genbank());f.name="reference.gbk"
    with patch("streamlit.file_uploader",return_value=f):
        a=AppTest.from_string('import streamlit as st\nst.text_input("Accession",value="TEST123456.2",key="reference")\nfrom rnaseq.reference_ui import reference_controls\nreference_controls()').run()
    assert not a.exception
    assert any("uploaded GenBank record" in x.value for x in a.success)
    assert a.session_state.reference_info.organism=="Test organism strain X"

def test_id_only_analysis_upload_gets_names_and_preserves_statistics(monkeypatch):
    ref=parse_genbank(genbank(),"TEST123456.2","NCBI nucleotide record")
    monkeypatch.setattr("rnaseq.reference_ui.cached_reference",lambda accession:ref)
    f=BytesIO(b'ID,baseMean,log2FoldChange,pvalue,padj,sample_one,sample_two\nid1,10,2,0.001,0.01,10,20\nid2,20,-1,0.01,0.02,30,40\n');f.name="comparison.csv"
    def upload(*args,**kwargs):return [f] if kwargs.get("key")=="result_uploads" else None
    with patch("streamlit.file_uploader",side_effect=upload),patch("streamlit.delta_generator.DeltaGenerator.file_uploader",side_effect=upload):
        a=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45)
        a.session_state["reference"]="TEST123456.2"
        a.run();a.switch_page("app_pages/load.py").run()
        a.radio(key="file_kind").set_value("An analysis table including log2FoldChange and padj").run()
        a.button(key="load_existing").click().run()
    assert not a.exception
    r=a.session_state.result
    assert r.data.gene.iloc[0]=="abc"
    assert r.data.log2FoldChange.tolist()==[2.,-1.]
    assert r.data.padj.tolist()==[.01,.02]
    assert r.annotation_report["named_rows"]==1
