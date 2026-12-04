from io import BytesIO
from pathlib import Path
from unittest.mock import patch
import pandas as pd
import pytest
from streamlit.testing.v1 import AppTest
from rnaseq.class_mapping import read_class_table,resolve_class_table,resolve_for_results
from rnaseq.data import ValidationError,load_results
from rnaseq.radial import summarize
ROOT=Path(__file__).resolve().parents[1]

def table(text,accession="OTHER.1"):
    return read_class_table(text.encode(),"classes.csv",accession)

def test_exact_symbols_resolve_and_ambiguous_names_are_reported():
    m=table("accession,gene,class,subclass\nOTHER.1,known,Energy,ATP\nOTHER.1,ambiguous,Energy,ATP\nOTHER.1,missing,Stress,Heat")
    names=pd.DataFrame({"gene_id":["id1","id2","id3"],"gene":["known","ambiguous","ambiguous"]})
    resolved,issues=resolve_class_table(m,"OTHER.1",names)
    assert resolved.gene_id.tolist()==["id1"]
    assert set(issues.gene)=={"ambiguous","missing"}
    assert "multiple" in issues.loc[issues.gene.eq("ambiguous"),"reason"].iloc[0]

@pytest.mark.parametrize("text,reason",[
 ("accession,gene,class,subclass\nWRONG.1,x,Energy,ATP","does not match"),
 ("accession,gene,class,subclass\nOTHER.1,,Energy,ATP","Fill every gene"),
 ("gene,class,subclass\nx,Energy,ATP","needs accession"),
 ("accession,gene_id,class,subclass\nOTHER.1,id1,Energy,","Fill every subclass"),
])
def test_invalid_custom_mapping_rejected(text,reason):
    with pytest.raises(ValidationError,match=reason): table(text)

def test_id_memberships_override_symbols_preserve_overlap_and_recalculate_fractions():
    m=table("accession,gene_id,gene,parent_class,child_class\nOTHER.1,id1,wrong,Energy,ATP\nOTHER.1,id1,wrong,Energy,ATP\nOTHER.1,id1,wrong,Stress,Heat\nOTHER.1,id2,other,Energy,ATP")
    resolved,issues=resolve_class_table(m,"OTHER.1",pd.DataFrame(columns=["gene_id","gene"]))
    assert len(resolved)==3 and issues.empty
    values=pd.DataFrame({"gene_id":["id1","id2"],"log2FoldChange":[1.,0.],"padj":[.01,.5]})
    output,_=summarize([("early",values)],resolved,.05,.5)
    assert output.set_index("subclass").higher_percent.to_dict()=={"ATP":50.,"Heat":100.}

def test_sidebar_override_controls_radial_and_wrong_reference_never_falls_back():
    result=load_results(ROOT/"examples/results.csv")
    identifier=result.data.gene_id.iloc[0]
    upload=BytesIO(f"accession,gene_id,class,subclass\nAM946981.2,{identifier},My class,My child".encode());upload.name="my_classes.csv"
    def uploader(*args,**kwargs): return upload if kwargs.get("key")=="class_mapping_upload" else None
    with patch("streamlit.file_uploader",side_effect=uploader):
        a=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45).run()
        a.session_state["result"]=result;a.session_state["comparisons"]=[result]
        a.switch_page("app_pages/results.py").run()
        a.selectbox(key="selected_plot").set_value("Radial gene functions").run()
        assert not a.exception
        assert a.session_state.radial_selected_terms==[("My class","My child")]
        assert a.session_state.radial_settings["class_source"]=="Uploaded class table"
        assert a.session_state.active_class_mapping.gene_id.tolist()==[identifier]
        # Same widget, changed bytes: the old parsed/resolved cache must be invalidated.
        upload.seek(0);upload.truncate();upload.write(f"accession,gene_id,class,subclass\nWRONG.1,{identifier},Other,Other".encode())
        a.run()
        assert not a.exception
        assert a.session_state.class_mapping_override is None
        assert a.session_state.class_mapping_error
        assert any("Correct or remove" in x.value for x in a.error)
        assert not a.get("plotly_chart")

def test_reference_failure_is_not_retried_on_navigation():
    calls=[]
    def offline(accession):
        calls.append(accession);raise ValidationError("Offline")
    with patch("rnaseq.reference_ui.cached_reference",offline):
        a=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45).run()
        a.switch_page("app_pages/load.py").run()
        a.switch_page("app_pages/processing.py").run()
        assert len(calls)==1
        a.button(key="retry_reference").click().run()
        assert len(calls)==2
        assert not a.exception

def test_native_navigation_and_full_methods_include_all_catalogue_sources():
    a=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45).run()
    a.switch_page("app_pages/processing.py").run()
    assert not a.exception
    text=" ".join(x.value for x in a.markdown)
    refs=pd.read_csv(ROOT/"examples/radial_literature_sources.csv")
    assert all(str(code) in text for code in refs.source_id)
    assert "no independent gene-by-gene biological review" in text.lower()
    assert "accession, gene, class, subclass" in text
    assert any(getattr(x,"key",None)=="class_mapping_upload" for x in a.get("file_uploader"))


def test_automatic_navigation_keeps_uploaded_reference_and_classes():
    from test_reference import genbank
    def upload_bytes(content,name):
        value=BytesIO(content);value.name=name;return value
    reference=upload_bytes(genbank(),"reference.gbk")
    classes=upload_bytes(b'accession,gene,class,subclass\nTEST123456.2,abc,Custom parent,Custom child\n',"classes.csv")
    result=upload_bytes(b'ID,baseMean,log2FoldChange,padj\nid1,10,2,0.01\nid2,20,-1,0.02\n',"comparison.csv")
    phase={"lose_widget_values":False}
    def uploader(*args,**kwargs):
        key=kwargs.get("key")
        if key=="result_uploads":return [result]
        if phase["lose_widget_values"]:return None
        return {"reference_genbank":reference,"class_mapping_upload":classes}.get(key)
    with patch("streamlit.file_uploader",side_effect=uploader),patch("streamlit.delta_generator.DeltaGenerator.file_uploader",side_effect=uploader):
        a=AppTest.from_file(str(ROOT/"app.py"),default_timeout=45)
        a.session_state["reference"]="TEST123456.2";a.run()
        a.switch_page("app_pages/load.py").run()
        a.radio(key="file_kind").set_value("An analysis table including log2FoldChange and padj").run()
        phase["lose_widget_values"]=True
        a.button(key="load_existing").click().run()
        assert not a.exception
        assert a.title[0].value=="Explore results"
        assert a.session_state.reference_info.accession=="TEST123456.2"
        assert a.session_state.class_mapping_override["source"]=="classes.csv"
        assert a.session_state.result.data.gene.iloc[0]=="abc"

