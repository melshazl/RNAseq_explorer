from pathlib import Path
from types import SimpleNamespace
import pandas as pd
from streamlit.testing.v1 import AppTest
from rnaseq.reference_ui import mapping_status
ROOT=Path(__file__).resolve().parents[1]

def test_mapping_status_distinguishes_reference_availability_and_actual_id_coverage():
    ref=SimpleNamespace(mapping=pd.DataFrame({'gene_id':['a','b'],'gene':['abc',None]}))
    good,message=mapping_status(ref)
    assert good and 'Actual matching' in message
    assert mapping_status(ref,['a'])[0]
    assert not mapping_status(ref,['a','b'])[0]
    assert not mapping_status(ref,['unmatched'])[0]
    assert not mapping_status(None)[0]
    assert mapping_status(None,['x'],pd.DataFrame({'gene_id':['x'],'gene':['xyz']}))[0]

def test_examples_follow_the_two_supported_file_choices():
    code='import streamlit as st\nfrom rnaseq.input_help import input_preview\nkind=st.radio("kind",["An analysis table including log2FoldChange and padj","Whole read counts for each library (for example 12, 87, 430)"])\ninput_preview(kind)'
    a=AppTest.from_string(code).run()
    assert not a.exception
    df=a.dataframe[0].value
    assert {'ID','log2FoldChange','padj','R2_S2_1'}.issubset(df.columns)
    assert 'gene' not in df
    a.radio[0].set_value('Whole read counts for each library (for example 12, 87, 430)').run()
    assert not a.exception and len(a.dataframe)==1
    assert 'log2FoldChange' not in a.dataframe[0].value
    assert 'gene_id' in a.dataframe[0].value


def test_mapping_ui_marks_upload_optional_and_missing_names_red():
    code='import streamlit as st\nfrom rnaseq.reference_ui import annotation_controls\nannotation_controls()'
    a=AppTest.from_string(code).run()
    assert not a.exception
    assert any('optional' in x.value.lower() for x in a.subheader)
    assert any(':red[' in x.value and 'Reference unavailable' in x.value for x in a.markdown)
    assert any('gene_id,gene,product' in x.value for x in a.code)
