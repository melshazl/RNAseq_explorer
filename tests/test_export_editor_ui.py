from pathlib import Path
from unittest.mock import patch
from streamlit.testing.v1 import AppTest
from rnaseq.data import load_results,ValidationError
ROOT=Path(__file__).resolve().parents[1]

def loaded():
    a=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
    r=load_results(ROOT/'examples/results.csv');r.data.loc[0,'padj']=0
    a.session_state['result']=r;a.session_state['comparisons']=[r]
    return a.switch_page('app_pages/results.py').run()

def test_export_dialog_previews_updates_and_keeps_source_view_unchanged():
    a=loaded();original=a.session_state.visible_plot_json
    a.button(key='open_export_editor').click().run()
    assert not a.exception,[e.message for e in a.exception]
    assert a.session_state.export_editor_preview['artifact'].content.startswith(b'\x89PNG')
    assert a.session_state.visible_plot_json==original
    assert any(x.label=='Download this preview' for x in a.get('download_button'))
    assert not any('settings' in x.label.lower() for x in a.get('download_button'))

def test_export_dialog_applies_form_settings():
    code="""import streamlit as st
from rnaseq.data import load_results
from rnaseq.plots import volcano
from rnaseq.export_ui import figure_export_dialog
r=load_results('examples/results.csv');r.data.loc[0,'padj']=0
figure_export_dialog([{'key':'one','label':'Test figure','figure':volcano(r.data),'data':r.data}],'test-export',{})
"""
    a=AppTest.from_string(code,default_timeout=45).run()
    assert not a.exception
    mode=next(x for x in a.selectbox if x.label=='How much of the plot should be shown?');mode.set_value('Set limits myself')
    field=next(x for x in a.text_input if x.label=='Y maximum');field.set_value('10')
    button=next(x for x in a.button if x.label=='Update preview');button.click().run()
    assert not a.exception,[e.message for e in a.exception]
    assert not a.error,[e.value for e in a.error]
    artifact=a.session_state.export_editor_preview['artifact']
    assert any('points outside' in note for note in artifact.notes)
    assert a.session_state.export_editor_applied['style'].y_max==10
    assert any(x.label=='Download this preview' for x in a.get('download_button'))
    assert not any('settings' in x.label.lower() for x in a.get('download_button'))
    # Large standalone Plotly HTML exceeds Chrome's data-URL navigation limit.
    next(x for x in a.selectbox if x.label=='File type').set_value('HTML')
    next(x for x in a.button if x.label=='Update preview').click().run()
    assert not a.exception
    artifact=a.session_state.export_editor_preview['artifact']
    assert a.get('iframe')[0].proto.srcdoc==artifact.content.decode('utf-8')

def test_slice_dialog_stages_changes_until_apply():
    a=loaded();r=a.session_state.result
    import pandas as pd
    cat=pd.read_csv(ROOT/'examples/bl21_literature_classes.csv').drop_duplicates('gene_id')
    r.data['gene_id']=cat.gene_id.iloc[:len(r.data)].to_list()
    a.session_state['reference']='AM946981.2'
    a.selectbox(key='selected_plot').set_value('Radial gene functions').run()
    before=a.session_state.radial_figure_json
    a.button(key='radial_open_slices').click().run()
    assert not a.exception
    assert a.number_input(key='radial_edit_limit').max==16
    assert a.session_state.radial_figure_json==before
    assert a.button(key='radial_apply_slices')
    assert a.button(key='radial_cancel_slices')


def test_bulk_editor_legend_controls_are_available_and_applied():
    code="""from rnaseq.data import load_results
from rnaseq.plots import volcano
from rnaseq.export_ui import figure_export_dialog
r=load_results('examples/results.csv')
figure_export_dialog([{'key':str(i),'label':'Panel '+str(i),'figure':volcano(r.data),'data':r.data} for i in range(2)],'legend-test',{})
"""
    a=AppTest.from_string(code,default_timeout=45).run()
    next(x for x in a.selectbox if x.label=='What would you like to download?').set_value('all_individual').run()
    assert not a.exception
    next(x for x in a.checkbox if x.label=='Show legend (color key)').set_value(False)
    next(x for x in a.selectbox if x.label=='Legend position').set_value('custom')
    next(x for x in a.number_input if x.label=='Horizontal position (%)').set_value(25.)
    next(x for x in a.text_input if x.label=='Legend heading (optional)').set_value('Response')
    next(x for x in a.button if x.label=='Update preview').click().run()
    assert not a.exception and not a.error
    style=a.session_state.export_editor_applied['style']
    assert style.legend is False and style.legend_x==.25 and style.legend_title=='Response'


def test_radial_export_keeps_original_inner_key_without_extra_legend_controls():
    code="""import pandas as pd
from rnaseq.radial import summarize,radial_figure
from rnaseq.export_ui import figure_export_dialog
m=pd.DataFrame({'gene_id':['a'],'class':['Energy'],'subclass':['ATP']})
v=pd.DataFrame({'gene_id':['a'],'log2FoldChange':[2.],'padj':[.01]})
summary,_=summarize([('T1',v)],m,.05,.5)
figure_export_dialog([{'key':'radial','label':'Radial','figure':radial_figure(summary),'data':summary}],'radial-inner-key',{})
"""
    a=AppTest.from_string(code,default_timeout=45).run()
    assert not a.exception and not a.error
    assert not any(x.label=='Legend position' for x in a.selectbox)
    assert any('original color key inside the circle' in x.value for x in a.info)
    assert a.session_state.export_editor_preview['artifact'].content.startswith(b'\x89PNG')
