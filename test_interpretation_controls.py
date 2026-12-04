"""Interpretation safeguards and displayed ranges do not alter measurements."""
from pathlib import Path
import json
import numpy as np,pandas as pd,pytest
from pandas.testing import assert_frame_equal
from streamlit.testing.v1 import AppTest
from rnaseq.data import load_results,ValidationError
from rnaseq.axes import parse_limits,apply_limits
from rnaseq.import_checks import imported_design_check,measurement_summary
from rnaseq.grid import comparison_panel,build_grid
from rnaseq.figure_export import ExportStyle,format_figure
ROOT=Path(__file__).resolve().parents[1]


def result(n=8):
    values=np.arange(1,n+1,dtype=float)
    d=pd.DataFrame({'ID':['gene'+str(i) for i in range(n)],'gene':['name'+str(i) for i in range(n)],'baseMean':110*values,'log2FoldChange':np.where(np.arange(n)%2,1,-1)*np.linspace(.6,4,n),'pvalue':.001,'padj':.01,'GFP-Batch-1':100*values,'GFP-Batch-2':200*values,'GFP-Batch-3':300*values,'batch':200*values,'GFP-low-1':10*values,'GFP-low-2':20*values,'GFP-low-3':30*values,'low':20*values})
    return load_results(d.to_csv(sep='\t',index=False).encode(),'DiffGene_results_batch_vs_low.tsv')


def test_library_blocks_and_means_stay_separate_and_values_are_unchanged():
    r=result();assert len(r.normalized_counts.columns)==6
    assert list(r.group_means)==['batch','low']
    assert r.sample_metadata.group.tolist()==['batch']*3+['low']*3
    assert all(r.sample_metadata.attrs['group_mean_checks'].values())
    np.testing.assert_allclose(r.data.baseMean,r.normalized_counts.mean(axis=1))
    assert 'batch' not in r.normalized_counts and 'low' not in r.normalized_counts
    renamed=load_results(r.data.drop(columns=['gene_id']).to_csv(index=False).encode(),'any_name.csv')
    assert list(renamed.normalized_counts)==list(r.normalized_counts)
    assert list(renamed.group_means)==['batch','low']
    bad=r.data.drop(columns=['gene_id']).copy();bad['batch']=pd.to_numeric(bad['batch'])+12345
    changed=load_results(bad.to_csv(index=False).encode(),'DiffGene_results_batch_vs_low.csv')
    assert not any(c.startswith('GFP-Batch') for c in changed.normalized_counts)


def test_high_adjusted_values_are_not_replaced_or_called_unchanged():
    r=result();r.data['padj']=[.99]*7+[np.nan];before=r.data.copy()
    summary=measurement_summary(r)
    assert summary['padj_below_005']==0 and summary['padj_above_095']==7 and summary['missing_padj']==1
    assert_frame_equal(r.data,before)


def test_recorded_technical_repeats_raise_biological_error_and_explicit_bad_design_rejects():
    r=result();meta=r.sample_metadata.copy();meta['biological_sample_id']=['A_T1']*3+['B_T1']*3;meta['cultivation_id']=['A']*3+['B']*3;meta['time']='T1';r.sample_metadata=meta
    check=imported_design_check(r)
    assert check['status']=='insufficient_biological_replication' and check['errors']
    assert check['cultivations_per_group']=={'batch':1,'low':1}
    r.sample_metadata['group']=['Reference']*3+['Comparison']*3
    assert imported_design_check(r)['errors']
    r.sample_metadata['group']=['batch']*3+['low']*3
    r.sample_metadata['provider_test_unit']='library'
    with pytest.raises(ValidationError,match='independent rows'):imported_design_check(r)
    r.sample_metadata=r.sample_metadata.drop(columns='provider_test_unit');r.sample_metadata.iloc[1,r.sample_metadata.columns.get_loc('time')]='T2'
    with pytest.raises(ValidationError,match='conflict'):imported_design_check(r)


def test_unknown_design_is_not_guessed_from_library_names():
    assert imported_design_check(result())['status']=='not_verified'


def test_axis_limits_preserve_data_and_survive_grid_and_export():
    r=result();before=r.data.copy();p=comparison_panel(r,'one','A','Volcano',lfc=.5)
    limits=parse_limits({'x':['-3','3'],'y':['0','4']});apply_limits(p.figure,limits);p.settings['axis_limits']=limits
    individual,grid,_=build_grid([p],1,1000,450,True,fit_to_page=True)
    assert list(grid.layout.xaxis.range)==[-3,3] and list(grid.layout.yaxis.range)==[0,4]
    assert grid.layout.meta['axis_limits']==limits
    exported,_=format_figure(grid,ExportStyle(axis_mode='custom',x_min=-3,x_max=3,y_min=0,y_max=4))
    assert list(exported.layout.yaxis.range)==[0,4]
    assert_frame_equal(r.data,before)
    apply_limits(p.figure,{'y':[None,2]});assert p.figure.layout.yaxis.autorange=='min'
    p.figure.update_xaxes(type='log');apply_limits(p.figure,{'x':[10,1000]});assert list(p.figure.layout.xaxis.range)==[1,3]
    with pytest.raises(ValidationError,match='greater than zero'):apply_limits(p.figure,{'x':[0,100]})
    for fields in [{'y':['10','2']},{'y':['NaN','10']},{'x':['0,5','2']}]:
        with pytest.raises(ValidationError):parse_limits(fields)


def test_all_sixty_top_bars_are_labelled_and_grid_y_axis_stays_hidden():
    p=comparison_panel(result(80),'one','A','Top genes',lfc=.5,n=60)
    assert len(p.figure.data[0].text)==60
    assert set(p.figure.data[0].text)==set(p.data.gene)
    individual,grid,dims=build_grid([p],1,1100,450,fit_to_page=True)
    assert grid.layout.yaxis.visible is False and grid.layout.yaxis.showticklabels is False
    assert len(grid.data[0].text)==60 and grid.data[0].textposition=='outside'
    assert dims['panel_height']>=60*18
    styled,_=format_figure(grid,ExportStyle(annotation_pt=11))
    assert styled.data[0].textfont.size==pytest.approx(11*96/72)


def test_main_axis_form_applies_resets_and_export_uses_displayed_limits():
    a=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run();r=result()
    a.session_state['result']=r;a.session_state['comparisons']=[r]
    a.switch_page('app_pages/results.py').run()
    next(x for x in a.text_input if x.label=='Y maximum').set_value('6')
    next(x for x in a.button if x.label=='Apply axis limits').click().run()
    spec=json.loads(a.session_state.visible_plot_json);assert spec['layout']['yaxis']['range']==[None,6.0]
    a.button(key='open_export_editor').click().run();assert not a.exception
    assert a.session_state.export_editor_preview['style'].y_max==6
    a.switch_page('app_pages/results.py').run()
    next(x for x in a.button if x.label=='Use automatic ranges').click().run();assert not a.exception
    assert a.session_state.axis_limits_by_plot.get('Volcano',{})=={}
    a.switch_page('app_pages/load.py').run()
    assert not any('without a header' in x.label or 'original statistical tests' in x.label for x in a.checkbox)
    assert len(a.radio(key='file_kind').options)==2
