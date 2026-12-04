"""Rebuild each actual app figure from CSV, including categories and radial geometry."""
from io import BytesIO
import json,zipfile
from pathlib import Path
import numpy as np,pandas as pd,pytest
from pandas.testing import assert_frame_equal
from rnaseq.data import ResultTable
from rnaseq.selection_ui import SelectedFile
from rnaseq.plot_requirements import PLOTS
from rnaseq.explore import _standard_panel
from rnaseq.grid import build_grid,selection_bundle
from rnaseq.plot_data import figure_data,panel_data,selection_data,csv_bytes,restore_figure,restore_spec,_plain
from rnaseq.radial import summarize,radial_figure
from rnaseq.figure_export import export_zip,ExportStyle,format_figure


def fixture():
    matrix=pd.DataFrame([[10.,11.,100.,110.],[50.,45.,8.,9.],[5.,7.,20.,25.],[80.,100.,70.,60.]],index=['g1','g2','g3','g4'],columns=['a1','a2','b1','b2'])
    metadata=pd.DataFrame({'group':['A','A','B','B'],'time':['T1','T2','T1','T2']},index=matrix.columns)
    data=pd.DataFrame({'gene_id':matrix.index,'gene':['one','two','three','four'],'baseMean':[20.,40.,50.,10.],'log2FoldChange':[2.,-3.,.1,np.nan],'pvalue':[0.,.0001,.5,np.nan],'padj':[0.,.001,.8,np.nan]})
    return ResultTable(data,matrix,sample_metadata=metadata,name='input.tsv')


def panel(name,metric='padj',reverse=False):
    result=fixture();settings={'label_lfc':1.,'manual':['one'],'n':20,'color':'group','genes':['g1','g2'],'log':True,'zscore':True,'time':'time','by':'group','order':'T2,T1','auto_groups':True}
    style={'x':'','y':'','axes':{},'scale':'RdBu_r'}
    return _standard_panel(SelectedFile(0,result,'My display title',reverse),*PLOTS[name],settings,.05,.5,metric,{'Higher':'#2980B9','Lower':'#C0392B'},style)


def assert_roundtrip(fig,frame):
    # Read the real bytes, not an in-memory table; this exercises CSV quoting,
    # nulls, numeric precision, categorical labels and Plotly 6 binary arrays.
    loaded=pd.read_csv(BytesIO(csv_bytes(frame)),float_precision='round_trip')
    rebuilt=restore_figure(loaded)
    assert _plain(restore_spec(loaded))==_plain(json.loads(fig.to_json()))
    return loaded


@pytest.mark.parametrize('name',[name for name in PLOTS if name not in {'Radial gene functions','Results table'}])
def test_every_standard_plot_can_be_recreated_exactly_from_its_csv(name):
    p=panel(name);before=p.data.copy(deep=True)
    loaded=assert_roundtrip(p.figure,panel_data(p))
    assert loaded.record_type.eq('plot_value').any()
    assert loaded.record_type.eq('source_value').sum()==len(p.data)
    assert_frame_equal(p.data,before)
    if name=='PCA':
        assert {'color_group','PC1_explained_variance','PC2_explained_variance','group','time'}.issubset(p.data)
    if name=='Distribution':
        assert loaded.record_type.eq('box_summary').sum()==4
        assert loaded[loaded.record_type.eq('box_summary')]['sample_count'].eq(4).all()
    if name=='Time course':
        plotted=loaded[loaded.record_type.eq('plot_value')]
        assert plotted.series.str.contains(' samples').any()
        assert plotted.series.eq('one / A').any()
        assert list(p.figure.layout.xaxis.categoryarray)==['T2','T1']


def test_radial_csv_keeps_polygons_tracks_percentages_order_and_gene_membership():
    r=fixture();mapping=pd.DataFrame({'gene_id':['g1','g2','g3','absent'],'gene':['one','two','three','unknown'],'class':'Energy','subclass':['A','A','B','B']})
    summary,details=summarize([('Early',r.data),('Late',r.data)],mapping,.05,.5)
    fig=radial_figure(summary,ring_labels={'Early':'T1','Late':'T2'},descriptions={'Early':'post FB','Late':'later'})
    data=figure_data(fig,summary,kind='Radial',extra={'gene_membership':details},settings={'alpha':.05,'lfc':.5})
    loaded=assert_roundtrip(fig,data)
    assert loaded.record_type.eq('gene_membership').sum()==len(details)
    source=loaded[loaded.record_type.eq('source_value')]
    np.testing.assert_allclose(source.source_higher_percent,summary.higher_percent)
    assert json.loads(loaded.figure_settings_json.dropna().iloc[0])['meta']['radial_inspection_regions']


def test_zero_p_raw_evidence_reverse_and_custom_labels_stay_recoverable():
    p=panel('Volcano',metric='pvalue',reverse=True)
    p.figure.update_layout(title='Custom title');p.figure.data[0].name='Custom legend'
    data=assert_roundtrip(p.figure,panel_data(p))
    points=data[data.record_type.eq('plot_value')]
    assert points.y.max()==300
    source=data[data.record_type.eq('source_value')]
    assert source.source_log2FoldChange.iloc[0]==-2
    assert source.source_selected_evidence_type.eq('pvalue').all()
    assert source.source_padj.iloc[1]==.001


def test_grid_csv_recreates_all_panels_and_both_zip_paths_use_complete_data():
    panels=[panel('Volcano'),panel('MA')]
    panels,grid,dims=build_grid(panels,2)
    assert_roundtrip(grid,selection_data(panels,grid))
    bundle=selection_bundle(panels,grid,dims,fmt='html')
    with zipfile.ZipFile(BytesIO(bundle)) as z:
        names=[n for n in z.namelist() if n.endswith('_data.csv')]
        for p,name in zip(panels,names):
            loaded=pd.read_csv(BytesIO(z.read(name)));restore=restore_figure(loaded)
            assert _plain(json.loads(restore.to_json()))==_plain(json.loads(p.figure.to_json()))
    style=ExportStyle(format='html',title='Restyled title',x_min=-4,x_max=4,x_scale='linear',axis_mode='custom')
    output=export_zip([{'key':p.key,'label':p.label,'figure':p.figure,'data':p.data,'plot_settings':p.settings} for p in panels],style)
    with zipfile.ZipFile(BytesIO(output)) as z:
        names=[n for n in z.namelist() if n.endswith('_data.csv')]
        for p,name in zip(panels,names):
            exported=pd.read_csv(BytesIO(z.read(name)));expected,_=format_figure(p.figure,style)
            assert _plain(json.loads(restore_figure(exported).to_json()))==_plain(json.loads(expected.to_json()))


def test_unavailable_placeholder_is_still_a_reconstructible_csv():
    import plotly.graph_objects as go
    fig=go.Figure();fig.add_annotation(text='No available plot',x=.5,y=.5)
    assert_roundtrip(fig,figure_data(fig))


def test_top_gene_source_rows_match_drawn_bars_even_when_effect_sizes_tie():
    from rnaseq.grid import comparison_panel
    r=fixture();r.data['log2FoldChange']=[2.,-2.,2.,-2.];r.data['padj']=.01
    p=comparison_panel(r,'one','Tie test','Top genes',n=3)
    assert p.data.gene_id.tolist()==list(p.figure.data[0].y)
    assert len(p.data)==3 and p.data.padj.eq(.01).all()
    assert_roundtrip(p.figure,panel_data(p))
