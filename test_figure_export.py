from dataclasses import replace
import io,json,zipfile,hashlib
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from PIL import Image
import pytest
from rnaseq.figure_export import ExportStyle,format_figure,render_artifact,export_zip,numeric
from rnaseq.plots import volcano
from rnaseq.radial import radial_figure,summarize


def example():
    frame=pd.DataFrame({'gene_id':['a','b','c','d'],'gene':['A','B','C','D'],'baseMean':[100.]*4,'log2FoldChange':[-2.,0.,1.,3.],'padj':[.01,.5,.001,0.]})
    return volcano(frame,.05,.5)


def test_formatting_preserves_data_and_source_with_physical_fonts():
    source=example();before=source.to_json()
    style=ExportStyle(width_cm=18,height_cm=12,title='My title',axis_mode='custom',x_min=-4,x_max=4,y_min=0,y_max=10)
    fig,notes=format_figure(source,style)
    assert source.to_json()==before
    assert fig.layout.width==round(18/2.54*96)
    assert fig.layout.title.text=='My title'
    assert fig.layout.font.size==12
    assert list(fig.layout.yaxis.range)==[0.,10.]
    assert any('points outside' in note for note in notes)
    assert any(a.name=='export_crop_note' for a in fig.layout.annotations)
    for old,new in zip(source.data,fig.data):
        np.testing.assert_equal(numeric(old.x),numeric(new.x));np.testing.assert_equal(numeric(old.y),numeric(new.y))


def test_focus_view_avoids_zero_p_cap_and_reports_clipping():
    source=example();fig,notes=format_figure(source,ExportStyle(axis_mode='focus',focus_percent=99))
    assert fig.layout.yaxis.range[1]<10
    assert any('p-value 0' in n for n in notes)
    assert any('points outside' in n for n in notes)


@pytest.mark.parametrize('style',[ExportStyle(axis_mode='custom',x_min=4,x_max=-4,y_min=0,y_max=10),ExportStyle(axis_mode='custom',x_min=-4,x_max=4,y_min=0,y_max=10,y_scale='log')])
def test_invalid_ranges_give_guidance(style):
    with pytest.raises(ValueError):format_figure(example(),style)


def test_png_dimensions_dpi_and_exact_preview_reuse_in_zip():
    style=ExportStyle(width_cm=10,height_cm=8,dpi=150)
    source=example();artifact=render_artifact(source,style)
    with Image.open(io.BytesIO(artifact.content)) as im:
        assert im.size==(artifact.width,artifact.height)
        assert abs(im.info['dpi'][0]-150)<.1
        assert abs(im.width-10/2.54*150)<2
    zipped=export_zip([{'key':'one','label':'Test','figure':source,'data':pd.DataFrame({'id':[1]})}],style,'one',artifact)
    with zipfile.ZipFile(io.BytesIO(zipped)) as z:
        assert z.read('01_Test.png')==artifact.content
        record=json.loads(z.read('export_settings.json'))
        assert record['figures'][0]['sha256']==hashlib.sha256(artifact.content).hexdigest()


@pytest.mark.parametrize('fmt',['svg','jpeg','tiff','html'])
def test_supported_file_types_render_with_matching_metadata(fmt):
    artifact=render_artifact(example(),ExportStyle(width_cm=8,height_cm=7,dpi=96,format=fmt))
    if fmt in ['jpeg','tiff']:
        with Image.open(io.BytesIO(artifact.content)) as im:assert im.size==(artifact.width,artifact.height)
    elif fmt=='svg':assert b'<svg' in artifact.content and b'viewBox' in artifact.content
    else:assert b'plotly' in artifact.content and b'<html>' in artifact.content


def test_resolution_does_not_change_typography_or_figure_layout():
    source=example();style=ExportStyle()
    low,_=format_figure(source,style);high,_=format_figure(source,replace(style,dpi=600))
    assert low.to_json()==high.to_json()


def test_radial_geometry_is_preserved_in_export():
    mapping=pd.DataFrame({'gene_id':['a'],'class':['Energy'],'subclass':['ATP']})
    values=pd.DataFrame({'gene_id':['a'],'log2FoldChange':[2.],'padj':[.01]})
    summary,_=summarize([('T1',values)],mapping,.05,.5)
    source=radial_figure(summary);fig,notes=format_figure(source,ExportStyle(width_cm=16,height_cm=16))
    assert list(fig.layout.xaxis.range)==list(source.layout.xaxis.range)
    assert list(fig.layout.yaxis.range)==list(source.layout.yaxis.range)
    assert len(fig.layout.shapes)==len(source.layout.shapes)
    assert fig.layout.yaxis.scaleanchor=='x'
    assert not notes


def test_raster_size_guard_runs_before_rendering():
    with pytest.raises(ValueError,match='64 million'):
        render_artifact(example(),ExportStyle(width_cm=100,height_cm=100,dpi=1200))


def test_radial_labels_scale_with_the_drawable_diagram():
    m=pd.DataFrame({'gene_id':['a'],'class':['Energy'],'subclass':['ATP']})
    values=pd.DataFrame({'gene_id':['a'],'log2FoldChange':[2.],'padj':[.01]})
    summary,_=summarize([('T1',values)],m,.05,.5)
    source=radial_figure(summary)
    small,_=format_figure(source,ExportStyle(width_cm=14,height_cm=14))
    large,_=format_figure(source,ExportStyle(width_cm=28,height_cm=28))
    a=next(x for x in small.layout.annotations if x.name=='ring_legend_0')
    b=next(x for x in large.layout.annotations if x.name=='ring_legend_0')
    assert b.font.size>a.font.size*1.8
    assert source.layout.annotations[0].font.size>0


def test_radial_bar_colors_and_labels_match_the_center_legend():
    m=pd.DataFrame({'gene_id':['a'],'class':['Energy'],'subclass':['ATP']})
    values=pd.DataFrame({'gene_id':['a'],'log2FoldChange':[2.],'padj':[.01]})
    summary,_=summarize([('T1',values)],m,.05,.5)
    source=radial_figure(summary)
    fig,_=format_figure(source,ExportStyle(series=(('Higher','#00FF00','Up'),('Lower','#FF0000','Down'))))
    assert fig.data[0].name=='Up' and fig.data[0].fillcolor=='#00FF00'
    assert any(a.text=='Up' for a in fig.layout.annotations)
    swatches=[s for s in fig.layout.shapes if s.type=='rect']
    assert swatches[0].fillcolor=='#00FF00' and swatches[1].fillcolor=='#FF0000'
