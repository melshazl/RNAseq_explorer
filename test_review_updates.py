from types import SimpleNamespace
from pathlib import Path
import pandas as pd
from rnaseq.reference_ui import annotation_issues
from rnaseq.plot_requirements import decimal_value,missing_for_plot
from rnaseq.data import load_results
import pytest
ROOT=Path(__file__).resolve().parents[1]

def test_annotation_reasons_identify_unnamed_vs_unmatched_and_conflict():
    data=pd.DataFrame({'gene_id':['a','b','c'],'gene':[None,None,'old'],'product':['','','']})
    mapping=pd.DataFrame({'gene_id':['a','c'],'gene':[None,'new'],'product':['unnamed product','another']})
    result=SimpleNamespace(data=data,annotation_mapping=mapping)
    out=annotation_issues(result).set_index('gene_id')
    assert 'ID matched' in out.loc['a','reason']
    assert 'not found' in out.loc['b','reason']
    assert 'differs' in out.loc['c','reason']
    assert out.loc['a','product']=='unnamed product'

def test_plain_plot_requirements_for_missing_values_and_insufficient_samples():
    r=load_results(ROOT/'examples/results.csv');r.normalized_counts=r.normalized_counts.iloc[:,:2]
    assert 'at least 3' in missing_for_plot(r,'PCA')
    r.data.log2FoldChange=float('nan')
    assert 'tested comparison' in missing_for_plot(r,'Volcano')
    r.normalized_counts=pd.DataFrame()
    assert 'normalized' in missing_for_plot(r,'Heatmap')
    assert decimal_value('0.5','Change')==.5
    with pytest.raises(ValueError,match='dot'):decimal_value('0,5','Change')

def test_catalogue_is_audited_referenced_and_reference_specific():
    m=pd.read_csv(ROOT/'examples/bl21_literature_classes.csv');audit=pd.read_csv(ROOT/'examples/radial_catalogue_audit.csv');refs=pd.read_csv(ROOT/'examples/radial_literature_sources.csv')
    assert m['class'].nunique()>=15
    assert m[['class','subclass']].drop_duplicates().shape[0]>=45
    assert m.accession.eq('AM946981.2').all()
    assert not m[['gene_id','class','subclass']].duplicated().any()
    assert m.gene_id.notna().all()
    assert set(';'.join(m.source_ids).split(';'))<=set(refs.source_id)
    assert (~audit.reference_match).any()
    assert m[m.subclass.eq('Disulfide-bond folding')].gene.nunique()>=4


def test_band_lettering_remains_readable_with_custom_dark_colors():
    from rnaseq.radial import contrast_ink
    assert contrast_ink('#123abc')=='#FFFFFF'
    assert contrast_ink('#000000')=='#FFFFFF'
    assert contrast_ink('#F2C500')=='#17202A'


def test_time_course_explains_need_for_multiple_times_in_one_table():
    from rnaseq.explore import _standard_panel
    r=load_results(ROOT/'examples/results.csv')
    r.sample_metadata=pd.DataFrame({'time':['T1']*len(r.normalized_counts.columns)},index=r.normalized_counts.columns)
    item=SimpleNamespace(result=r,index=0,title='At T1',reverse=False)
    settings={'genes':list(r.normalized_counts.index[:2]),'log':False,'time':'time','by':None,'order':'T1'}
    with pytest.raises(ValueError,match='two sampling times'):_standard_panel(item,'Gene expression','Time course',settings,.05,.5,'padj',{'Higher':'#123abc'},{'x':'','y':'','scale':'Viridis'})


def test_picker_recovers_from_none_legacy_and_oversized_values():
    from rnaseq.radial_ui import normalize_picker_state
    terms=[{'id':str(i),'parent':'A' if i<10 else 'B'} for i in range(47)]
    initial={'selected':['0','1'],'parent_order':['A']}
    assert normalize_picker_state(None,initial,terms)['selected']==['0','1']
    assert normalize_picker_state({'selected':None,'parent_order':None},initial,terms)['selected']==['0','1']
    assert normalize_picker_state(['1','0'],initial,terms)['selected']==['1','0']
    assert normalize_picker_state({'selected':[]},initial,terms)['selected']==[]
    assert len(normalize_picker_state({'selected':[str(i) for i in range(47)]},initial,terms,100)['selected'])==16
    assert normalize_picker_state({'selected':['bogus',None,'0','0']},initial,terms)['selected']==['0']
