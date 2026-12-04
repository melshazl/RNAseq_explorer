"""Inspection must reconcile exactly with the selected radial fraction."""
import json
import re
import numpy as np
import pandas as pd
from pandas.testing import assert_frame_equal
from rnaseq.radial import summarize, radial_figure
from rnaseq.radial_inspection import inspection_data, inspection_html, inspection_key


def fixture(metric='padj'):
    data=pd.DataFrame({'gene_id':['a','b','c','d','e','f'], 'gene':['dnaK','gltP','other','missing-test','boundary','unmeasured'], 'log2FoldChange':[2.,-3.,.2,1.5,.5,np.nan], 'padj':[.01,.02,.8,np.nan,.01,.01], 'pvalue':[.001,.002,.001,np.nan,.001,.001], 'baseMean':[100,90,20,10,5,0], 'sample_1':[101,91,21,11,6,0]})
    mapping=pd.DataFrame({'gene_id':['a','b','c','d','e','f','absent'],'class':['Energy']*7,'subclass':['ATP']*7})
    summary,details=summarize([('Early induction',data)],mapping,.05,.5,metric)
    summary['ring_label']='T1';summary['ring_description']='post FB'
    return data,summary,details


def test_gene_counts_shares_missing_values_and_original_values_reconcile():
    data,summary,details=fixture();before=details.copy(deep=True)
    payload=inspection_data(summary,details,.05,.5,'padj',('Higher','Lower'),('#2980b9','#c0392b'))
    group=payload['groups'][inspection_key('Early induction','Energy','ATP')]
    assert group['measured']==5 and group['higher']==1 and group['lower']==1
    assert 100*group['higher']/group['measured']==summary.higher_percent.iloc[0]
    rows={r['gene_id']:r for r in group['rows']}
    assert rows['a']['display_gene']=='dnaK' and rows['b']['log2FoldChange']==-3
    assert rows['a']['padj']==.01 and 'sample_1' not in rows['a']
    assert rows['d']['measured'] and not rows['d']['higher_selected']
    assert not rows['e']['higher_selected']  # Strict cutoff, as in summarize.
    assert not rows['f']['measured'] and not rows['absent']['measured']
    assert rows['d']['padj'] is None
    assert_frame_equal(details,before)


def test_unadjusted_evidence_and_reversed_comparison_keep_exact_selection():
    data,_,_=fixture();data['uploaded_log2FoldChange']=data.log2FoldChange;data.log2FoldChange=-data.log2FoldChange
    mapping=pd.DataFrame({'gene_id':data.gene_id,'class':'C','subclass':'S'})
    summary,details=summarize([('Reversed',data)],mapping,.05,.5,'pvalue')
    g=next(iter(inspection_data(summary,details,.05,.5,'pvalue',('More','Less'),('blue','red'))['groups'].values()))
    rows={r['gene_id']:r for r in g['rows']}
    assert g['higher']==1 and g['lower']==1
    assert rows['a']['lower_selected'] and rows['a']['log2FoldChange']==-2 and rows['a']['padj']==.01
    assert rows['b']['higher_selected']


def test_every_track_has_an_inspection_target_including_zero_and_missing():
    _,summary,details=fixture();summary.loc[0,['higher_loci','higher_percent']]=[0,0]
    fig=radial_figure(summary)
    regions=fig.layout.meta['radial_inspection_regions']
    assert len(regions)==2
    assert {r['direction'] for r in regions}=={'higher','lower'}
    assert all(r['outer']>r['inner'] and r['end']>r['start'] for r in regions)
    assert all(r['group']==inspection_key('Early induction','Energy','ATP') for r in regions)


def test_html_keeps_uploaded_labels_inert_and_bundles_plotly_offline():
    _,summary,details=fixture();details.loc[0,'gene']='</script><img src=x onerror=alert(1)>'
    payload=inspection_data(summary,details,.05,.5,'padj',('Higher','Lower'),('blue','red'))
    document=inspection_html(radial_figure(summary),payload)
    match=re.search(r'<script id="radial-genes" type="application/json">(.*?)</script>',document,re.S)
    assert match and json.loads(match[1])==payload
    assert '</script><img' not in match[1]
    assert 'cdn.plot.ly' not in re.sub(r'<script>.*?</script>','',document,flags=re.S)
    assert 'plotly.js v' in document
