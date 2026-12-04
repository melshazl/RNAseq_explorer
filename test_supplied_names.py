"""Supplied symbols remain labels; class matching uses exact, unique identities."""
from io import BytesIO
from pathlib import Path
from unittest.mock import patch
import pandas as pd
import pytest
from pandas.testing import assert_frame_equal
from streamlit.testing.v1 import AppTest
from rnaseq.data import load_results
from rnaseq.class_mapping import BL21_ACCESSION,detect_supplied_names,resolve_for_results
from rnaseq.radial import align_class_mapping,summarize
from rnaseq.reference_ui import annotation_issues
ROOT=Path(__file__).resolve().parents[1]

def catalogue():
    return pd.DataFrame({'accession':[BL21_ACCESSION]*2,'gene_id':['B21_00014','B21_00015'],'gene':['dnaK','dnaJ'],'class':['Stress']*2,'subclass':['Heat']*2})

@pytest.mark.parametrize('header',['gene','gene_name','gene_symbol','Gene','GeneName'])
def test_explicit_name_headers_are_accepted_without_locus_ids(header):
    result=load_results(f'{header},log2FoldChange,padj\ndnaK,2,0.01\ndnaJ,-2,0.02'.encode(),'named.csv')
    assert result.identifier_kind=='gene_symbols'
    assert result.data.gene_id.tolist()==result.data.gene.tolist()==['dnaK','dnaJ']
    summary,_=summarize([('T1',result.data)],catalogue(),.05,.5)
    assert summary.measured_loci.tolist()==[2]
    assert summary.higher_percent.tolist()==summary.lower_percent.tolist()==[50.]


def test_names_under_id_skip_automatic_assignment_and_preserve_every_input_value():
    upload=BytesIO(b'ID,baseMean,log2FoldChange,pvalue,padj\ndnaK,10,2,0.001,0.01\ndnaJ,20,-2,0.002,0.02\nother_provided_name,30,0,0.5,0.8\n');upload.name='named.csv'
    original=load_results(upload).data.copy()
    def uploader(*args,**kwargs):return [upload] if kwargs.get('key')=='result_uploads' else None
    with patch('streamlit.file_uploader',side_effect=uploader),patch('streamlit.delta_generator.DeltaGenerator.file_uploader',side_effect=uploader),patch('rnaseq.reference_ui.annotate_result',side_effect=AssertionError('Supplied names must not be reassigned')):
        a=AppTest.from_file(str(ROOT/'app.py'),default_timeout=45).run()
        a.switch_page('app_pages/load.py').run()
        a.radio(key='file_kind').set_value('An analysis table including log2FoldChange and padj').run()
        a.button(key='load_existing').click().run()
        assert not a.exception,[e.message for e in a.exception]
        result=a.session_state.result
        assert_frame_equal(result.data[original.columns],original)
        assert result.data.gene.tolist()==original.gene_id.tolist()
        assert result.annotation_report['automatic_name_assignment'] is False
        assert annotation_issues(result).empty
        a.switch_page('app_pages/results.py').run()
        a.selectbox(key='selected_plot').set_value('Radial gene functions').run()
        assert not a.exception and not a.error,[e.value for e in a.error]
        assert a.session_state.radial_match_report[0]['Matched by name']==2
        assert a.get('iframe')
        assert a.session_state.radial_inspection_data['groups']
        a.selectbox(key='radial_catalogue_choice').set_value('Original Figure 17 groups').run()
        assert not a.exception and not a.error
        assert a.get('iframe')
        assert a.session_state.radial_inspection_data['groups']


def test_full_separate_gene_column_is_kept_without_reference_assignment():
    result=load_results(b'ID,gene,log2FoldChange,padj\nprovider_1,dnaK,2,0.01\nprovider_2,dnaJ,-2,0.01','named.csv')
    assert detect_supplied_names(result,BL21_ACCESSION)
    summary,details=summarize([('T1',result.data)],catalogue(),.05,.5)
    assert summary.measured_loci.tolist()==[2]
    assert set(details.source_gene_id)=={'provider_1','provider_2'}
    assert set(details.catalogue_gene_id)=={'B21_00014','B21_00015'}
    assert set(details.gene)=={'dnaK','dnaJ'}


def test_id_and_symbol_files_have_identical_fractions_without_changing_keys():
    symbols=load_results(b'ID,log2FoldChange,padj\ndnaK,2,0.01\ndnaJ,-2,NA','symbols.csv')
    ids=load_results(b'ID,log2FoldChange,padj\nB21_00014,2,0.01\nB21_00015,-2,NA','ids.csv')
    before=[r.data.copy() for r in [symbols,ids]]
    out,details=summarize([('Names',symbols.data),('IDs',ids.data)],catalogue(),.05,.5)
    assert out.measured_loci.tolist()==[2,2]
    assert out.higher_percent.tolist()==[50.,50.] and out.lower_percent.tolist()==[0.,0.]
    assert_frame_equal(symbols.data,before[0]);assert_frame_equal(ids.data,before[1])
    assert set(details.loc[details.time.eq('Names'),'source_gene_id'])=={'dnaK','dnaJ'}


def test_ambiguous_names_do_not_duplicate_loci_and_direct_ids_win():
    data=pd.DataFrame({'gene_id':['B21_00014','alias','a','b'],'gene':['wrong','dnaK','dnaJ','dnaJ'],'log2FoldChange':[2,9,2,3],'padj':[.01]*4})
    aligned,issues=align_class_mapping(catalogue(),data)
    assert aligned.source_gene_id.dropna().tolist()==['B21_00014']
    assert set(issues.gene)=={'dnaK','dnaJ'}
    out,_=summarize([('T1',data)],catalogue(),.05,.5)
    assert out.measured_loci.tolist()==[1] and out.higher_percent.tolist()==[100.]
    ambiguous=catalogue();ambiguous['gene']='same'
    data=pd.DataFrame({'gene_id':['same'],'log2FoldChange':[2.],'padj':[.01]})
    aligned,issues=align_class_mapping(ambiguous,data)
    assert aligned.source_gene_id.isna().all() and not issues.empty


def test_original_symbol_catalogue_resolves_offline_but_case_and_strain_are_not_guessed():
    result=load_results(b'ID,log2FoldChange,padj\ndnaK,2,0.01\nDNAJ,-2,0.01','named.csv')
    symbols=catalogue().drop(columns='gene_id')
    resolved,issues=resolve_for_results(symbols,BL21_ACCESSION,[result])
    assert resolved.gene.tolist()==['dnaK']
    assert set(issues.gene)=={'dnaJ'}
    assert not detect_supplied_names(result,'OTHER123456.1')
    generic=load_results(b'ID,log2FoldChange,padj\nunknown1,2,0.01','unknown.csv')
    assert not detect_supplied_names(generic,BL21_ACCESSION)


def test_symbol_only_catalogue_accepts_different_provider_ids_across_files():
    first=load_results(b'ID,gene,log2FoldChange,padj\np1,dnaK,2,0.01','first.csv')
    second=load_results(b'ID,gene,log2FoldChange,padj\np2,dnaK,-2,0.01','second.csv')
    resolved,issues=resolve_for_results(catalogue().drop(columns='gene_id'),BL21_ACCESSION,[first,second])
    assert resolved.gene.tolist()==['dnaK']
    assert set(issues.gene)=={'dnaJ'}
    out,_=summarize([('first',first.data),('second',second.data)],resolved,.05,.5)
    assert out.measured_loci.tolist()==[1,1]
    assert out.higher_percent.tolist()==[100.,0.] and out.lower_percent.tolist()==[0.,100.]


def test_supplied_names_work_when_matching_reference_has_no_name_annotations():
    from types import SimpleNamespace
    reference=SimpleNamespace(accession=BL21_ACCESSION,mapping=pd.DataFrame({'gene_id':['B21_00014'],'gene':[pd.NA]}))
    result=load_results(b'ID,log2FoldChange,padj\ndnaK,2,0.01\ndnaJ,-2,0.01','named.csv')
    assert detect_supplied_names(result,BL21_ACCESSION,reference)
    resolved,issues=resolve_for_results(catalogue().drop(columns='gene_id'),BL21_ACCESSION,[result],reference)
    assert issues.empty
    out,_=summarize([('T1',result.data)],resolved,.05,.5)
    assert out.measured_loci.tolist()==[2]
