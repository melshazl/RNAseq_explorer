from pathlib import Path
import sys,unittest
import pandas as pd
from streamlit.testing.v1 import AppTest
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from rnaseq.data import load_results
class AppFlows(unittest.TestCase):
    def app(self):return AppTest.from_file(str(ROOT/"app.py"),default_timeout=45).run()
    def clean(self,a):self.assertFalse(a.exception,[x.message for x in a.exception])
    def test_navigation_and_no_local_data(self):
        a=self.app();self.clean(a)
        self.assertEqual(a.title[0].value,"Explore gene activity, step by step")
        for page in ["Load & compare","Explore results","How processing works"]:
            a.switch_page({"Load & compare":"app_pages/load.py","Explore results":"app_pages/results.py","How processing works":"app_pages/processing.py"}[page]).run();self.clean(a)
        a.switch_page("app_pages/load.py").run()
        self.assertTrue(a.number_input(key="planned_samples"))
        self.assertFalse(any("Provided annotated" in str(x.options) for x in a.radio))
    def loaded(self):
        a=self.app();r=load_results(ROOT/"examples/results.csv")
        a.session_state["result"]=r;a.session_state["comparisons"]=[r]
        a.switch_page("app_pages/results.py").run();self.clean(a);return a
    def test_all_standard_plots(self):
        a=self.loaded()
        for plot in ['Volcano','MA','Top genes','PCA','Correlation','Distribution','Gene expression','Heatmap','Normalized comparison','Time course']:
            a.selectbox(key='selected_plot').set_value(plot).run();self.clean(a)
    def test_exports_and_removed_controls(self):
        a=self.loaded()
        self.assertTrue(a.button(key="open_export_editor"))
        self.assertFalse(any("Minimum average" in x.label for x in a.number_input))
        self.assertTrue(any(" data" in x.label for x in a.get("download_button")))
        self.assertFalse(any(getattr(x,"key","") in {"plot_metadata","result_metadata","raw_counts_upload"} for x in a.get("file_uploader")))
    def test_questionnaire_offers_only_counts_and_analysis_tables(self):
        a=self.app();a.switch_page("app_pages/load.py").run();self.clean(a)
        self.assertEqual(len(a.radio(key="file_kind").options),2)
        self.assertFalse(any("sure" in option.lower() for widget in [a.radio(key="file_kind"),a.radio(key="planned_cultures"),a.selectbox(key="planned_replicates")] for option in widget.options))
        a.radio(key="file_kind").set_value("An analysis table including log2FoldChange and padj").run();self.clean(a)
        self.assertTrue(any(getattr(x,"key","")=="result_uploads" for x in a.get("file_uploader")))

    def test_raw_pvalue_and_custom_legend(self):
        a=self.loaded();a.text_input(key="alpha_text").set_value("0.02").run()
        metric=next(x for x in a.radio if x.label=="How should we judge evidence?")
        metric.set_value("p-value (unadjusted; more false positives)").run();self.clean(a)
        self.assertTrue((a.session_state.display_data.padj==.03).all())
        self.assertTrue((a.session_state.display_data.selected_evidence_value==.01).all())
        name=next(x for x in a.text_input if x.label=="Legend label: Higher")
        name.set_value("More active in ramp").run();self.clean(a)
    def test_uploaded_custom_reference_radial(self):
        from io import BytesIO
        from unittest.mock import patch
        a=self.loaded();r=a.session_state.result
        m=pd.DataFrame({"accession":["TEST123456.1"]*6,"gene_id":r.data.gene_id.iloc[:6],"class":["Energy"]*6,"subclass":["Group 1"]*3+["Group 2"]*3})
        f=BytesIO(m.to_csv(index=False).encode());f.name="classes.csv"
        a.session_state["reference"]="TEST123456.1"
        with patch("streamlit.file_uploader",side_effect=lambda *args,**kwargs:f if kwargs.get("key")=="class_mapping_upload" else None):
            a.selectbox(key="selected_plot").set_value("Radial gene functions").run();self.clean(a)
            self.assertTrue(any("data behind" in x.label for x in a.get("download_button")))
            self.assertEqual(a.session_state.radial_settings["reference"],"TEST123456.1")

    def test_guided_uploads_use_matching_synthetic_examples(self):
        from io import BytesIO
        from unittest.mock import patch
        def f(name):
            out=BytesIO((ROOT/"examples"/name).read_bytes());out.name=name;return out
        files={"raw_counts_upload":[f("counts.csv")],"raw_meta_upload":f("metadata.csv"),"result_uploads":[f("results.csv")],"result_metadata":f("results_metadata.csv")}
        def upload(*args,**kwargs):return files.get(kwargs.get("key"))
        with patch("streamlit.file_uploader",side_effect=upload),patch("streamlit.delta_generator.DeltaGenerator.file_uploader",side_effect=upload):
            a=self.app();a.switch_page("app_pages/load.py").run();self.clean(a)
            self.assertFalse(a.error,[x.value for x in a.error])
            a.button(key="raw_normalize_run").click().run();self.clean(a)
            self.assertEqual(a.session_state.result.normalized_counts.shape[1],6)
            a.switch_page("app_pages/load.py").run()
            a.radio(key="file_kind").set_value("An analysis table including log2FoldChange and padj").run()
            a.button(key="load_existing").click().run();self.clean(a)
            self.assertFalse(a.error,[x.value for x in a.error])
            self.assertEqual(len(a.session_state.comparisons),1)
            self.assertEqual(a.session_state.result.sample_metadata.shape[0],6)

    def test_file_selection_order_titles_and_whole_download(self):
        import io,zipfile
        from copy import deepcopy
        a=self.loaded();r=a.session_state.result
        second=deepcopy(r);second.name='DO_NOT_PLOT_this_filename.tsv'
        a.session_state['comparisons']=[r,second];a.run();self.clean(a)
        self.assertEqual(len(a.session_state.grid_panel_keys),2)
        self.assertFalse(any(x.label=='Available tested comparison' for x in a.selectbox))
        self.assertFalse(any(x.label=='What would you like to see?' for x in a.radio))
        self.assertNotIn('Comparison grid',a.selectbox(key='selected_plot').options)
        a.text_input(key='file_title_1').set_value('Late induction').run();self.clean(a)
        a.button(key='file_up_1').click().run();self.clean(a)
        self.assertEqual(a.session_state.visible_plot_titles,['Late induction','Comparison 1'])
        self.assertNotIn('DO_NOT_PLOT',a.session_state.visible_plot_json)
        self.assertTrue(a.button(key='open_export_editor'))
        a.checkbox(key='file_visible_0').set_value(False).run();self.clean(a)
        self.assertEqual(a.session_state.grid_panel_keys,['comparison:1'])
        self.assertFalse(any(getattr(x,'key','')=='grid_download_all' for x in a.get('download_button')))

    def test_more_than_four_in_one_row_and_individual_export(self):
        from copy import deepcopy
        a=self.loaded();r=a.session_state.result;results=[]
        for i in range(6):
            other=deepcopy(r);other.name='upload_'+str(i)+'.tsv';results.append(other)
        a.session_state['comparisons']=results;a.run();self.clean(a)
        a.number_input(key='layout_columns').set_value(6).run();self.clean(a)
        self.assertEqual(a.session_state.grid_layout['columns'],6)
        self.assertEqual(a.session_state.grid_layout['rows'],1)
        self.assertEqual(a.session_state.grid_layout['width'],1200)
        self.assertFalse(any(x.label=='Plot layout' or x.label=='Comparison directions and library labels' for x in a.expander))
        self.assertFalse(any(x.label=='Arrangement' for x in a.selectbox))
        a.checkbox(key='layout_custom_size').check().run();self.clean(a)
        a.number_input(key='layout_figure_width').set_value(1800).run();self.clean(a)
        self.assertEqual(a.session_state.grid_layout['width'],1800)
        import json
        self.assertLessEqual(json.loads(a.session_state.visible_plot_json)['layout']['width'],1200)
        self.assertTrue(any(getattr(x,'key','')=='grid_csv_comparison:0' for x in a.get('download_button')))
        self.assertTrue(a.button(key='open_export_editor'))
        for i in range(6):a.checkbox(key='file_visible_'+str(i)).set_value(False)
        a.run();self.clean(a)
        self.assertTrue(any('one or more files' in x.value for x in a.info))

    def test_custom_titles_and_visibility_survive_navigation(self):
        from copy import deepcopy
        a=self.loaded();r=a.session_state.result
        other=deepcopy(r);other.name='another_upload.tsv'
        a.session_state['comparisons']=[r,other];a.run()
        a.text_input(key='file_title_0').set_value('My induction').run()
        a.checkbox(key='file_visible_1').set_value(False).run()
        a.switch_page("app_pages/processing.py").run();self.clean(a)
        a.switch_page("app_pages/results.py").run();self.clean(a)
        self.assertEqual(a.session_state.visible_plot_titles,['My induction'])
        self.assertFalse(a.checkbox(key='file_visible_1').value)

    def test_matching_bl21_radial_loads_without_confirmation(self):
        a=self.loaded();r=a.session_state.result
        catalogue=pd.read_csv(ROOT/'examples/bl21_curated_classes.csv')
        catalogue=pd.read_csv(ROOT/'examples/bl21_literature_classes.csv').drop_duplicates('gene_id')
        r.data['gene_id']=catalogue.gene_id.iloc[:len(r.data)].to_list()
        r.data['gene']=catalogue.gene.iloc[:len(r.data)].to_list()
        r.normalized_counts.index=r.data.gene_id
        a.session_state['reference']='AM946981.2'
        a.session_state['comparisons']=[r]
        a.selectbox(key='selected_plot').set_value('Radial gene functions').run();self.clean(a)
        self.assertTrue(a.session_state.radial_figure_json)
        self.assertFalse(any(x.label.startswith('I checked that') for x in a.checkbox))
        self.assertFalse(any(getattr(x,'key','')=='radial_bl21' for x in a.checkbox))
        self.assertTrue(a.button(key='radial_open_slices'))
        self.assertFalse(any(x.label=='Choose slices' for x in a.tabs))
        a.text_input(key='file_ring_label_0').set_value('T1').run();self.clean(a)
        a.text_input(key='file_ring_description_0').set_value('post FB').run();self.clean(a)
        self.assertEqual(a.session_state.radial_settings['ring_labels']['Comparison 1'],'T1')
        self.assertEqual(a.session_state.radial_settings['ring_descriptions']['Comparison 1'],'post FB')
        self.assertIn('post FB',a.session_state.radial_figure_json)
        a.session_state['radial_slice_limit']=47
        a.run();self.clean(a)
        self.assertEqual(a.session_state.radial_slice_limit,16)
        key='radial_slice_widget_unused_legacy'
        remembered=a.session_state.radial_slice_selections[next(iter(a.session_state.radial_slice_selections))]
        remembered['selected']=remembered['selected'][:3]
        a.session_state[key]=None
        a.run();self.clean(a)
        self.assertTrue(a.session_state.radial_figure_json)
        self.assertEqual(len(a.session_state.radial_selected_terms),3)

    def test_one_plot_selector_and_decimal_cutoffs(self):
        a=self.loaded();self.assertEqual(a.text_input(key='lfc_text').value,'0.5')
        self.assertEqual(a.session_state.thresholds['absolute_log2FC'],.5)
        self.assertFalse(any(x.label=='What would you like to see?' for x in a.radio))
        a.text_input(key='lfc_text').set_value('0,5').run();self.clean(a)
        self.assertTrue(any('dot' in x.value for x in a.error))

    def test_checks_can_switch_uploaded_tables(self):
        from copy import deepcopy
        a=self.loaded();r=a.session_state.result;other=deepcopy(r);other.name='second.tsv'
        other.data.loc[0,'gene']=None
        a.session_state['comparisons']=[r,other]
        a.switch_page("app_pages/load.py").run();self.clean(a)
        a.selectbox(key='annotation_table_selection').set_value(1).run();self.clean(a)
        self.assertIn('second.tsv',a.selectbox(key='annotation_table_selection').options)
        self.assertTrue(any('reason' in x.value.columns and len(x.value)>0 for x in a.dataframe))

    def test_view_results_button_after_loading(self):
        a=self.loaded();a.switch_page("app_pages/load.py").run()
        a.radio(key='file_kind').set_value('An analysis table including log2FoldChange and padj').run()
        a.button(key='open_results').click().run();self.clean(a)
        self.assertEqual(a.title[0].value,'Explore results')
