"""Run the real upload UI with in-memory CSV uploads and varying layouts."""
from io import BytesIO
from pathlib import Path
from unittest.mock import patch
import unittest
import sys
import hashlib
import numpy as np
import pandas as pd
from streamlit.testing.v1 import AppTest
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from rnaseq.replicates_ui import MODES
from rnaseq.differential import validate_design
from rnaseq.pages import build_export_files

class Upload(BytesIO):
    def __init__(self,data,name):
        super().__init__(data)
        self.name=name

class ReplicateUploadFlows(unittest.TestCase):
    def fixture(self,*,mixed=False,single=False,biological_ids=True):
        names=["sample_1"] if single else ["sample_1","sample_2","sample_3","sample_4"]
        counts=pd.DataFrame({name:np.arange(20,44)*(i+1) for i,name in enumerate(names)},index=pd.Index([f"g{i}" for i in range(24)],name="gene_id"))
        meta=pd.DataFrame({"condition":["A"] if single else ["A","A","B","B"],"cultivation_id":[f"culture_{i+1}" for i in range(len(names))]},index=pd.Index(names,name="sample_id"))
        if biological_ids: meta["biological_sample_id"]=["bio_"+x for x in names]
        if mixed:
            pieces={};rows=[]
            for name,n in zip(names,[1,2,5,4]):
                for j in range(n):
                    library=f"library_{len(rows)+1}"
                    pieces[library]=counts[name]  # equal read values but explicit units; summing is checked
                    row=meta.loc[name].to_dict();row.update(sample_id=library,technical_replicate_id=str(j+1));rows.append(row)
            counts=pd.DataFrame(pieces,index=counts.index)
            meta=pd.DataFrame(rows).set_index("sample_id")
        return counts,meta
    def app(self,counts,metadata):
        files={"raw_counts_upload":Upload(counts.to_csv().encode(),"uploaded_counts.csv"),
               "raw_meta_upload":Upload(metadata.to_csv().encode(),"uploaded_metadata.csv")}
        def upload(*args,**kwargs): return files.get(kwargs.get("key"))
        patcher=patch("streamlit.file_uploader",side_effect=upload)
        patcher.start();self.addCleanup(patcher.stop)
        column_patcher=patch("streamlit.delta_generator.DeltaGenerator.file_uploader",side_effect=upload)
        column_patcher.start();self.addCleanup(column_patcher.stop)
        a=AppTest.from_string("from rnaseq.raw_ui import raw_input\nraw_input()",default_timeout=45)
        a.session_state["raw_source"]="Upload my files"
        return a.run()
    def layout(self,a,mode):
        next(x for x in a.radio if x.label=="Technical replicate layout").set_value(next(k for k,v in MODES.items() if v==mode)).run()
        self.assertFalse(a.exception,[x.message for x in a.exception])
        return a
    def clean(self,a):
        self.assertFalse(a.exception,[x.message for x in a.exception])
        self.assertFalse(a.error,[x.value for x in a.error])
    def test_no_technical_replicates_without_biological_id_column(self):
        counts,meta=self.fixture(biological_ids=False)
        a=self.layout(self.app(counts,meta),"none");self.clean(a)
        a.button(key="raw_normalize_run").click().run();self.clean(a)
        result=a.session_state.result
        self.assertEqual(result.normalized_counts.shape[1],4)
        self.assertEqual(result.sample_metadata.biological_sample_id.tolist(),counts.columns.tolist())
        settings=a.session_state.extra_settings["settings"]["replicate_layout"]
        self.assertEqual(settings["mode"],"none")
        self.assertFalse(settings["technical_libraries_collapsed"])
    def test_unequal_technical_libraries_sum_before_normalization_and_have_biological_n(self):
        counts,meta=self.fixture(mixed=True)
        a=self.app(counts,meta);self.clean(a)
        self.assertIn("Technical replicates",next(x.value for x in a.radio if x.label=="Technical replicate layout"))
        a.button(key="raw_normalize_run").click().run();self.clean(a)
        settings=a.session_state.extra_settings["settings"]["replicate_layout"]
        self.assertEqual(settings["input_libraries"],12)
        self.assertEqual(settings["output_samples"],4)
        self.assertEqual(list(settings["libraries_per_biological_sample"].values()),[1,2,5,4])
        raw=a.session_state.extra_settings["raw_counts"]
        self.assertEqual(raw.shape[1],4)
        np.testing.assert_array_equal(raw.sum(axis=1),counts.sum(axis=1))
        validate_design(raw,a.session_state.extra_settings["metadata"],"condition","B","A")
        files=build_export_files(a.session_state.result,{"extra_settings":a.session_state.extra_settings})
        grouping=pd.read_csv(BytesIO(files["replicate_grouping.csv"]))
        self.assertEqual(grouping.libraries_per_sample.tolist(),[1,2,5,4])
        self.assertEqual(grouping.biological_sample_id.tolist(),raw.columns.tolist())
    def test_layout_must_be_confirmed_before_processing(self):
        counts,meta=self.fixture(biological_ids=False)
        a=self.app(counts,meta);self.clean(a)
        layout=next(x for x in a.radio if x.label=="Technical replicate layout")
        self.assertIsNone(layout.value)
        self.assertEqual(len(layout.options),2)
        self.assertFalse(any(x.key=="raw_normalize_run" for x in a.button))
        self.assertTrue(any("Choose whether" in x.value for x in a.info))

    def test_no_technical_choice_catches_duplicated_biological_sample_ids(self):
        counts,meta=self.fixture(mixed=True)
        a=self.layout(self.app(counts,meta),"none")
        self.assertTrue(a.error)
        self.assertTrue(any("no technical replicates" in x.value.lower() for x in a.error))
        self.assertNotIn("result",a.session_state)
    def test_single_library_descriptive_upload_is_supported(self):
        counts,meta=self.fixture(single=True,biological_ids=False)
        a=self.layout(self.app(counts,meta),"none");self.clean(a)
        a.button(key="raw_normalize_run").click().run();self.clean(a)
        self.assertEqual(a.session_state.result.normalized_counts.shape,(24,1))
        self.assertTrue(a.session_state.result.data.padj.isna().all())
    def test_editing_the_library_mapping_enables_processing(self):
        counts,meta=self.fixture(mixed=True,biological_ids=False)
        a=self.layout(self.app(counts,meta),"technical")
        hashes=[hashlib.sha256(f.to_csv().encode()).hexdigest() for f in [counts,meta]]
        dataset_key=hashlib.sha256("|".join(hashes).encode()).hexdigest()[:12]
        groups=["bio_1"]+["bio_2"]*2+["bio_3"]*5+["bio_4"]*4
        a.session_state["replicate_mapping_"+dataset_key]={"edited_rows":{i:{"biological_sample_id":bio} for i,bio in enumerate(groups)},"added_rows":[],"deleted_rows":[]}
        a.run();self.clean(a)
        a.button(key="raw_normalize_run").click().run();self.clean(a)
        self.assertEqual(a.session_state.result.normalized_counts.shape[1],4)
        self.assertEqual(list(a.session_state.extra_settings["settings"]["replicate_layout"]["libraries_per_biological_sample"].values()),[1,2,5,4])

    def test_mapping_missing_for_technical_libraries_is_explained(self):
        counts,meta=self.fixture(biological_ids=False)
        a=self.layout(self.app(counts,meta),"technical")
        self.assertTrue(a.error)
        self.assertTrue(any("biological_sample_id" in x.value for x in a.error))
        self.assertNotIn("result",a.session_state)

if __name__=="__main__":unittest.main()
