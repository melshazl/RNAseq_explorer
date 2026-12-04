"""Optional integration checks on a user-selected delivery, excluding Evaluation."""
import os
from pathlib import Path
import unittest
import pandas as pd
from pandas.testing import assert_frame_equal
from rnaseq.data import load_results
from rnaseq.reference import parse_genbank,annotate_result,load_annotation
from rnaseq.upload_formats import load_sample_sheet,align_sheet,load_library_counts,load_normalized
from rnaseq.replicates import prepare_replicates
from rnaseq.differential import normalize_counts

@unittest.skipUnless(os.environ.get("RNA_SEQ_DELIVERY_TEST_ROOT"),"Set RNA_SEQ_DELIVERY_TEST_ROOT for the optional delivery test")
class DeliveryIntegration(unittest.TestCase):
    def test_native_files_to_named_tables_without_evaluation(self):
        base=Path(os.environ["RNA_SEQ_DELIVERY_TEST_ROOT"])
        # A test fixture location, never a runtime assumption in app code or guidance.
        processed=base/'Bioinfo_Processed_star_run3.project'/'Processed_star_run3'/'2_RNAmapped'/'DiffGene_Analysis'
        source=processed/'Filtered'/'DiffGene_project_3'/'A_T1_vs_B_T1'/'DiffGene_results_A_T1_vs_B_T1.tsv'
        r=load_results(source);original=r.data.copy()
        ref=parse_genbank((base/'Reference'/'AM946981.2'/'AM946981.2.gbk').read_bytes(),'AM946981.2')
        report=annotate_result(r,ref.mapping,'delivered GenBank')
        self.assertEqual(ref.organism,'Escherichia coli BL21(DE3)')
        self.assertEqual(report['matched_ids'],len(r.data));assert_frame_equal(r.data[original.columns],original)
        self.assertEqual(r.data.set_index('gene_id').loc['B21_04074','gene'],'mgtA')
        self.assertEqual(len(load_annotation(base/'mapping-locus_tag-gene-protein_id-product.tsv')),4424)
        meta=load_sample_sheet(processed/'Experimental_design_project_3.tsv')
        aligned=align_sheet(meta,r.normalized_counts.columns,True);self.assertEqual(len(aligned),5)
        norm=load_normalized(processed/'Filtered'/'DiffGene_project_3'/'Normalized_counts_project_3.tsv','normalized.tsv')
        self.assertEqual(norm.normalized_counts.shape,(4317,32))
        tables=[load_library_counts(processed/filename,str(filename)) for filename in meta.count_file]
        counts=pd.concat(tables,axis=1)
        sheet=align_sheet(meta,counts.columns)
        # Explicit fixture knowledge confirmed by experiment owner, never inferred in app.
        sheet['biological_sample_id']=sheet['group']
        sheet['cultivation_id']=['cultureA' if group.startswith('A_') else 'cultureB' for group in sheet['group']]
        prepared=prepare_replicates(counts,sheet,'technical')
        values,_=normalize_counts(prepared.counts,'poscounts')
        self.assertEqual(values.shape,(4317,11))
        self.assertEqual(prepared.settings['input_libraries'],32)
