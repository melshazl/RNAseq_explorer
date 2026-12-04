from io import StringIO,BytesIO
from pathlib import Path
import unittest
import numpy as np,pandas as pd
from pandas.testing import assert_frame_equal
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature,SimpleLocation
from Bio import SeqIO
from rnaseq.reference import parse_genbank,load_annotation,annotate_result
from rnaseq.data import ResultTable,ValidationError
from rnaseq.upload_formats import load_sample_sheet,align_sheet,load_library_counts,load_normalized

def genbank():
    r=SeqRecord(Seq("ATG"*20),id="TEST123456.2",name="TEST123456",description="Synthetic organism reference")
    r.annotations={"molecule_type":"DNA","organism":"Test organism strain X"}
    r.features=[SeqFeature(SimpleLocation(0,9),type="gene",qualifiers={"locus_tag":["id1"],"gene":["abc"]}),SeqFeature(SimpleLocation(0,9),type="CDS",qualifiers={"locus_tag":["id1"],"gene":["abc"],"product":["protein A"]}),SeqFeature(SimpleLocation(10,19),type="gene",qualifiers={"locus_tag":["id2"]})]
    h=StringIO();SeqIO.write(r,h,"genbank");return h.getvalue().encode()

class ReferenceTests(unittest.TestCase):
    def test_exact_reference_version_and_organism(self):
        r=parse_genbank(genbank(),"TEST123456.2")
        self.assertEqual(r.organism,"Test organism strain X");self.assertEqual(len(r.mapping),2)
        self.assertEqual(r.mapping.set_index("gene_id").loc["id1","gene"],"abc")
        with self.assertRaises(ValidationError):parse_genbank(genbank(),"TEST123456.1")
        with self.assertRaises(ValidationError):parse_genbank(b'>sequence\nACGT',"TEST123456.2")
    def test_missing_names_unmatched_ids_and_statistics_preserved(self):
        ref=parse_genbank(genbank(),"TEST123456.2")
        data=pd.DataFrame({"gene_id":["id1","id2","unmatched"],"log2FoldChange":[2.,-1.,np.nan],"padj":[.01,.02,np.nan],"baseMean":[10.,20.,30.]})
        original=data.copy();result=ResultTable(data)
        report=annotate_result(result,ref.mapping,"reference")
        self.assertEqual(result.data.gene.iloc[0],"abc")
        self.assertTrue(pd.isna(result.data.gene.iloc[1]));self.assertTrue(pd.isna(result.data.gene.iloc[2]))
        self.assertEqual(report['matched_ids'],2);self.assertEqual(report['named_rows'],1)
        assert_frame_equal(result.data[original.columns],original)
    def test_supplied_name_conflict_is_reported_not_overwritten(self):
        result=ResultTable(pd.DataFrame({"gene_id":["id1"],"gene":["uploaded_name"]}))
        report=annotate_result(result,parse_genbank(genbank(),"TEST123456.2").mapping,"reference")
        self.assertEqual(result.data.gene.iloc[0],"uploaded_name");self.assertEqual(report['existing_annotation_conflicts'],1)
    def test_native_mapping_locus_tag_alias_and_duplicate_names(self):
        mapping=load_annotation(b'locus_tag\tgene\nfirst\tabc\nsecond\tabc\n','map.tsv')
        self.assertEqual(mapping.gene_id.tolist(),['first','second'])
        with self.assertRaises(ValidationError):load_annotation(b'locus_tag\tgene\nid1\ta\nid1\tb\n','map.tsv')

class UploadFormatTests(unittest.TestCase):
    def test_headerless_count_first_gene_preserved(self):
        c=load_library_counts(b'id1\t10\nid2\t20\n','library-1.counts')
        self.assertEqual(c.index.tolist(),['id1','id2']);self.assertEqual(c.columns.tolist(),['library-1'])
    def test_provider_headered_and_headerless_design(self):
        m=load_sample_sheet(b'sampleFiles\tsampleNames\tsampleConditions\nlib-1.counts\tlib_1\tA_T1\n','design.tsv')
        a=align_sheet(m,['lib-1']);self.assertEqual(a.index.tolist(),['lib-1']);self.assertEqual(a.group.iloc[0],'A_T1')
        with self.assertRaisesRegex(ValidationError,'header'):
            load_sample_sheet(b'lib-1\tT1\nlib-2\tT2\n','design.tsv')
        with self.assertRaisesRegex(ValidationError,'header'):
            load_sample_sheet(b'lib-1\tT1\nlib-2\tT2\n','design.tsv',True,'time')
    def test_alias_collision_and_missing_samples_rejected(self):
        m=pd.DataFrame({'group':['A','B']},index=['lib-1','lib_1'])
        with self.assertRaises(ValidationError):align_sheet(m,['missing'])
        m=pd.DataFrame({'group':['A']},index=['lib1'])
        with self.assertRaises(ValidationError):align_sheet(m,['different'])
    def test_normalized_import_does_not_normalize_again(self):
        r=load_normalized(b'ID\tbaseMean\tR2_S2_1\tR2_S2_2\tR2_S2_1_cooks\nid1\t10.5\t10.25\t10.75\t0.2\n','norm.tsv')
        self.assertEqual(r.normalized_counts.loc['id1','R2_S2_1'],10.25)
        self.assertEqual(r.normalized_counts.shape,(1,2));self.assertTrue(r.data.padj.isna().all())

    def test_provider_filename_columns_do_not_prevent_technical_aggregation(self):
        from rnaseq.replicates import prepare_replicates
        raw=b'sampleFiles\tsampleNames\tsampleConditions\nlib-1.counts\tlib_1\tA\nlib-2.counts\tlib_2\tA\n'
        meta=align_sheet(load_sample_sheet(raw,'design.tsv'),['lib-1','lib-2'])
        self.assertEqual(meta.original_sample_id.tolist(),['lib_1','lib_2'])
        meta['biological_sample_id']='cultureA_T1'
        counts=pd.DataFrame({'lib-1':[10,20],'lib-2':[30,40]},index=['g1','g2'])
        result=prepare_replicates(counts,meta,'technical')
        self.assertEqual(result.counts.iloc[:,0].tolist(),[40,60])
