import unittest
import numpy as np,pandas as pd
from rnaseq.radial import validate_mapping,summarize,radial_figure
class RadialTests(unittest.TestCase):
    def test_reference_and_exact_gene_ids(self):
        m=pd.DataFrame({"accession":["OTHER.1"]*4,"gene_id":["x","x","y","z"],"class":["Energy"]*4,"subclass":["A"]*4})
        with self.assertRaises(ValueError):validate_mapping(m,"WRONG.1")
        m=validate_mapping(m,"OTHER.1");self.assertEqual(len(m),3)
        df=pd.DataFrame({"gene_id":["x","y","z"],"log2FoldChange":[2,-3,np.nan],"padj":[.01,np.nan,.01]})
        out,details=summarize([("early",df),("late",df)],m,.05,1.)
        self.assertEqual(out.measured_loci.tolist(),[2,2]);self.assertEqual(out.higher_percent.tolist(),[50,50]);self.assertEqual(out.lower_percent.tolist(),[0,0])
        fig=radial_figure(out);self.assertEqual(len(fig.data),4)
    def test_empty_measurement_is_not_zero(self):
        m=pd.DataFrame({"accession":["A"],"gene_id":["absent"],"class":["C"],"subclass":["S"]})
        df=pd.DataFrame({"gene_id":["x"],"log2FoldChange":[2.],"padj":[.01]})
        out,_=summarize([("any time",df)],m,.05,1.)
        self.assertEqual(out.measured_loci.iloc[0],0);self.assertTrue(pd.isna(out.higher_percent.iloc[0]))

    def test_notebook_layout_and_custom_titles_without_source_names(self):
        from rnaseq.radial import ordered_mapping
        m=pd.DataFrame({'accession':['OTHER.1']*3,'gene_id':['x','y','z'],'class':['Energy']*3,'subclass':['ATP']*3})
        df=pd.DataFrame({'gene_id':['x','y','z'],'log2FoldChange':[2,-3,0],'padj':[.01,.01,.5]})
        summary,_=summarize([('Early induction',df),('Late induction',df)],m,.05,1)
        fig=radial_figure(summary,names=('Ramp higher','Constant higher'))
        self.assertTrue(fig.layout.yaxis.scaleanchor=='x')
        self.assertGreater(len(fig.layout.shapes),6)
        annotations=' '.join(a.text for a in fig.layout.annotations)
        self.assertIn('Early induction',annotations);self.assertIn('Late induction',annotations)
        self.assertIn('33%',annotations);self.assertIn('Ring bars',annotations)
        self.assertNotIn('.tsv',fig.to_json())
        m=pd.DataFrame({'class':['Stress responses','Biosynthesis','Biosynthesis'],'subclass':['Heat shock','FA synthesis','AA biosynthesis']})
        self.assertEqual(ordered_mapping(m).subclass.tolist(),['AA biosynthesis','FA synthesis','Heat shock'])

    def test_short_ring_labels_and_long_center_descriptions_are_independent(self):
        import re
        m=pd.DataFrame({'gene_id':['x','y'],'class':['Energy']*2,'subclass':['ATP']*2})
        df=pd.DataFrame({'gene_id':['x','y'],'log2FoldChange':[2.,-2.],'padj':[.01,.01]})
        keys=['File display '+str(i) for i in range(5)]
        summary,_=summarize([(key,df) for key in keys],m,.05,.5)
        codes={key:'T'+str(i+1) for i,key in enumerate(keys)}
        descriptions=dict(zip(keys,['post FB','After T/qS switch','20 min IFB','2 h IFB','6 h IFB']))
        fig=radial_figure(summary,ring_labels=codes,descriptions=descriptions)
        annotations={a.name:a for a in fig.layout.annotations if a.name}
        self.assertEqual(annotations['ring_badge_0'].text,'<b>T1</b>')
        self.assertEqual(re.sub('<[^>]+>','',annotations['ring_legend_0'].text),'T1: post FB')
        self.assertNotIn('post FB',annotations['ring_badge_0'].text)
        self.assertNotIn('File display',str([a.text for a in fig.layout.annotations]))
        self.assertGreater(annotations['ring_legend_heading'].y-annotations['ring_legend_0'].y,.8)
        self.assertEqual(annotations['ring_legend_0'].yanchor,'top')
        self.assertTrue(all(annotations['ring_legend_'+str(i)].y>annotations['ring_legend_'+str(i+1)].y for i in range(4)))
