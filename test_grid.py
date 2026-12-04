import io,json,zipfile
from pathlib import Path
import unittest
import numpy as np,pandas as pd
from pandas.testing import assert_frame_equal
from rnaseq.data import load_results
from rnaseq.grid import dimensions,sample_panels,comparison_panel,build_grid,selection_bundle,figure_bytes
ROOT=Path(__file__).resolve().parents[1]
class GridTests(unittest.TestCase):
    def matrix(self):return pd.DataFrame({'a':[1.,10.,20.],'b':[2.,30.,50.],'c':[4.,50.,90.]},index=['g1','g2','g3'])
    def test_equal_cells_and_adaptive_height(self):
        matrix=self.matrix();panels=sample_panels(matrix,list(matrix),{'a':'First','b':'Second','c':'Third'},['g1','g2'])
        individual,grid,d=build_grid(panels,2,1200,400)
        self.assertEqual(d['rows'],2);self.assertEqual(d['height'],930)
        self.assertEqual({(p.figure.layout.width,p.figure.layout.height) for p in individual},{(600,400)})
        self.assertEqual(grid.layout.xaxis.domain,grid.layout.xaxis3.domain)
        self.assertAlmostEqual(grid.layout.xaxis.domain[1]-grid.layout.xaxis.domain[0],grid.layout.xaxis2.domain[1]-grid.layout.xaxis2.domain[0])
        self.assertIsNotNone(grid.layout.yaxis.range)
        self.assertEqual(grid.layout.yaxis.range,grid.layout.yaxis2.range)
        self.assertGreater(grid.layout.yaxis.range[1],np.log2(51))
        self.assertLess(dimensions(1,1)['height'],dimensions(3,2)['height'])
    def test_selection_order_labels_and_data_preserved(self):
        m=self.matrix();before=m.copy()
        panels=sample_panels(m,['c','a'],{'c':'Late','a':'Early'},['g3','g1'],log=False)
        self.assertEqual([p.label for p in panels],['Late','Early'])
        self.assertEqual(panels[0].data.gene_id.tolist(),['g3','g1'])
        self.assertEqual(panels[0].data.plotted_value.tolist(),[90.,4.])
        assert_frame_equal(m,before)
    def test_histograms_share_bins_and_percentages(self):
        panels=sample_panels(self.matrix(),['a','c'],{},kind='Distribution')
        np.testing.assert_allclose(panels[0].data.bin_left,panels[1].data.bin_left)
        for p in panels:self.assertAlmostEqual(p.data.percent_of_genes.sum(),100.)
    def test_comparison_raw_pvalue_does_not_overwrite_source_fdr(self):
        r=load_results(ROOT/'examples/results.csv');before=r.data.copy()
        p=comparison_panel(r,'id','Title','Volcano',alpha=.02,metric='pvalue')
        self.assertTrue(p.data.padj.eq(.03).all());self.assertTrue(p.data.selected_evidence_value.eq(.01).all())
        assert_frame_equal(r.data,before)
        individual,grid,d=build_grid([p,p],2)
        self.assertEqual(len(grid.layout.shapes),6)
        self.assertIsNotNone(grid.layout.xaxis.range)
        self.assertEqual(grid.layout.xaxis.range,grid.layout.xaxis2.range)
        self.assertLessEqual(grid.layout.yaxis.range[0],0)
    def test_selection_zip_has_each_plot_and_grid_and_correct_labels(self):
        panels=sample_panels(self.matrix(),['a','c'],{'a':'../same label','c':'../same label'},['g1'])
        panels,grid,d=build_grid(panels,2)
        content=selection_bundle(panels,grid,d)
        with zipfile.ZipFile(io.BytesIO(content)) as z:
            self.assertIsNone(z.testzip());names=z.namelist()
            self.assertIn('selection_grid.html',names)
            self.assertEqual(len([n for n in names if n.endswith('_data.csv')]),2)
            self.assertFalse(any(n.startswith('../') for n in names))
            manifest=json.loads(z.read('selection_settings.json'))
            self.assertEqual([p['key'] for p in manifest['panels']],['sample:a','sample:c'])
            self.assertEqual(len([n for n in names if n.endswith('.html')]),3)
    def test_large_png_is_rejected_before_rendering(self):
        panels=sample_panels(self.matrix(),['a','b','c'],{},['g1'])
        panels,grid,d=build_grid(panels,1,2400,800)
        with self.assertRaisesRegex(ValueError,'pixels'):figure_bytes(grid,'png',600)
    def test_empty_and_missing_selection_are_explained(self):
        with self.assertRaises(ValueError):sample_panels(self.matrix(),[],{},['g1'])
        with self.assertRaises(ValueError):sample_panels(self.matrix(),['absent'],{},['g1'])
        with self.assertRaises(ValueError):dimensions(0,1)
        with self.assertRaisesRegex(ValueError,'Too many columns'):dimensions(4,4,800)

    def test_fixed_canvas_shrinks_equal_panels_as_selection_grows(self):
        p=sample_panels(self.matrix(),['a','b','c'],{},['g1'])
        few,_,a=build_grid(p[:1],1,1200,canvas_height=1000)
        many,grid,b=build_grid(p,2,1200,canvas_height=1000)
        self.assertEqual(a['height'],b['height'])
        self.assertGreater(few[0].figure.layout.height,many[0].figure.layout.height)
        self.assertEqual({x.figure.layout.height for x in many},{435})
        with self.assertRaisesRegex(ValueError,'Too many rows'):dimensions(20,1,1200,canvas_height=900)

    def test_responsive_six_columns_fit_one_canvas(self):
        from copy import deepcopy
        panels=sample_panels(self.matrix(),['a','b','c'],{},['g1'])
        panels+=deepcopy(panels)
        individual,grid,d=build_grid(panels,6,width=1200,panel_height=280,fit_to_page=True)
        self.assertEqual(d['columns'],6);self.assertEqual(d['width'],1200)
        self.assertEqual(d['panel_width'],200)
        self.assertTrue(grid.layout.autosize)
        self.assertEqual(len({p.figure.layout.width for p in individual}),1)
