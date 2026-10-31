import csv,json,tempfile,unittest
from pathlib import Path
import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from benchmark import *

class TestStructuralComparison(unittest.TestCase):
    def setUp(self):
        self.profiles=load_profiles();self.templates=load_templates()
    def test_ten_source_profiles(self): self.assertEqual(len(self.profiles),10)
    def test_eight_templates(self): self.assertEqual(len(self.templates),8)
    def test_band_count(self): self.assertEqual(mask(GRID,(30,150)).sum(),13)
    def test_incomplete_band_rejected(self):
        with self.assertRaises(ValueError):mask(GRID,(30,330))
    def test_fork_straddling_rejected(self):
        with self.assertRaises(ValueError):check_bands((20,100),(200,300),500)
    def test_short_parent_rejected(self):
        with self.assertRaises(ValueError):check_bands((30,150),(200,300),320)
    def test_overlapping_bands_rejected(self):
        with self.assertRaises(ValueError):check_bands((30,200),(200,300),500)
    def test_75_min_excluded(self):
        with self.assertRaises(ValueError):frame_errors(self.profiles[45,'right'],self.profiles[75,'right'],np.zeros(len(GRID)))
    def test_constant_profiles(self):
        a=dict(half_parent=600,values=np.ones(len(GRID)));b=dict(half_parent=600,values=np.ones(len(GRID))*2)
        r=frame_errors(a,b,np.ones(len(GRID))*3)
        self.assertAlmostEqual(r['moving_frame_raw_rmse_pp'],100)
        self.assertAlmostEqual(r['same_genome_raw_rmse_pp'],100)
        self.assertAlmostEqual(r['moving_frame_adjusted_rmse_pp'],0)
    def test_adjusted_invariance_to_uniform_offset(self):
        a=self.profiles[45,'right'];b=dict(self.profiles[60,'right']);same=self.templates[45,60,'right']
        r=frame_errors(a,b,same);b['values']=b['values']+.4;q=frame_errors(a,b,same)
        self.assertAlmostEqual(r['same_genome_adjusted_rmse_pp'],q['same_genome_adjusted_rmse_pp'])
        self.assertNotAlmostEqual(r['same_genome_raw_rmse_pp'],q['same_genome_raw_rmse_pp'])
    def test_moving_synthetic(self):
        y=-np.exp(-GRID/70);a=dict(values=y,half_parent=600)
        r=frame_errors(a,a,np.zeros(len(GRID)))
        self.assertEqual(r['moving_frame_raw_rmse_pp'],0)
        self.assertGreater(r['same_genome_raw_rmse_pp'],0)
    def test_stationary_synthetic(self):
        y=np.sin(GRID/30);a=dict(values=np.cos(GRID/30),half_parent=600);b=dict(values=y,half_parent=600)
        r=frame_errors(a,b,y);self.assertEqual(r['same_genome_raw_rmse_pp'],0)
        self.assertGreater(r['moving_frame_raw_rmse_pp'],0)
    def test_nominal_right_frame_result(self):
        r=frame_errors(self.profiles[45,'right'],self.profiles[60,'right'],self.templates[45,60,'right'])
        self.assertAlmostEqual(r['moving_frame_adjusted_rmse_pp'],1.4432209777626965,places=10)
        self.assertAlmostEqual(r['same_genome_adjusted_rmse_pp'],4.405092268864296,places=10)
    def test_left_ranking_depends_on_background(self):
        r=frame_errors(self.profiles[45,'left'],self.profiles[60,'left'],self.templates[45,60,'left'])
        self.assertLess(r['moving_frame_raw_rmse_pp'],r['same_genome_raw_rmse_pp'])
        self.assertGreater(r['moving_frame_adjusted_rmse_pp'],r['same_genome_adjusted_rmse_pp'])
    def test_constant_box_average(self):
        assert_allclose(piecewise_linear_average([0,10,70,100],[3]*4,[30,50,70]),3)
    def test_linear_box_average(self):
        x=np.array([0,5,40,100]);assert_allclose(piecewise_linear_average(x,2*x+4,[30,60]),[64,124])
    def test_box_average_against_independent_quadrature(self):
        x=np.array([0,7,20,36,100.]);y=np.array([1,-3,2,7,3.])
        c=np.array([25.,55.,75.]);v=piecewise_linear_average(x,y,c)
        q=[quad(lambda z:np.interp(z,x,y),cc-20,cc+20,points=x[(x>cc-20)&(x<cc+20)],epsabs=1e-12)[0]/40 for cc in c]
        assert_allclose(v,q,rtol=1e-12,atol=1e-12)
    def test_box_does_not_extrapolate(self):
        with self.assertRaises(ValueError):piecewise_linear_average([0,100],[0,1],[10])
    def test_zero_width_rejected(self):
        with self.assertRaises(ValueError):piecewise_linear_average([0,100],[0,1],[50],0)
    def test_nonmonotone_grid_rejected(self):
        with self.assertRaises(ValueError):piecewise_linear_average([0,100,50],[0,1,2],[50])
    def test_exact_nonnegative_gain(self):
        self.assertAlmostEqual(fit_nonnegative_gain([1,2,3],[4,8,12]),4)
    def test_gain_boundary(self):self.assertEqual(fit_nonnegative_gain([1,2],[-1,-2]),0)
    def test_zero_predictor(self):self.assertEqual(fit_nonnegative_gain([0,0],[1,2]),0)
    def test_gain_rescaling(self):
        for scale in [1e-200,1e-80,1e80,1e200]:
            self.assertAlmostEqual(fit_nonnegative_gain(scale*np.array([1,2,3]),[4,8,12])*scale,4)
    def test_relative_baseline_zero_at_initial(self):
        x=np.arange(0,1001,5.);s=dict(x_kb=x,fork_kb=200,occupancy=.2+.3*x/1000)
        assert_allclose(occupancy_predictor(s,s),0,atol=1e-15)
    def test_uniform_occupancy_change_has_no_spatial_contrast(self):
        x=np.arange(0,1001,5.);s=dict(x_kb=x,fork_kb=200,occupancy=.2+.3*x/1000);t=dict(s);t['occupancy']=s['occupancy']+.1
        assert_allclose(occupancy_predictor(t,s),0,atol=1e-14)
    def test_unmatched_baseline_can_invent_shape(self):
        x=np.arange(0,1001,5.);s=dict(x_kb=x,fork_kb=200,occupancy=.2+.3*x/1000)
        self.assertGreater(np.max(abs(occupancy_predictor(s))),.01)
    def test_baseline_grid_mismatch_rejected(self):
        x=np.arange(0,1001,5.);s=dict(x_kb=x,fork_kb=200,occupancy=x/1000);t=dict(s);t['x_kb']=x+1
        with self.assertRaises(ValueError):occupancy_predictor(s,t)
    def test_training_gain_has_no_test_target_argument(self):
        x=np.linspace(-1,-.1,13);train=3*x
        g=fit_nonnegative_gain(x,train)
        for unused_test in [np.ones(13),np.zeros(13),np.ones(13)*100]:
            self.assertEqual(fit_nonnegative_gain(x,train),g)
    def test_source_extraction_rejects_wrong_bytes(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'wrong.csv';p.write_text('bad')
            with self.assertRaises(ValueError):extract_genome_templates(p,self.profiles,Path(d)/'out.csv')

if __name__=='__main__':unittest.main()
