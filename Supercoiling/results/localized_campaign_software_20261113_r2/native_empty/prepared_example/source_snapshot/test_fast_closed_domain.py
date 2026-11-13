"""Independent scalar-kernel, swept-path and equal-time recording checks."""
import unittest
import numpy as np
from scipy.spatial.transform import Rotation

from closed_domain import (polygon,writhe,quadrature_writhe,
    bending_energy_kbt,minimum_clearance,segment_distances,crankshaft_proposal)
from fast_closed_domain import (advance,propose,geometric_components,
    _segment_distance,_segment_gauss,_pair_sweep)


def circle(n=32):
    angle=np.arange(n)*2*np.pi/n
    p=np.column_stack((np.cos(angle),np.sin(angle),np.zeros(n)))
    return p/polygon(p)[2].sum()


def warped(n=40):
    angle=np.arange(n)*2*np.pi/n
    p=np.column_stack(((2+.4*np.cos(3*angle))*np.cos(angle),
                      (2+.4*np.cos(3*angle))*np.sin(angle),.4*np.sin(3*angle)))
    return p/polygon(p)[2].sum()


def random_arrays(n,count,seed=20261110,angle=.4):
    rng=np.random.default_rng(seed)
    return (rng.integers(n,size=count),rng.integers(2,n-1,size=count),
            rng.uniform(-angle,angle,size=count),np.log(rng.random(count)))


class GeometryParity(unittest.TestCase):
    def test_independent_writhe_and_components(self):
        for p in (circle(32),warped(40),warped(40)*np.array([-1,1,1])):
            wr,eb,L,clear=geometric_components(p,.1)
            self.assertAlmostEqual(wr,writhe(p),places=11)
            self.assertAlmostEqual(wr,quadrature_writhe(p,20),places=10)
            self.assertAlmostEqual(eb,bending_energy_kbt(p,.1),places=11)
            self.assertAlmostEqual(L,polygon(p)[2].sum(),places=13)
            self.assertAlmostEqual(clear,minimum_clearance(p),places=13)

    def test_distance_limits_and_random_reference(self):
        p=np.array([0.,0,0]);p1=np.array([1.,0,0])
        q=np.array([.2,-5e-10,0]);q1=q+np.array([1.,1e-9,0])
        self.assertLess(_segment_distance(p,p1,q,q1),1e-14)
        rng=np.random.default_rng(81)
        for _ in range(80):
            p,p1,q,q1=rng.normal(size=(4,3))
            expected=segment_distances(p[None,:],(p1-p)[None,:],q[None,:],(q1-q)[None,:])[0]
            self.assertAlmostEqual(_segment_distance(p,p1,q,q1),expected,places=12)

    def test_near_crossing_signed_solid_angle(self):
        for h in [.5,.1,1e-6,-1e-6]:
            p=np.array([-.5,0,h]);p1=np.array([.5,0,h])
            q=np.array([0.,-.5,0]);q1=np.array([0.,.5,0])
            expected=4*np.arctan(.25/(h*np.sqrt(.5+h*h)))
            self.assertAlmostEqual(_segment_gauss(p,p1,q,q1),expected,places=9)


class SweptProposal(unittest.TestCase):
    def test_hidden_midmove_crossing_rejected(self):
        # Both endpoint segments clear the fixed segment. At half rotation
        # the radial segment crosses it exactly: endpoint sterics would fail.
        origin=np.zeros(3);axis=np.array([0.,0.,1.]);angle=np.pi/2
        radial=np.array([[.5,0.,0.],[1.5,0.,0.]])
        first=Rotation.from_rotvec(-axis*np.pi/4).apply(radial)
        last=Rotation.from_rotvec(axis*np.pi/4).apply(radial)
        fixed=np.array([[1.,-.2,0.],[1.,.2,0.]])
        self.assertGreater(_segment_distance(*first,*fixed),.1)
        self.assertGreater(_segment_distance(*last,*fixed),.1)
        for reverse in (False,True):
            a,b=(last,first) if reverse else (first,last)
            workspace=[np.empty(8) for _ in range(4)]+[np.empty(8,dtype=np.int64)]
            self.assertFalse(_pair_sweep(*a,*fixed,*b,origin,axis,
                -angle if reverse else angle,1.5,.02,6,*workspace))

    def test_wrapped_reverse_and_independent_sweep(self):
        p=circle();start=29;span=10;angle=.7;radius=.0015
        q=propose(p,start,span,angle,radius)
        self.assertIsNotNone(q)
        reverse=propose(q,start,span,-angle,radius)
        self.assertIsNotNone(reverse)
        np.testing.assert_allclose(reverse,p,atol=2e-14,rtol=0)
        np.testing.assert_allclose(polygon(q)[2],polygon(p)[2],atol=2e-14,rtol=0)
        indices=(start+np.arange(1,span))%len(p)
        axis=p[(start+span)%len(p)]-p[start];axis/=np.linalg.norm(axis)
        for f in np.linspace(0,1,33):
            intermediate=p.copy()
            intermediate[indices]=p[start]+Rotation.from_rotvec(axis*f*angle).apply(p[indices]-p[start])
            self.assertGreater(minimum_clearance(intermediate),2*radius)
        np.testing.assert_allclose(intermediate,q,atol=2e-14,rtol=0)

    def test_zero_depth_matches_original_nonwrapping_screen(self):
        p=warped(32);rng=np.random.default_rng(82)
        for _ in range(40):
            i=int(rng.integers(0,28));span=int(rng.integers(2,32-i));angle=float(rng.uniform(-.8,.8))
            if span>30:
                continue
            old=crankshaft_proposal(p,i,i+span,angle,.0015)
            new=propose(p,i,span,angle,.0015,max_depth=0)
            self.assertEqual(old is None,new is None)
            if old is not None:
                np.testing.assert_allclose(new,old,atol=2e-14,rtol=0)

    def test_dyadic_refinement_recovers_safe_moves(self):
        p=warped(32);rng=np.random.default_rng(90);recovered=0;accepted=0
        for _ in range(60):
            start=int(rng.integers(len(p)));span=int(rng.integers(2,len(p)-1));angle=float(rng.uniform(-1.5,1.5))
            coarse=propose(p,start,span,angle,.0015,max_depth=0)
            fine=propose(p,start,span,angle,.0015,max_depth=6)
            if coarse is not None:
                self.assertIsNotNone(fine)
            if fine is None:
                continue
            accepted+=1;recovered+=coarse is None
            reverse=propose(fine,start,span,-angle,.0015,max_depth=6)
            self.assertIsNotNone(reverse)
            np.testing.assert_allclose(reverse,p,atol=3e-14,rtol=0)
            indices=(start+np.arange(1,span))%len(p)
            axis=p[(start+span)%len(p)]-p[start];axis/=np.linalg.norm(axis)
            for f in np.linspace(0,1,17):
                intermediate=p.copy()
                intermediate[indices]=p[start]+Rotation.from_rotvec(axis*f*angle).apply(p[indices]-p[start])
                self.assertGreater(minimum_clearance(intermediate),.003)
        self.assertGreater(accepted,10)
        self.assertGreater(recovered,0)


class AdvanceChecks(unittest.TestCase):
    def test_regular_recording_includes_rejections(self):
        p=circle(16);count=103
        starts=np.zeros(count,dtype=np.int64);spans=np.full(count,4,dtype=np.int64)
        final,draws,counters=advance(p,.1,.2,2.,.0015,starts,spans,
            np.zeros(count),np.zeros(count),record_stride=10)
        self.assertEqual(draws.shape,(10,5))
        self.assertEqual(counters[0],0)
        self.assertEqual(counters[1],0)
        np.testing.assert_array_equal(final,p)
        np.testing.assert_array_equal(draws,np.tile(draws[0],(10,1)))

    def test_replay_chunks_and_geometric_invariants(self):
        p=circle(24);arrays=random_arrays(24,200)
        final,draws,counters=advance(p,.1,.2,2.,.0015,*arrays,record_stride=10)
        halfway,a,ca=advance(p,.1,.2,2.,.0015,*(x[:100] for x in arrays),record_stride=10)
        split,b,cb=advance(halfway,.1,.2,2.,.0015,*(x[100:] for x in arrays),record_stride=10)
        # Chunk restart recomputes its energy/contour and can change only roundoff.
        np.testing.assert_allclose(final,split,atol=1e-14,rtol=0)
        np.testing.assert_allclose(draws,np.vstack((a,b)),atol=2e-12,rtol=0)
        np.testing.assert_array_equal(counters,ca+cb)
        np.testing.assert_allclose(polygon(final)[2],polygon(p)[2],atol=2e-14,rtol=0)
        self.assertGreater(minimum_clearance(final),.003)
        self.assertAlmostEqual(draws[-1,0],writhe(final),places=10)
        self.assertAlmostEqual(draws[-1,2],bending_energy_kbt(final,.1),places=10)
        expected=np.linalg.norm(final-np.roll(final,-len(p)//4,axis=0),axis=1).mean()
        self.assertAlmostEqual(draws[-1,4],expected,places=12)

    def test_fixed_effective_delta_identity(self):
        p=circle(16);arrays=random_arrays(16,80)
        a=advance(p,.1,.2,2.-.75,.0015,*arrays,record_stride=10)
        b=advance(p,.1,.2,3.-1.75,.0015,*arrays,record_stride=10)
        for aa,bb in zip(a,b):
            np.testing.assert_array_equal(aa,bb)

    def test_rejects_wrong_measure_inputs(self):
        arrays=random_arrays(16,10)
        p=circle(16);p[1]*=1.01
        with self.assertRaises(ValueError):
            advance(p,.1,.2,2.,.0015,*arrays)
        p=circle(16)
        with self.assertRaises(ValueError):
            advance(p,.1,.2,2.,.1,*arrays)
        with self.assertRaises(ValueError):
            advance(p,.1,.2,2.,.0015,*arrays,record_stride=0)


if __name__=='__main__':
    unittest.main()
