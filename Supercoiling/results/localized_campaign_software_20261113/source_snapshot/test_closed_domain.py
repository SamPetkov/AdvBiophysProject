"""Independent geometry, topology and thermodynamic convention checks."""
import unittest
import numpy as np
from closed_domain import (writhe,linking,quadrature_writhe,minimum_clearance,
    segment_distances,bending_energy_kbt,twist_energy_kbt,torque_over_kbt,
    parallel_transport_twist,crankshaft_proposal,segment_gauss)


def reference_curve(n,kind='circle'):
    t=np.arange(n)*2*np.pi/n
    if kind=='circle':return np.column_stack([np.cos(t),np.sin(t),np.zeros(n)])
    if kind=='trefoil':return np.column_stack([(2+np.cos(3*t))*np.cos(2*t),(2+np.cos(3*t))*np.sin(2*t),np.sin(3*t)])
    return np.column_stack([(2+.4*np.cos(3*t))*np.cos(t),(2+.4*np.cos(3*t))*np.sin(t),.4*np.sin(3*t)])


class ClosedGeometry(unittest.TestCase):
    def test_planar_zero(self):
        for n in [16,32,64]:self.assertAlmostEqual(writhe(reference_curve(n)),0.,places=12)

    def test_independent_quadrature_and_signs(self):
        p=reference_curve(40,'warped');actual=writhe(p)
        self.assertGreater(abs(actual),.001)
        self.assertAlmostEqual(actual,quadrature_writhe(p,20),places=10)
        self.assertAlmostEqual(writhe(p*np.array([-1,1,1])),-actual,places=12)
        self.assertAlmostEqual(writhe(p[::-1]),actual,places=12)

    def test_rigid_motion_and_scale(self):
        p=reference_curve(48,'trefoil');rng=np.random.default_rng(18)
        rotation=np.linalg.qr(rng.normal(size=(3,3)))[0]
        if np.linalg.det(rotation)<0:rotation[:,0]*=-1
        self.assertAlmostEqual(writhe(p@rotation+np.array([4,-7,3])),writhe(p),places=11)
        self.assertAlmostEqual(writhe(p*100),writhe(p),places=11)

    def test_integer_ribbon_link_and_material_twist(self):
        n=128;t=np.arange(n)*2*np.pi/n;p=reference_curve(n);binormal=np.tile([0,0,-1.],(n,1))
        for turns in [-2,-1,0,1,2]:
            u=np.cos(turns*t)[:,None]*p+np.sin(turns*t)[:,None]*binormal
            self.assertAlmostEqual(linking(p,p+.05*u),turns,places=10)
            self.assertAlmostEqual(parallel_transport_twist(p,u),turns,places=11)

    def test_intersection_rejected(self):
        p=np.array([[-1,-1,0],[1,1,0],[-1,1,0],[1,-1,0]],float)
        with self.assertRaises(ValueError):writhe(p)

    def test_segment_distance_limits(self):
        p=np.array([[0,0,0.]]);u=np.array([[1,0,0.]])
        for q,v,want in [(np.array([[.5,-1,1.]]),np.array([[0,2,0.]]),1.),(np.array([[2,0,0.]]),u,1.),(np.array([[.5,-1,0.]]),np.array([[0,2,0.]]),0.)]:
            self.assertAlmostEqual(segment_distances(p,u,q,v)[0],want,places=12)
        self.assertGreater(minimum_clearance(reference_curve(16)),0.)

    def test_shallow_crossing(self):
        # A dot-product determinant loses this intersection by cancellation.
        p=np.array([[0.,0,0]]);u=np.array([[1.,0,0]])
        q=np.array([[.2,-5e-10,0]]);v=np.array([[1.,1e-9,0]])
        self.assertLess(segment_distances(p,u,q,v)[0],1e-14)

    def test_sweep_and_reverse(self):
        p=reference_curve(32,'warped');radius=.01
        q=crankshaft_proposal(p,2,25,.08,radius)
        self.assertIsNotNone(q)
        reverse=crankshaft_proposal(q,2,25,-.08,radius)
        np.testing.assert_allclose(reverse,p,rtol=0,atol=2e-14)
        np.testing.assert_allclose(np.linalg.norm(np.roll(q,-1,axis=0)-q,axis=1),np.linalg.norm(np.roll(p,-1,axis=0)-p,axis=1),rtol=1e-13)
        for angle in np.linspace(0,.08,17):
            intermediate=crankshaft_proposal(p,2,25,angle,0.)
            self.assertIsNotNone(intermediate)
            self.assertGreater(minimum_clearance(intermediate),2*radius)

    def test_near_crossing_solid_angle(self):
        for h in [.5,.1,1e-6,-1e-6]:
            expected=4*np.arctan(.25/(h*np.sqrt(.5+h*h)))
            actual=segment_gauss(np.array([[-.5,0,h]]),np.array([[1.,0,0]]),np.array([[0.,-.5,0]]),np.array([[0.,1.,0]]))[0]
            self.assertAlmostEqual(actual,expected,places=9)

    def test_polygon_subdivision_invariance(self):
        p=reference_curve(32,'trefoil');refined=np.empty((2*len(p),3))
        refined[::2]=p;refined[1::2]=(p+np.roll(p,-1,axis=0))/2
        self.assertAlmostEqual(writhe(p),writhe(refined),places=11)


class ClosedEnergy(unittest.TestCase):
    def test_circle_bending_refinement(self):
        exact=np.pi # A=R=1 -> E/kBT=pi
        errors=[abs(bending_energy_kbt(reference_curve(n),1)-exact) for n in [16,32,64,128]]
        self.assertTrue(all(b<a/3.9 for a,b in zip(errors,errors[1:])))

    def test_torque_turn_radian_conversion(self):
        L,C,N,wr=10.,2.,1.3,-.2;h=1e-5
        derivative=(twist_energy_kbt(L,C,N+h,wr)-twist_energy_kbt(L,C,N-h,wr))/(2*h)
        self.assertAlmostEqual(derivative,2*np.pi*torque_over_kbt(L,C,N,wr),places=8)

    def test_reference_and_null_limits(self):
        self.assertEqual(twist_energy_kbt(10,2,1,.2,.8),0.)
        self.assertEqual(twist_energy_kbt(10,2,2,0,1),twist_energy_kbt(10,2,1,0))
        self.assertEqual(twist_energy_kbt(10,2,1,.2),twist_energy_kbt(10,2,-1,-.2))
        for bad in [0.,-1.,np.nan]:
            with self.assertRaises(ValueError):twist_energy_kbt(bad,2,1,0)

    def test_dimensions_under_length_rescaling(self):
        p=reference_curve(64,'warped')
        self.assertAlmostEqual(bending_energy_kbt(p,2),bending_energy_kbt(p*100,200),places=12)
        self.assertEqual(twist_energy_kbt(10,2,1,.2),twist_energy_kbt(1000,200,1,.2))

if __name__=='__main__':unittest.main()
