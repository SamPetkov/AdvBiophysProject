"""Run: python -m unittest discover -s analysis/coupled_front -v."""
import unittest
from dataclasses import replace
import numpy as np
from scipy.integrate import solve_ivp
from model import Params, simulate, binding_step, ahead_decay_length

class ModelTests(unittest.TestCase):
    def test_binding_against_independent_ode(self):
        sites=np.array([.2,.3,.5]); b0=np.array([.04,.15,.1])
        total=.6; volume=.2; on=np.array([.04,.1,.25]); off=.07
        def rhs(t,b):
            return on*(total-b.sum())/volume*(sites-b)-off*b
        ref=solve_ivp(rhs,(0,2),b0,rtol=1e-12,atol=1e-13).y[:,-1]
        errors=[]
        for h in [.04,.02,.01]:
            b=b0.copy()
            for _ in range(round(2/h)):
                b,c=binding_step(b,sites,total,volume,on,off,h)
                self.assertAlmostEqual(float(b.sum()+volume*c),total,places=12)
            errors.append(float(np.max(np.abs(b-ref))))
        self.assertLess(errors[2],.55*errors[1])
        self.assertLess(errors[1],.55*errors[0])

    def test_no_affinity_cannot_localize_identical_unreplicated_sites(self):
        for injection in [0.,26.]:
            r=simulate(replace(Params(),affinity=0,injection=injection,n=135,dt=.05),times=(30.,45.))
            self.assertLess(max(abs(m['localized_excess']) for m in r['metrics']),1e-12)

    def test_closed_and_supplied_protein_and_load_budgets(self):
        for supply in [0.,1.]:
            r=simulate(replace(Params(),supply=supply,n=135,dt=.05),times=(30.,45.))
            self.assertLess(r['checks']['max_protein_error'],1e-11)
            self.assertLess(r['checks']['max_load_error'],1e-7)
            self.assertGreaterEqual(r['checks']['min_free'],0)
            for z in r['snapshots']:
                self.assertGreaterEqual(float(z['occupancy'].min()),0)
                self.assertLessEqual(float(z['occupancy'].max()),1)
                self.assertGreaterEqual(float(z['load'].min()),0)

    def test_uncoupled_load_length(self):
        p=replace(Params(),affinity=0,feedback_removal=0,n=810,dt=.0125)
        r=simulate(p,times=(45.,)); z=r['snapshots'][0]
        mask=(z['relative_kb']>20)&(z['relative_kb']<200)
        ell=-1/np.polyfit(z['relative_kb'][mask],np.log(z['load'][mask]),1)[0]
        exact=ahead_decay_length(p.diffusion,p.speed,p.basal_removal)
        self.assertLess(abs(ell/exact-1),.02)

    def test_feedback_and_mechanical_linearity(self):
        p=replace(Params(),n=135,dt=.05)
        a=simulate(p,times=(45.,))['metrics'][0]
        b=simulate(replace(p,feedback_removal=0),times=(45.,))['metrics'][0]
        self.assertLess(a['ahead_load'],b['ahead_load'])
        self.assertGreater(a['localized_excess'],0)
        self.assertAlmostEqual(a['ahead_proxy'],p.occupancy_gain*a['ahead_occ_response']-p.load_gain*a['ahead_load_response'],places=12)

    def test_invalid_parameters(self):
        for p in [replace(Params(),n=0),replace(Params(),dt=0),replace(Params(),eviction=2)]:
            with self.assertRaises(ValueError): simulate(p)
        with self.assertRaises(ValueError): simulate(Params(),times=(45.,30.))

if __name__=='__main__': unittest.main()
