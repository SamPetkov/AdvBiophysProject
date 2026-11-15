"""Exact finite-state checks and explicit physical scale bookkeeping."""
from fractions import Fraction
import json

import numpy as np

from common import OUT, write_csv, write_json


def main():
    # A full cyclic orbit with deliberately nonuniform Boltzmann weights.
    exact_weights = [Fraction(4,7),Fraction(2,7),Fraction(1,7)]
    observable = [Fraction(1),Fraction(2),Fraction(4)]
    exact_mean = sum(w*a for w,a in zip(exact_weights,observable))
    unweighted = sum(observable)/3
    weights = np.array([float(w) for w in exact_weights])
    a = np.array([float(v) for v in observable])
    transition = np.zeros((3,3))
    for i in range(3):
        for j in range(3):
            if i!=j:
                transition[i,j]=min(1.,weights[j]/weights[i])/3
        transition[i,i]=1.-transition[i].sum()
    flux = weights[:,None]*transition
    weighted = np.array([np.roll(weights,-k)@np.roll(a,-k) for k in range(3)])
    error = float(np.max(abs(flux-flux.T)))
    if error>1e-14 or not np.allclose(weighted,float(exact_mean),rtol=0,atol=1e-14):
        raise AssertionError('Finite-orbit detailed balance or estimator preservation failed')
    if exact_mean==unweighted:
        raise AssertionError('Fixture does not detect unweighted pooling')
    fixture = dict(exact_target_weights=[str(w) for w in exact_weights],observable=[str(v) for v in observable],
        exact_weighted_expectation=str(exact_mean),incorrect_unweighted_expectation=str(unweighted),
        unweighted_bias=str(unweighted-exact_mean),transition=transition.tolist(),
        detailed_balance_max_error=error,weighted_orbit_values=weighted.tolist(),
        marginal_variance_raw=float(weights@((a-float(exact_mean))**2)),
        marginal_variance_conditioned=float(weights@((weighted-float(exact_mean))**2)),passed=True)
    write_json(OUT/'finite_orbit_fixture.json',fixture)
    mappings=[]
    for description,L in [('Match bare duplex A=40 nm',40/.1),
                          ('Match toy quarter contour to 40 kb',4*40000*.34)]:
        for vertices in (48,96):
            mappings.append(dict(mapping=description,vertices=vertices,contour_nm=L,
                contour_bp=L/.34,quarter_contour_nm=L/4,quarter_contour_bp=L/(4*.34),
                bending_persistence_nm=.1*L,twist_persistence_nm=.2*L,
                bending_ratio_to_40nm=.1*L/40,twist_ratio_to_90nm=.2*L/90,
                edge_nm=L/vertices,edge_bp=L/(vertices*.34),
                toy_quarter_over_A=2.5,duplex_40kb_over_40nm=40000*.34/40))
    write_csv(OUT/'scale_mappings.csv',mappings)
    result=dict(status='passed',finite_orbit=fixture,scale_mappings=mappings,
                scope='Exact finite-state audit and units; no rod equilibrium inference.')
    write_json(OUT/'fixtures_summary.json',result)
    print(json.dumps(dict(status='passed',weighted_mean=str(exact_mean),naive_mean=str(unweighted),
                          detailed_balance_error=error,scale_rows=len(mappings))))


if __name__=='__main__':
    main()
