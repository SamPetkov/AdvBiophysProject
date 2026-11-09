"""Adversarial reverse-proposal and sampled-sweep checks on a crowded pilot.

Dense checks supplement, rather than replace, the conservative analytical
distance bound. SciPy Rotation supplies an independent rotation construction.
"""
from pathlib import Path
import json
import numpy as np
from scipy.spatial.transform import Rotation
from closed_domain import crankshaft_proposal,minimum_clearance

ROOT=Path(__file__).resolve().parent


def main():
    source=ROOT/'results/closed_domain_angle025_20261109/configurations.npz'
    p=np.load(source)['n96_link-2_seed17_final'];radius=.0015;rng=np.random.default_rng(20261109);records=[]
    for case in range(48):
        i,j=sorted(rng.choice(len(p),2,replace=False))
        if j-i<2:continue
        angle=float(rng.uniform(-1,1));axis=p[j]-p[i];axis/=np.linalg.norm(axis)
        def raw_rotation(theta):
            q=p.copy();q[i+1:j]=p[i]+Rotation.from_rotvec(axis*theta).apply(p[i+1:j]-p[i]);return q
        q=raw_rotation(angle);actual=crankshaft_proposal(p,int(i),int(j),angle,radius)
        reverse=crankshaft_proposal(q,int(i),int(j),-angle,radius)
        symmetric=(actual is None)==(reverse is None)
        dense_min=None
        if actual is not None:
            dense_min=min(minimum_clearance(raw_rotation(f*angle)) for f in np.linspace(0,1,33))
            if not np.allclose(actual,q,rtol=0,atol=1e-12):raise ValueError('Rotation implementations disagree')
        records.append(dict(case=case,i=int(i),j=int(j),angle_rad=angle,accepted_by_screen=actual is not None,
                            forward_reverse_agree=symmetric,minimum_sampled_sweep_clearance=dense_min))
    result=dict(source_configuration=source.relative_to(ROOT).as_posix(),source_case='n96_link-2_seed17_final',radius=radius,
                trials=len(records),accepted=sum(r['accepted_by_screen'] for r in records),rejected=sum(not r['accepted_by_screen'] for r in records),
                all_passed=all(r['forward_reverse_agree'] and (r['minimum_sampled_sweep_clearance'] is None or r['minimum_sampled_sweep_clearance']>2*radius-1e-12) for r in records),
                scope='Metamorphic reverse screening and 33-point independent rotation sweep; numerical evidence, not a floating-point proof',records=records)
    out=ROOT/'results/closed_domain_angle025_20261109/sweep_audit.json';out.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps({k:v for k,v in result.items() if k!='records'},indent=2))
    if not result['all_passed']:raise SystemExit('Sweep audit failed')

if __name__=='__main__':main()
