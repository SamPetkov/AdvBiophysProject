"""Bounded geometry/energy benchmarks and optional Metropolis execution pilot.

No seconds/minutes are assigned to Monte Carlo moves. No equilibrium,
plectoneme phase boundary, bare-DNA calibration or GapR inference is claimed.
"""
from pathlib import Path
import argparse
import csv
from datetime import datetime,timezone
import hashlib
import json
import time
import numpy as np
from closed_domain import (polygon,writhe,linking,minimum_clearance,quadrature_writhe,
    parallel_transport_twist,bending_energy_kbt,twist_energy_kbt,crankshaft_proposal)

ROOT=Path(__file__).resolve().parent


def curve(n,warped=False):
    t=np.arange(n)*2*np.pi/n
    if warped:return np.column_stack([(2+.4*np.cos(3*t))*np.cos(t),(2+.4*np.cos(3*t))*np.sin(t),.4*np.sin(3*t)])
    return np.column_stack([np.cos(t),np.sin(t),np.zeros(n)])


def geometry_benchmarks():
    rows=[]
    for n in [16,32,64,128,256,512]:
        p=curve(n);e=bending_energy_kbt(p,1)
        rows.append(dict(vertices=n,circle_bending_kbt=e,circle_bending_error=abs(e-np.pi),circle_wr=writhe(p)))
    frames=[]
    for n in [32,64,128,256,512]:
        p=curve(n,True);_,edges,lengths=polygon(p);t=edges/lengths[:,None]
        t=t+np.roll(t,1,axis=0);t/=np.linalg.norm(t,axis=1)[:,None]
        u=np.tile([0.,0,1],(n,1));u-=np.sum(u*t,axis=1)[:,None]*t;u/=np.linalg.norm(u,axis=1)[:,None]
        wr=writhe(p);tw=parallel_transport_twist(p,u);lk=linking(p,p+.03*u)
        frames.append(dict(vertices=n,writhe=wr,material_twist=tw,linking=lk,link_twist_writhe_residual=lk-wr-tw))
    p=curve(40,True);exact=writhe(p)
    quadrature=[dict(order=k,value=quadrature_writhe(p,k),error=abs(quadrature_writhe(p,k)-exact)) for k in [4,8,16,32]]
    passed=all(abs(x['circle_wr'])<1e-10 for x in rows)
    passed &= all(b['circle_bending_error']<a['circle_bending_error']/3.9 for a,b in zip(rows,rows[1:]))
    passed &= all(abs(b['link_twist_writhe_residual'])<abs(a['link_twist_writhe_residual'])/3.5 for a,b in zip(frames,frames[1:]))
    passed &= quadrature[-1]['error']<1e-10
    return dict(circle_refinement=rows,material_frame_refinement=frames,independent_quadrature=quadrature,all_passed=bool(passed))


def sample(n,delta_lk,seed,steps,deadline,angle_bound=.05):
    p=curve(n);p/=polygon(p)[2].sum();initial=p.copy();initial_lengths=polygon(p)[2]
    # Arbitrary reference length unit: L=1, L/A=10, C/A=2. Not fitted DNA.
    A=.1;C=.2;L=initial_lengths.sum();radius=.0015
    if minimum_clearance(p)<=2*radius:raise ValueError('Initial geometry violates clearance')
    def energy(q,wr):
        return bending_energy_kbt(q,A)+(0. if delta_lk is None else twist_energy_kbt(L,C,delta_lk,wr))
    rng=np.random.default_rng(seed);wr=writhe(p);e=energy(p,wr);accepted=0;sweep_rejects=0;rows=[]
    start=time.perf_counter()
    def record(step):
        rows.append(dict(step=step,writhe=wr,energy_kbt=e,minimum_clearance=minimum_clearance(p),accepted=accepted,sweep_rejections=sweep_rejects))
    record(0)
    completed=0
    for step in range(1,steps+1):
        if step%25==0 and time.perf_counter()>deadline:break
        completed=step
        i,j=sorted(rng.choice(n,2,replace=False))
        # A null adjacent-endpoint proposal is still a Markov-chain step.
        # Preserve the original RNG stream but never skip a scheduled record.
        if j-i>=2:
            q=crankshaft_proposal(p,int(i),int(j),rng.uniform(-angle_bound,angle_bound),radius)
            if q is None:sweep_rejects+=1
            else:
                trial_wr=writhe(q,check_clearance=False);trial_e=energy(q,trial_wr)
                if np.log(rng.random())<min(0.,e-trial_e):
                    p=q;wr=trial_wr;e=trial_e;accepted+=1
        if step%50==0:record(step)
    if rows[-1]['step']!=completed:record(completed)
    bond_error=float(np.max(abs(polygon(p)[2]-initial_lengths)))
    if bond_error>1e-11*L or minimum_clearance(p)<2*radius-1e-11*L:raise ValueError('Geometric invariant failed')
    return dict(vertices=n,delta_lk=delta_lk,linking_ensemble='nicked_zero_torque' if delta_lk is None else 'fixed_integer_linking_reference_Lk0_zero',seed=seed,
                requested_steps=steps,completed_steps=completed,accepted=accepted,sweep_rejections=sweep_rejects,
                wall_seconds=time.perf_counter()-start,max_bond_length_error=bond_error,
                A_over_L=A/L,C_over_L=C/L,radius_over_L=radius/L,proposal_angle_bound_rad=angle_bound,
                initial_writhe=rows[0]['writhe'],final_writhe=wr,
                rows=rows,initial=initial,final=p)


def write_json(path,value):path.write_text(json.dumps(value,indent=2)+'\n',encoding='utf-8',newline='\n')


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--sample',action='store_true')
    parser.add_argument('--steps',type=int,default=2000);parser.add_argument('--max-seconds',type=float,default=600)
    parser.add_argument('--proposal-angle',type=float,default=.05)
    parser.add_argument('--vertices',type=int,nargs='+',choices=[48,96,192],default=[48,96])
    parser.add_argument('--links',nargs='+',choices=['-2','0','2','nicked'],default=['-2','0','2','nicked'])
    parser.add_argument('--output',type=Path,default=ROOT/'results/closed_domain_20261109')
    args=parser.parse_args()
    if not 1<=args.steps<=10000 or not 1<=args.max_seconds<=600 or not 0<args.proposal_angle<=.5:raise ValueError('Initial benchmark cap exceeded')
    args.output.mkdir(parents=True,exist_ok=True);start=time.perf_counter()
    record=dict(started_utc=datetime.now(timezone.utc).isoformat(),status='geometry_energy_control_not_calibrated_DNA',
                source_sha256={f:hashlib.sha256((ROOT/f).read_bytes()).hexdigest() for f in ['closed_domain.py','run_closed_domain.py']},
                model='Homogeneous achiral inextensible polygon with fast-equilibrated twist; reference Lk0=0',
                sampling_scope='Metropolis move count has no biological time; bounded execution and invariants only, no equilibrium/convergence claim',
                geometry=geometry_benchmarks(),sample_runs=[])
    write_json(args.output/'receipt.json',record)
    if not record['geometry']['all_passed']:raise SystemExit('Geometry benchmark failed')
    arrays={};trace=[]
    if args.sample:
        deadline=start+args.max_seconds
        for n in args.vertices:
            for link in args.links:
                delta_lk=None if link=='nicked' else int(link)
                for seed in [17,37]:
                    if time.perf_counter()>deadline:break
                    r=sample(n,delta_lk,seed,args.steps,deadline,args.proposal_angle);name=f'n{n}_link{delta_lk}_seed{seed}'
                    arrays[name+'_initial']=r.pop('initial');arrays[name+'_final']=r.pop('final')
                    trace.extend(dict(case=name,**row) for row in r.pop('rows'))
                    record['sample_runs'].append(r);record['wall_seconds']=time.perf_counter()-start
                    write_json(args.output/'receipt.json',record)
                    print(json.dumps(r),flush=True)
        np.savez_compressed(args.output/'configurations.npz',**arrays)
        if trace:
            with (args.output/'traces.csv').open('w',encoding='utf-8',newline='') as f:
                writer=csv.DictWriter(f,list(trace[0]),lineterminator='\n');writer.writeheader();writer.writerows(trace)
        record['all_requested_pilots_completed']=len(record['sample_runs'])==len(args.vertices)*len(args.links)*2 and all(x['completed_steps']==args.steps for x in record['sample_runs'])
    record['wall_seconds']=time.perf_counter()-start
    write_json(args.output/'receipt.json',record)
    print(json.dumps({k:v for k,v in record.items() if k not in ['geometry','sample_runs']},indent=2))

if __name__=='__main__':main()
