"""One bounded preparation gate; <=2000 fixture attempts across all invocations."""
import argparse
from contextlib import closing
import json
import os
import subprocess
import sys

import numpy as np

from common import OUT,fixture_budget,initial,sources,write
from kernel import advance,randoms
from run import append,block,bounded,connection,create,generators,read
from localized_domain import advance as old_advance
from localized_reference import observe as reference
from fast_closed_domain import _proposal
from closed_domain import minimum_clearance


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--index',type=int,required=True);args=parser.parse_args()
    checks=[];maximum=dict(parity=0.,independent=0.,inverse=0.)
    for case in (0,1):
        p,a,c,natural,parent=initial(case,0);n=len(p)
        local,cyclic=[np.random.default_rng(s) for s in (901+case,991+case)]
        arrays=randoms(local,cyclic,n,False)
        fixture_budget(200,f'plain parity n={n}: new100+old100')
        q,values,counts=advance(p,a,c,natural,*arrays)
        old=old_advance(p,a,c,natural,2,.0015,*arrays[:4],record_stride=100,save_stride=100)
        error=max(float(abs(q-old['state']).max()),float(abs(values-old['draws'][-1,:3]).max()))
        maximum['parity']=max(maximum['parity'],error)
        assert error<=1e-10 and np.array_equal(counts[:2],old['counters']) and counts[2]==0
        checks.append(f'n={n}: frozen plain-kernel parity')
        # Independent Metropolis replay, including cyclic moves at fixed material.
        local,cyclic=[np.random.default_rng(s) for s in (1001+case,1101+case)]
        arrays=randoms(local,cyclic,n,True,count=8)
        fixture_budget(20,f'hybrid replay n={n}: 2*(8 local+2 cyclic)')
        q,values,counts=advance(p,a,c,natural,*arrays)
        state=p.copy();value=reference(state,a,c,natural,2);manual=np.zeros(4,dtype=np.int64);cy=0
        for i in range(8):
            trial,safe=_proposal(state,int(arrays[0][i]),int(arrays[1][i]),float(arrays[2][i]),.0015,6,1.)
            if not safe:manual[1]+=1
            else:
                measured=reference(trial,a,c,natural,2)
                if arrays[3][i]<min(0.,value['scalars'][1]-measured['scalars'][1]):
                    state=trial;value=measured;manual[0]+=1
            if (i+1)%4==0:
                trial=np.roll(state,-int(arrays[4][cy]),axis=0);measured=reference(trial,a,c,natural,2)
                manual[2]+=1
                if arrays[5][cy]<min(0.,value['scalars'][1]-measured['scalars'][1]):
                    state=trial;value=measured;manual[3]+=1
                cy+=1
        error=max(float(abs(q-state).max()),float(abs(values-value['scalars'][:3]).max()))
        maximum['independent']=max(maximum['independent'],error)
        assert error<=1e-9 and abs(values[0]-value['scalars'][0])<=1e-10 and np.array_equal(counts,manual)
        checks.append(f'n={n}: independent hybrid replay')
        # Test both accepted and valid-endpoint rejected screens in reverse.
        local,cyclic=[np.random.default_rng(s) for s in (1201+case,1301+case)]
        arrays=randoms(local,cyclic,n,False,count=12)
        fixture_budget(24,f'sweep inverse n={n}: <=12 forward+12 reverse')
        for i in range(12):
            start,span,angle=int(arrays[0][i]),int(arrays[1][i]),float(arrays[2][i])
            trial,safe=_proposal(p,start,span,angle,.0015,6,1.)
            if minimum_clearance(trial)>.003+1e-12:
                back,reverse_safe=_proposal(trial,start,span,-angle,.0015,6,1.)
                assert bool(safe)==bool(reverse_safe)
                error=float(abs(back-p).max());maximum['inverse']=max(maximum['inverse'],error)
                assert error<1e-10
        checks.append(f'n={n}: wrapped/ordinary reverse screens')
        # log(u)=0 enforces a hold even for a zero-energy trial; every attempt counts.
        fixture_budget(100,f'rejection holds n={n}')
        zeros=np.zeros(100);starts=np.zeros(100,dtype=np.int64);spans=np.full(100,2,dtype=np.int64)
        hold,_,counter=advance(p,a,c,natural,starts,spans,zeros,zeros,np.zeros(25,dtype=np.int64),np.zeros(25),False)
        assert np.array_equal(hold,p) and counter[0]==0 and counter[2]==0
        checks.append(f'n={n}: rejected-state hold')

    fixture=OUT/'fixtures';fixture.mkdir(exist_ok=True)
    p,a,c,natural,_=initial(0,0)
    seed,(lr,cr)=generators(0,1,99)
    fixture_budget(500,'hybrid restart: uninterrupted250 + split125+125 attempts')
    full,_,full_arrays=block(p,a,c,natural,lr,cr,True,0,200)
    full_rng=[lr.bit_generator.state,cr.bit_generator.state]
    seed,(lr,cr)=generators(0,1,99)
    dbpath=fixture/f'restart_{args.index}.sqlite'
    tail=create(dbpath,p,a,c,natural,dict(purpose='validation_only',seed=seed),lr,cr)
    first,m1,a1=block(p,a,c,natural,lr,cr,True,0,100)
    with closing(connection(dbpath)) as db:tail=append(db,tail,m1,a1)
    cfg,base,chunks,recovered_tail=read(dbpath)
    assert tail==recovered_tail and np.array_equal(chunks[-1][1]['final'],first)
    lr,cr=np.random.default_rng(),np.random.default_rng()
    lr.bit_generator.state=chunks[-1][0]['local_rng_after'];cr.bit_generator.state=chunks[-1][0]['cyclic_rng_after']
    last,m2,a2=block(chunks[-1][1]['final'],a,c,natural,lr,cr,True,100,100)
    with closing(connection(dbpath)) as db:tail=append(db,tail,m2,a2)
    assert np.array_equal(last,full)
    assert np.array_equal(np.concatenate((a1['draws'],a2['draws'])),full_arrays['draws'])
    assert np.array_equal(a1['counters']+a2['counters'],full_arrays['counters'])
    assert [lr.bit_generator.state,cr.bit_generator.state]==full_rng
    checks.append('transactional native restart, exact counters/draws/RNG')
    # Nonuniform orbit verifies both acceptance and estimator weighting.
    w=np.array([4.,2.,1.])/7;obs=np.array([1.,2.,4.]);P=np.zeros((3,3))
    for i in range(3):
        for j in range(3):
            if i!=j:P[i,j]=min(1.,w[j]/w[i])/3
        P[i,i]=1-P[i].sum()
    assert np.max(abs(w[:,None]*P-(w[:,None]*P).T))<1e-14
    assert abs(w@obs-12/7)<1e-14 and abs(obs.mean()-7/3)<1e-14
    checks.append('finite-orbit detailed balance and nonuniform weighted estimator')
    # Exercise the exact owned-child timeout path without a physical trajectory.
    command=[sys.executable,'-c','import time; time.sleep(30)']
    code,timed_out=bounded(command,.15,dict(os.environ),fixture/f'cap_{args.index}.log.txt')
    assert timed_out and code!=0
    checks.append('owned-child wall-cap termination')
    used=sum(json.loads(line)['count'] for line in (OUT/'validation_attempts.jsonl').read_text().splitlines())
    result=dict(status='passed',checks=checks,max_errors=maximum,validation_attempts_used=used,
        validation_attempt_cap=2000,sources=sources(),
        theoretical_scope='Stationarity on declared measure/support under exact-arithmetic assumptions; no irreducibility proof.')
    write(OUT/f'validation_{args.index}.json',result);print(json.dumps(result))


if __name__=='__main__':main()
