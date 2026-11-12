"""Hamiltonian-slot exchange for the existing dimensionless closed-ring model.

The baseline slot is effective linking 2; auxiliary references aid numerical
sampling and are not protein kinetics. All slots share one hard support.
"""
from __future__ import annotations
import time
import numpy as np
from fast_closed_domain import advance, geometric_components
from run_sampling_campaign import proposals

FIELDS=['writhe','energy_kbt','bending_energy_kbt','rg','mean_chord_quarter']


def log_exchange_ratio(u_i_x_i,u_j_x_j,u_i_x_j,u_j_x_i):
    values=np.asarray([u_i_x_i,u_j_x_j,u_i_x_j,u_j_x_i],dtype=float)
    if not np.isfinite(values).all():raise ValueError('Nonfinite exchange energies')
    return float((values[0]+values[1])-(values[2]+values[3]))


def observe(p,A,C,delta,radius):
    wr,bend,L,clearance=geometric_components(p,A)
    p=np.asarray(p);lengths=np.linalg.norm(np.roll(p,-1,axis=0)-p,axis=1)
    if len(p)%4 or np.max(np.abs(lengths-lengths.mean()))>1e-9*lengths.mean():
        raise ValueError('An equilateral quarter-chord polygon is required')
    if not np.isfinite([C,delta,radius]).all() or C<=0 or radius<0 or clearance<=2*radius+1e-12*L:
        raise ValueError('Invalid material or polygon clearance')
    rg=float(np.sqrt(np.mean(np.sum((p-p.mean(axis=0))**2,axis=1))))
    chord=float(np.mean(np.linalg.norm(p-np.roll(p,-len(p)//4,axis=0),axis=1)))
    energy=bend+2*np.pi**2*C/L*(delta-wr)**2
    return np.array([wr,energy,bend,rg,chord]),np.array([wr,bend,L])


def swap_round(states,deltas,walkers,rng,A,C,radius,parity=None):
    """Symmetric random-parity disjoint neighbour swaps on the product target."""
    if len(states)!=len(deltas) or len(walkers)!=len(states):raise ValueError('Slot inventory differs')
    if len({np.asarray(p).shape for p in states})!=1 or sorted(walkers.tolist())!=list(range(len(states))):
        raise ValueError('Slots must share geometry shape and unique walker identities')
    if parity is None:parity=int(rng.integers(0,2))
    if parity not in (0,1):raise ValueError('Parity must be zero or one')
    rows=[];components=[]
    for p,delta in zip(states,deltas):
        row,component=observe(p,A,C,delta,radius);rows.append(row);components.append(component)
    rows=np.asarray(rows);components=np.asarray(components);events=[]
    if np.max(np.abs(components[:,2]-components[0,2]))>1e-10*components[0,2]:
        raise ValueError('Slots must share the same contour support')
    for i in range(parity,len(states)-1,2):
        j=i+1
        wi,bi,li=components[i];wj,bj,lj=components[j]
        cross_i=bj+2*np.pi**2*C/lj*(deltas[i]-wj)**2
        cross_j=bi+2*np.pi**2*C/li*(deltas[j]-wi)**2
        energies=np.array([rows[i,1],rows[j,1],cross_i,cross_j])
        ratio=log_exchange_ratio(*energies)
        logu=float(np.log(max(float(rng.random()),np.finfo(float).tiny)))
        accepted=bool(logu<min(0.,ratio))
        events.append(dict(pair=[i,j],accepted=accepted,log_ratio=ratio,log_uniform=logu,
                           energies=energies,components=components[[i,j]].copy(),
                           walkers_before=walkers[[i,j]].copy()))
        if accepted:
            states[i],states[j]=states[j],states[i]
            walkers[i],walkers[j]=int(walkers[j]),int(walkers[i])
            rows[[i,j]]=rows[[j,i]]
            rows[i,1],rows[j,1]=cross_i,cross_j
            components[[i,j]]=components[[j,i]]
    return rows,events


def stage(states,deltas,proposal_rngs,swap_rng,walkers,steps,*,A=.1,C=.2,
          radius=.0015,block=100,stride=50,snapshot_stride=1000,max_depth=6,
          exchange=False,deadline=float('inf'),checkpoint=None):
    """Record slot observations after all updates due at their proposal index.

    Swaps occur after the final local draw in a block, which is overwritten
    with the post-swap state. Rejected local moves/swaps remain observations.
    Deadline checks only occur before complete all-slot rounds.
    """
    if block%stride or snapshot_stride%block or steps%block or steps<0:
        raise ValueError('Incompatible fixed schedules')
    states=[np.array(p,dtype=np.float64,copy=True) for p in states]
    deltas=np.asarray(deltas,dtype=float);walkers=np.array(walkers,dtype=np.int64,copy=True)
    nslots=len(states);n=len(states[0])
    if len(deltas)!=nslots or any(p.shape!=states[0].shape for p in states):
        raise ValueError('Incompatible slot states or Hamiltonian inventory')
    if len(proposal_rngs)!=nslots or sorted(walkers.tolist())!=list(range(nslots)):
        raise ValueError('Invalid RNG/walker inventory')
    for p,d in zip(states,deltas):observe(p,A,C,d,radius)
    blocks=[];labels=[];frames=[];frame_steps=[];events=[]
    counts=np.zeros((nslots,2),dtype=np.int64);done=0;compute_seconds=0.;last_checkpoint=-1
    def result():
        draws=np.concatenate(blocks,axis=1) if blocks else np.empty((nslots,0,5))
        ids=np.concatenate(labels,axis=0) if labels else np.empty((0,nslots),dtype=np.int64)
        saved=np.asarray(frames) if frames else np.empty((0,nslots,n,3))
        return dict(states=np.asarray(states),walkers=walkers.copy(),draws=draws,walker_draws=ids,
                    steps=np.arange(stride,done+1,stride,dtype=np.int64),frames=saved,
                    frame_steps=np.asarray(frame_steps,dtype=np.int64),events=events.copy(),
                    counts=counts.copy(),completed=done,compute_seconds=compute_seconds)
    while done<steps and time.monotonic()<deadline:
        begin=time.perf_counter();local=[]
        for slot in range(nslots):
            p,draws,counters=advance(states[slot],A,C,deltas[slot],radius,
                *proposals(proposal_rngs[slot],n,block),record_stride=stride,max_depth=max_depth)
            states[slot]=p;local.append(draws);counts[slot]+=np.asarray(counters,dtype=np.int64)[:2]
        local=np.asarray(local)
        ids=np.repeat(walkers[None],block//stride,axis=0)
        done+=block
        if exchange:
            after,attempts=swap_round(states,deltas,walkers,swap_rng,A,C,radius)
            local[:,-1,:]=after
            ids[-1]=walkers
            for event in attempts:event['step']=done
            events.extend(attempts)
        blocks.append(local);labels.append(ids)
        if done%snapshot_stride==0:
            frames.append(np.asarray(states).copy());frame_steps.append(done)
        compute_seconds+=time.perf_counter()-begin
        if checkpoint is not None and done%snapshot_stride==0:
            checkpoint(result());last_checkpoint=done
    final=result()
    if checkpoint is not None and last_checkpoint!=done:checkpoint(final)
    return final
