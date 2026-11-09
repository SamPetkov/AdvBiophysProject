"""Variational shape-family control, not an equilibrium phase diagram."""
from pathlib import Path
import csv
import json
import numpy as np
from closed_domain import polygon,writhe,bending_energy_kbt,twist_energy_kbt

ROOT=Path(__file__).resolve().parent


def main():
    out=ROOT/'results/closed_domain_landscape_20261109';out.mkdir(parents=True,exist_ok=True);rows=[]
    for n in [64,128,256]:
        t=np.arange(n)*2*np.pi/n
        for amplitude in np.linspace(0,.6,31):
            p=np.column_stack([(1+amplitude*np.cos(2*t))*np.cos(t),(1+amplitude*np.cos(2*t))*np.sin(t),amplitude*np.sin(2*t)])
            p/=polygon(p)[2].sum()
            for handedness in [-1,1]:
                q=p*np.array([1,1,handedness]);wr=writhe(q);bend=bending_energy_kbt(q,.1)
                row=dict(vertices=n,amplitude=float(amplitude),handedness=handedness,writhe=wr,bending_energy_kbt=bend)
                for link in [-2,0,2]:row[f'energy_link_{link}_kbt']=bend+twist_energy_kbt(1,.2,link,wr)
                rows.append(row)
    with (out/'landscape.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    summaries=[]
    for n in [64,128,256]:
        subset=[r for r in rows if r['vertices']==n]
        for link in [-2,0,2]:
            key=f'energy_link_{link}_kbt';best=min(subset,key=lambda r:r[key]);circle=next(r[key] for r in subset if r['amplitude']==0)
            summaries.append(dict(vertices=n,delta_lk=link,best_family_writhe=best['writhe'],best_amplitude=best['amplitude'],
                                  best_family_energy_kbt=best[key],circle_energy_kbt=circle,energy_difference_kbt=best[key]-circle))
    result=dict(scope='Prescribed smooth family with fixed total contour; variational upper bounds, not global minima, sampled equilibria or GapR predictions',
                reference='Achiral rod with L=1, Lk0=0, A/L=0.1, C/L=0.2',
                shape='r(t)=((1+a*cos(2t))*cos(t),(1+a*cos(2t))*sin(t),h*a*sin(2t)), then rescaled to polygon length 1',
                amplitudes=[0,.6],handedness=[-1,1],mesh_vertices=[64,128,256],summaries=summaries,
                interpretation='A lower-energy trial shape demonstrates an allowed energetic route; it is not an equilibrium or stability proof.')
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
