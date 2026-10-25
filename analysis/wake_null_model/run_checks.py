"""Generate numerical checks and tables for the exact moving-force null."""
from pathlib import Path
import csv, json, platform, sys
import numpy as np
import scipy
from scipy.optimize import brentq
from model import Parameters, displacement, segment_strain, zero_crossing, extended_displacement, finite_difference_solution

ROOT=Path(__file__).resolve().parent
OUT=ROOT/'results'

def save_csv(name, rows):
    with (OUT/name).open('w', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)

def main():
    OUT.mkdir(exist_ok=True)
    lengths=[]
    for v in [6.5,13.,26.,52.,104.]:
        p=Parameters(v=v); a,b=p.lengths
        lengths.append(dict(speed_kb_min=v,ell_ahead_kb=a,ell_behind_kb=b,
                            recovered_D=v*a*b/(b-a),recovered_k=v/(b-a),
                            product=a*b,difference_over_speed=(b-a)/v))
    save_csv('single_field_widths.csv',lengths)
    # Specify an illustrative non-folding displacement amplitude, not fitted force.
    p=Parameters(); p=Parameters(J=8*p.q)
    profiles=[]
    for n in [10.,20.,40.,80.]:
        for x,e in zip(np.linspace(-400,250,1301),segment_strain(np.linspace(-400,250,1301),n,p)):
            profiles.append(dict(xi_kb=x,halfwidth_kb=n,relative_extension=float(e)))
    save_csv('aligned_segment_profiles.csv',profiles)
    ns=[20.,30.,40.,60.,80.];offsets=[-6.,9.];weights=[.2,.8]
    roots=[]; la,lb=p.lengths; slope=(la-lb)/(la+lb)
    n0=ns[0]
    def root(n):
        f=lambda x:float(extended_displacement(x+n,offsets,weights,p)-extended_displacement(x-n,offsets,weights,p))
        return brentq(f,max(offsets)-n,min(offsets)+n)
    r0=root(n0)
    for n in ns:
        roots.append(dict(halfwidth_kb=n,point_force_zero=zero_crossing(n,p),
            compact_force_zero=root(n),prediction_from_first_scale=r0+slope*(n-n0),
            held_out_scale=n!=n0))
    save_csv('zero_crossing_holdout.csv',roots)
    errors=[]
    for h in (2.,1.,.5):
        x,u=finite_difference_solution(p,dx=h)
        # Compare a geometric difference, too, not only the hidden displacement.
        stencil=int(round(20/h)); center=u[stencil:-stencil]
        En=(u[2*stencil:]-u[:-2*stencil])/40
        exact=segment_strain(x[stencil:-stencil],20,p)
        errors.append(dict(dx_kb=h,normalized_max_displacement_error=float(np.max(np.abs(u-displacement(x,p)))/(p.J/p.q)),
                           max_segment_strain_error=float(np.max(np.abs(En-exact)))))
    save_csv('bvp_refinement.csv',errors)
    (OUT/'run_record.json').write_text(json.dumps(dict(
        date='2026-10-25',python=sys.version.split()[0],numpy=np.__version__,scipy=scipy.__version__,
        original_derivation_source_head='291dbd959c20d0d8a87ea43df30ea96e8c7d7303',
        repo_head_before_literature_revision='2fbda90d7a50cdb7332d5ebc8ff62ec7903eafc9',
        biological_fit=False,new_whole_chromosome_MD=False,parameters=dict(D=2000.,k=.3,v=26.,U0=8.,c=1.),
        compact_source_offsets_kb=offsets,compact_source_weights=weights,
        zero_crossing_slope=slope,
        holdout_max_error_kb=max(abs(r['compact_force_zero']-r['prediction_from_first_scale']) for r in roots),
        notes=['All outputs are illustrative null-model calculations.','Held-out scales are synthetic, not experimental validation.','Boundary-value finite differences independently check the closed form.',
               'No subagents, paid API calls, or formal proof checker used.',
               'Processed HDF5 acquisition was retried and failed; no empirical data are imputed.']
        ),indent=2)+'\n')
    print(json.dumps(dict(widths=lengths,zeros=roots,refinement=errors),indent=2))

if __name__=='__main__':main()
