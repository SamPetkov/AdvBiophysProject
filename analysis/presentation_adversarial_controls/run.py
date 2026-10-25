"""Regenerate model-control tables. Inputs are attributed group means, not paired tethers."""
from pathlib import Path
import csv,json,hashlib,itertools,platform
import numpy as np, scipy
from model import wlc_observables,projected_ratio,crossover,matched_mean_gaussians
HERE=Path(__file__).resolve().parent
OUT=HERE/'results'
def main():
    OUT.mkdir(exist_ok=True)
    with (HERE/'wei_group_means.csv').open() as f: rows=list(csv.DictReader(f))
    bare,bound=rows[0],rows[-1]
    specs={}
    for convention in ['raw','reported']:
        specs[convention]=[(float(x[f'persistence_{convention}_mean_nm']),1000*float(x[f'contour_{convention}_mean_um'])) for x in [bare,bound]]
    curve=[]
    for f in np.geomspace(.01,5.5,120):
        b,m=specs['raw'];zr=projected_ratio(f,b,m)
        br,mr=specs['reported'];zs=projected_ratio(f,br,mr)
        curve.append((float(f),zr,zs))
    with (OUT/'force_response.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['force_pN','modified_over_bare_projected_mean_raw','modified_over_bare_projected_mean_reported']);w.writerows(curve)
    b,m=specs['raw'];br,mr=specs['reported']
    # This box is a sensitivity exercise, not a confidence region: pairing/covariances unknown.
    means=[b[0],b[1],m[0],m[1]]
    sem=[float(bare['persistence_sample_sem_nm']),1000*float(bare['contour_sample_sem_um']),float(bound['persistence_sample_sem_nm']),1000*float(bound['contour_sample_sem_um'])]
    roots=[];noncross=[]
    for signs in itertools.product([-1,1],repeat=4):
        v=np.array(means)+np.array(signs)*sem
        try:roots.append(crossover(tuple(v[:2]),tuple(v[2:])))
        except ValueError:noncross.append(signs)
    out=dict(status='conditional model controls; not chromosome fits or new experiments',
             observation='finite WLC mean axial projection at fixed force; free tangent endpoints',
             input_sha256=hashlib.sha256((HERE/'wei_group_means.csv').read_bytes()).hexdigest(),
             input_source='Wei et al. 2026 Table S1 Fig.3 block; previous source extraction; raw=arithmetic listed replicate means',
             parameters_nm=dict(bare=b,modified=m),kbt_pN_nm=4.114,
             crossover_pN_raw=crossover(b,m),crossover_pN_reported=crossover(br,mr),
             crossover_pN_64_modes=crossover(b,m,modes=64),
             raw_free_long_chain_mean_norm_ratio=float(np.sqrt(m[0]*m[1]/(b[0]*b[1]))),
             high_force_projected_ratio_limit=m[1]/b[1],
             at_forces={str(f):projected_ratio(f,b,m) for f in [.1,.25,.5,1.,5.5]},
             sensitivity_box=dict(definition='independent +/- one sample SEM for four group means, not a confidence interval',
                 cases=16,roots_found=len(roots),root_range_pN=[min(roots),max(roots)],no_crossing_cases=noncross),
             matched_mean_gaussians=matched_mean_gaussians(),
             software=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__))
    (OUT/'summary.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2));return out
if __name__=='__main__':main()
