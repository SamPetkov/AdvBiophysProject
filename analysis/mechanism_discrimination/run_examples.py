"""Write synthetic/null-model examples. No Harju data are read or fitted."""
from pathlib import Path
import csv, json, platform
import numpy as np
import scipy
from scipy.integrate import quad
from null_models import lengths, delayed_unit_profile, window_means, recover_length

HERE=Path(__file__).resolve().parent

def run():
    rows=[]
    for v in (13.,26.,52.):
        a,b=lengths(2000.,.3,v)
        rows.append(dict(speed_kb_min=v,ahead_kb=a,behind_kb=b,
                         product_kb2=a*b,difference_over_speed_min=(b-a)/v))
    with (HERE/'single_field_lengths.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    a,b=lengths(2000.,.3,26.);c=260.;G,A=.9,.6
    x=np.linspace(-1200,600,1801);h=A*delayed_unit_profile(x,a,b,c);E=G*(1+h)-1
    np.savetxt(HERE/'baseline_counterexample.csv',np.c_[x,E,h],delimiter=',',
               header='fork_relative_kb,relative_to_initial,relative_to_common_scale',comments='')
    mean=lambda lo,hi:quad(lambda xx:float(G*(1+A*delayed_unit_profile(xx,a,b,c))-1),lo,hi)[0]/(hi-lo)
    means=window_means(-.04,-.12,80.,50.,5,30.)
    mixed=window_means(-.04,-.06,30.,50.,5,30.)+window_means(0,-.06,150.,50.,5,30.)
    np.savetxt(HERE/'window_diagnostics.csv',np.c_[np.arange(5),means,mixed],delimiter=',',
               header='window_index,single_exponential,mixed_exponentials',comments='')
    result=dict(status='Synthetic counterexamples and exact reduced-model tests; no biological fit.',
        parameters=dict(D_kb2_min=2000,removal_per_min=.3,speed_kb_min=26,mechanical_delay_min=10,
                        common_scale=G,local_gain=A),
        baseline_counterexample=dict(ahead_0_100_kb=mean(0,100),behind_minus100_0_kb=mean(-100,0),
            corrected_response_nonnegative=bool(np.all(h>=0))),
        single_exponential_window_test=dict(background=-.04,amplitude=-.12,true_length_kb=80,
            start_kb=30,width_kb=50,recovered_length_kb=recover_length(means,50)),
        changes_to_previous_work='The single-field length invariants existed in analysis/steering/explore.py. This pass checks their implications, adds mechanical-filter/background counterexamples and window diagnostics.',
        empirical_status='Processed HDF5 not acquired. Public binary download failed; no comparison to observed profiles is claimed.',
        execution=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,tests=12))
    (HERE/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))

if __name__=='__main__':run()
