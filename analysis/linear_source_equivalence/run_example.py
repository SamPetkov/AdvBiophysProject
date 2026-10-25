"""Generate a deterministic algebraic example, not a biological fit."""
from pathlib import Path
import json
import numpy as np
from model import operators, source, equilibrium

w = np.linspace(.8, 1.4, 11)
p = np.zeros(12); p[[0,-1]] = 2.
a = np.zeros(11); a[4:7] = [.03,.08,.03]
f = source(w, a)
mu, c = equilibrium(w,p,rest_shift=a)
mu_f, c_f = equilibrium(w,p,force=f)
w2=w.copy();w2[4:7]*=1.8
_,h2=operators(w2,p)
mu2,c2=equilibrium(w2,p,force=h2@mu)
r = dict(status='Exact finite harmonic model; uncalibrated dimensionless illustration',
         assumptions=['fixed graph','fixed linear stiffness for force/rest-shift equivalence',
                      'identical boundaries and noise','deterministic prescribed sources'],
         force_rest_shift_mean_max_error=float(np.max(abs(mu-mu_f))),
         force_rest_shift_covariance_max_error=float(np.max(abs(c-c_f))),
         net_equivalent_force=float(f.sum()),
         stiffness_control_mean_max_error=float(np.max(abs(mu-mu2))),
         stiffness_control_covariance_relative_frobenius_change=float(np.linalg.norm(c-c2)/np.linalg.norm(c)),
         node_count=len(p),changed_links=[4,5,6],stiffness_multiplier=1.8)
out=Path(__file__).with_name('results.json')
out.write_text(json.dumps(r,indent=2)+'\n')
print(out.read_text())
