from pathlib import Path
import importlib.util,sys,json,numpy as np,pandas as pd
H=Path(__file__).resolve().parent
p=H/'source/newer_experiments.py'
spec=importlib.util.spec_from_file_location('newer_modules',p);m=importlib.util.module_from_spec(spec);sys.modules[spec.name]=m;spec.loader.exec_module(m)
out=H/'newer_checks';(out/'results').mkdir(exist_ok=True,parents=True);m.ROOT=out
m.master_equation_test();m.feedback_test()
df=pd.read_csv(out/'results/master_equation_curves.csv')
for name in ['site_doubling_only','eviction_only']:
 d=df[df.scenario==name]
 err=float(abs(d.ahead_occupancy-d.background_occupancy).max());print(name,'ahead_background_max_difference',err);assert err<1e-12
print((out/'results/master_equation_summary.json').read_text());print((out/'results/feedback_summary.json').read_text())
