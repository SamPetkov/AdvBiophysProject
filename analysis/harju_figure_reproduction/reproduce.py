"""Figure-level reproduction of Harju Fig.4C, NOT original-data reanalysis.

Digitisation reads vector marker coordinates in the supplied April 8 PDF;
it does not OCR or estimate pixels. The PDF and upstream software are pinned
by hashes/version in the output manifest. Published points are inferred
MaxEnt statistics, not direct biological distance measurements.
"""
from pathlib import Path
import argparse,csv,json,hashlib
import numpy as np
from scipy.integrate import cumulative_trapezoid
from scipy.optimize import least_squares


def integral_exponential(t,y):
    """Independent n=1,m=1,withconst equivalent of CurveFit.jl v0.6.1.

    Fit y=b*integral(y)+intercept+slope*t; then fit exponential amplitude
    and offset at the recovered rate b. This is NOT nonlinear least squares.
    """
    t=np.asarray(t,float);y=np.asarray(y,float)
    if len(t)<4 or len(t)!=len(y) or np.any(np.diff(t)<=0):raise ValueError('Need >=4 ordered matching samples')
    ts=t/max(abs(t));ys=y/max(abs(y))
    s=cumulative_trapezoid(ys,ts,initial=0)
    rate=np.linalg.lstsq(np.column_stack([s,np.ones(len(t)),ts]),ys,rcond=None)[0][0]/max(abs(t))
    amplitude,offset=np.linalg.lstsq(np.column_stack([np.exp(rate*t),np.ones(len(t))]),y,rcond=None)[0]
    return dict(rate_per_min=float(rate),tau_min=float(-1/rate),amplitude=float(amplitude),offset=float(offset))


def nonlinear_exponential(t,y,free_offset=True):
    t=np.asarray(t,float);y=np.asarray(y,float);dt=t-t[0]
    def residual(p):return p[0]*np.exp(-dt/np.exp(p[1]))+(p[2] if free_offset else 0)-y
    initial=[y[0],np.log(16),0] if free_offset else [y[0],np.log(16)]
    fit=least_squares(residual,initial,xtol=1e-13,gtol=1e-13,ftol=1e-13,max_nfev=1000)
    return dict(tau_min=float(np.exp(fit.x[1])),offset=float(fit.x[2]) if free_offset else 0.,amplitude_at_first_sample=float(fit.x[0]),SSE=float(sum(fit.fun**2)))


def digitise(pdf):
    import fitz
    doc=fitz.open(pdf);page=doc[6];draw=page.get_drawings()
    # Axes and tick coordinates confirmed visually on page 7, Fig.4C.
    x0,x80=338.7165222167969,433.6538391113281
    y0,y05=213.45645141601562,197.2122802734375
    selected=[]
    for idx,item in enumerate(draw):
        r=item['rect']
        if item['type']=='fs' and item['fill']==(0.,0.,0.) and len(item['items'])==8 and 2.58<r.width<2.61 and 2.58<r.height<2.61 and 337<r.x0<430 and 196<r.y0<222:
            cx=(r.x0+r.x1)/2
            mapped=(cx-x0)/(x80-x0)*80
            if min(abs(mapped-v) for v in [0,10,30,45,60,75])<1e-3:
                selected.append((idx,cx,(r.y0+r.y1)/2))
    if len(selected)!=6:raise RuntimeError(f'Expected six visible Fig.4C markers, got {len(selected)}; check PDF version')
    selected.sort(key=lambda z:z[1]);times=(np.array([v[1] for v in selected])-x0)/(x80-x0)*80
    expected=np.array([0,10,30,45,60,75.])
    if max(abs(times-expected))>1e-3:raise RuntimeError('Unexpected marker time mapping')
    y=(y0-np.array([v[2] for v in selected]))/(y0-y05)*.05
    return [dict(time_min=float(t),relative_extension=float(z),pdf_x_pt=float(x),pdf_y_pt=float(yy),path_index=int(i)) for t,z,(i,x,yy) in zip(expected,y,selected)]


def main(pdf=None):
    root=Path(__file__).resolve().parent;out=root/'results';out.mkdir(exist_ok=True)
    if pdf:
        rows=digitise(pdf)
        with (root/'figure4c_digitised.csv').open('w') as f:
            w=csv.DictWriter(f,rows[0].keys(),lineterminator='\n');w.writeheader();w.writerows(rows)
        pdfsha=hashlib.sha256(Path(pdf).read_bytes()).hexdigest()
    else:
        with (root/'figure4c_digitised.csv').open() as f:rows=list(csv.DictReader(f))
        pdfsha=json.loads((root/'source_manifest.json').read_text())['pdf_sha256']
    t=np.array([float(r['time_min'])for r in rows]);y=np.array([float(r['relative_extension'])for r in rows]);mask=t>=30
    integral=integral_exponential(t[mask],y[mask]);nls=nonlinear_exponential(t[mask],y[mask]);nooffset=nonlinear_exponential(t[mask],y[mask],False)
    # Numerical coordinate precision sensitivity, NOT sampling uncertainty.
    rng=np.random.default_rng(20261025);taus=[]
    for _ in range(1000):
        yy=y[mask]+rng.uniform(-.01,.01,len(t[mask]))/(213.45645141601562-197.2122802734375)*.05
        taus.append(integral_exponential(t[mask],yy)['tau_min'])
    results=dict(scope='vector-digitised Fig.4C reproduction, not raw inference data',n_post_replication_points=4,published_rounded_tau_min=16,integral_fit=integral,nonlinear_least_squares=nls,zero_offset_nonlinear=nooffset,
        coordinate_perturbation_pt=.01,coordinate_sensitivity_tau_range_min=[min(taus),max(taus)],
        interpretation='Order-ten-minute geometric decay reproduced; four points do not identify a molecular rebinding rate. Fitting algorithms have different objectives.')
    manifest=dict(source='Harju et al. supplied main PDF posted 2025-04-08; page 7, Figure 4C',pdf_sha256=pdfsha,
        upstream_commit='65451b795a580943b25b64ca4b839de5ad0ebd6e',upstream_plot_file='src/Plots.jl',upstream_plot_blob='0d5363a8ae2fab0c40a972e07e49809adcb79c75',
        curvefit_version='0.6.1',curvefit_tree='d2190fa1164b0eded41d9631852225e632d1f84a',curvefit_expsum_blob='b17c99c611ec892425304c32d1fc9ae352b625f9',
        fit_call='expsum_fit(t,y,1; m=1,withconst=true)',points='six vector marker centres; first two excluded from post-replication fit',
        authors_raw_data_retrieved=False,pdfs_redistributed=False)
    (root/'source_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n');(out/'summary.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2));return results

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--pdf');args=parser.parse_args();main(args.pdf)
