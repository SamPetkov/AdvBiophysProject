"""Compare all 58 table values against the authenticated supplied supplement."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import re
import numpy as np
import pymupdf

ROOT=Path(__file__).resolve().parents[2]


def main():
    p=argparse.ArgumentParser();p.add_argument('--pdf',type=Path,default=ROOT/'.cache/papers/harju_supp_supplied.pdf');a=p.parse_args()
    provenance=json.loads((ROOT/'Reproduction/results/20261109/harju_supplement_acquisition.json').read_text())
    if hashlib.sha256(a.pdf.read_bytes()).hexdigest()!=provenance['sha256']:raise ValueError('Unexpected supplement bytes/version')
    doc=pymupdf.open(a.pdf);page=doc[31]
    values=[float(x.strip()) for x in page.get_text().splitlines() if re.fullmatch(r'-?\d+(?:\.\d+)?',x.strip())]
    if len(values)!=58*3:raise ValueError('Expected 58 exact table triples on PDF page 32')
    parsed=np.array(values).reshape(58,3)
    with (ROOT/'Reproduction/Figure4/results/20261109/table_s2_raw.csv').open() as f:raw=list(csv.DictReader(f))
    retained={(int(r['center_kb']),int(r['halfwidth_kb'])):r for r in raw};rows=[]
    for centre,n,tau in parsed:
        r=retained[(int(centre),int(n))]
        rows.append(dict(center_kb=int(centre),paper_n_kb=int(n),pdf_tau_min=float(tau),retained_paper_tau_min=float(r['paper_tau_min']),
                         raw_ensemble_tau_min=float(r['raw_ensemble_tau_min']),pdf_vs_retained_error=float(tau-float(r['paper_tau_min'])),
                         raw_vs_pdf_error_min=float(r['raw_ensemble_tau_min'])-tau))
    out=Path(__file__).resolve().parent/'results/20261109';out.mkdir(parents=True,exist_ok=True)
    with (out/'pdf_table_check.csv').open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)
    result=dict(pdf_sha256=provenance['sha256'],pdf_page_one_based=32,entries=len(rows),
                max_pdf_vs_retained_error=max(abs(x['pdf_vs_retained_error']) for x in rows),
                max_raw_ensemble_vs_pdf_error_min=max(abs(x['raw_vs_pdf_error_min']) for x in rows),
                parameter_convention='PDF column n is matched to the source code halfwidth parameter; full averaging span and endpoint conventions remain defined by the pinned code',
                scope='Independent PDF text extraction versus retained table and fresh deposited-ensemble postprocessing; no new biological uncertainty')
    result['all_passed']=bool(result['max_pdf_vs_retained_error']==0 and result['max_raw_ensemble_vs_pdf_error_min']<1e-8)
    (out/'pdf_check_receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8',newline='\n');print(json.dumps(result,indent=2))
    if not result['all_passed']:raise SystemExit('Supplement table comparison failed')

if __name__=='__main__':main()
