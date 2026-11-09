"""Qualitative held-force check with explicit calibration/approximation limits."""
from pathlib import Path
import csv
import json
from dataclasses import asdict
from math import pi
from two_phase import gapr_material,coefficients

ROOT=Path(__file__).resolve().parents[1]

def main():
    rows=[]
    for bp in [9492.,10000.,11100.]:
        for mode in ['fixed','width_constrained']:
            for concentration in [0.,200.,400.,600.,800.,1000.,1400.]:
                for force in [.25,.5]:
                    m=gapr_material(concentration,bp=bp,plectoneme_mode=mode)
                    c=coefficients(m,force)
                    rows.append(dict(bp=bp,plectoneme_mode=mode,concentration_nM=concentration,force_pN=force,
                                     buckling_width_turns=c.omega_s_per_nm*m.contour_nm/(2*pi),
                                     relaxed_shift_turns=m.relaxed_shift_turns,expansion_parameter=c.expansion_parameter,
                                     plectoneme_stiffness_nm=m.plectoneme_nm))
    out=ROOT/'Supercoiling/results/wei_force_20261109';out.mkdir(parents=True,exist_ok=True)
    with (out/'force_check.csv').open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,rows[0]);w.writeheader();w.writerows(rows)
    result=dict(source_doi='10.1093/nar/gkag729',source_figures='2-4; primary full text and retained evidence ledger',
                source_approximate_width_turns={'0.25_pN':8,'0.5_pN':15},
                calibration='width_constrained mode uses the approximate eight-turn 0.25-pN width; fixed mode is a null',
                check='0.5-pN positive buckling width is predicted without re-fitting P',
                quantitative_validation=False,missing='Concentration-resolved Table S1 and uncertainties; no digitised width errors',
                assumptions='No contour loss; approximate endpoint interpolation and force-independent P; concentration is preparation, not measured occupancy',
                model_limit='First-order high-force expansion parameter is not very small. Treat force trends as qualitative.',
                checks=[r for r in rows if r['bp']==11100 and r['concentration_nM'] in [0,1400]])
    (out/'receipt.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
