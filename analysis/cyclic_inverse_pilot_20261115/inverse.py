"""Enumerate exact-branch tether inverse roots; never fit Harju's observable."""
import csv
import json
from math import pi,sqrt

from common import OUT,REPO,canonical,sha,write
from two_phase import Material,coefficients,equilibrium


def table(path):
    with path.open(newline='',encoding='utf-8') as stream:return list(csv.DictReader(stream))


def save(path,rows):
    with path.open('w',newline='',encoding='utf-8') as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator='\n');writer.writeheader();writer.writerows(rows)


def absolute_root(z,m,c):
    maximum=m.contour_nm*c.gprime
    end=m.contour_nm*(c.gprime-.5*c.aprime*c.omega_s_per_nm**2)
    if z>maximum+1e-7 or z<0:return None,'no_root'
    if z==0:return None,'flat_plectonemic_interval'
    if z>=end:
        omega=sqrt(max(0.,2*(c.gprime-z/m.contour_nm)/c.aprime));branch='stretched'
    else:
        fraction=z/end
        omega=c.omega_p_per_nm-fraction*(c.omega_p_per_nm-c.omega_s_per_nm);branch='coexistence'
    return m.contour_nm*omega/(2*pi),branch


def main():
    old=REPO/'analysis/signed_supercoiling_20261115/results'
    scenarios=table(old/'cancellation_scenarios.csv')
    used=0;failures=[];rows=[]
    budget_path=OUT/'inverse_evaluations.jsonl'
    if budget_path.exists():raise FileExistsError('Inverse evaluation ledger exists; no automatic retry')
    def forward(case,N,m,F):
        nonlocal used
        used+=1
        if used>2500:raise ValueError('Inverse forward-evaluation cap exhausted')
        with budget_path.open('a',encoding='utf-8',newline='\n') as f:
            f.write(canonical(dict(index=used,case=case,N=N,F=F))+'\n')
        return equilibrium(N,m,F)
    for scenario in scenarios:
        A,C,H,P,F=[float(scenario[k]) for k in ('A_nm','C_nm','H_turns','P_nm','force_pn')]
        sigma0=float(scenario['initial_sigma']);m=Material(bending_nm=A,twist_nm=C,relaxed_shift_turns=H,plectoneme_nm=P)
        c=coefficients(m,F);z0=float(scenario['baseline_extension_over_L'])*m.contour_nm
        for change in (-.10,-.05,.05,.10):
            base=dict(case=scenario['case'],initial_sigma=sigma0,e_target=change,F_pn=F,A_nm=A,C_nm=C,H_turns=H,P_nm=P,
                baseline_z_nm=z0,target_z_nm=(1+change)*z0,branch='',mechanical_sign='',status='',N_turns='',
                sigma='',added_turns='',torque_pnnm='',forward_z_nm='',error_nm='',rounded_error_nm='',
                forward_pass='',expansion_parameter=c.expansion_parameter)
            if z0==0:
                rows.append(dict(base,status='undefined_relative_zero_baseline'));continue
            n,branch=absolute_root(base['target_z_nm'],m,c)
            if n is None:
                rows.append(dict(base,status=branch));continue
            for sign in (-1,1):
                if sign==1 and n==0:continue
                N=H+sign*n;sigma=N/m.bare_lk0;added=N-sigma0*m.bare_lk0
                row=dict(base,branch=branch,mechanical_sign=sign,N_turns=N,sigma=sigma,added_turns=added)
                if added< -1e-10:rows.append(dict(row,status='excluded_negative_increment'));continue
                if sigma<-.060-1e-12 or sigma>.080+1e-12:
                    rows.append(dict(row,status='excluded_outside_sigma_grid'));continue
                state=forward(scenario['case'],N,m,F)
                rounded=forward(scenario['case'],float(f'{N:.12g}'),m,F)
                error=abs(state.extension_nm-base['target_z_nm']);round_error=abs(rounded.extension_nm-base['target_z_nm'])
                passed=max(error,round_error)<=1e-7+1e-5*abs(base['target_z_nm'])
                row.update(status='admissible' if passed else 'failed_forward_check',torque_pnnm=state.torque_pnnm,
                    forward_z_nm=state.extension_nm,error_nm=error,rounded_error_nm=round_error,forward_pass=passed)
                if not passed:failures.append(row)
                rows.append(row)
    save(OUT/'inverse_roots.csv',rows)
    families=[]
    for sigma0 in (-.02,-.03,-.04,-.06):
        for change in (-.10,-.05,.05,.10):
            valid=[r for r in rows if r['status']=='admissible' and r['initial_sigma']==sigma0 and r['e_target']==change]
            groups={r['case'] for r in valid}
            families.append(dict(initial_sigma=sigma0,e_target=change,admissible_roots=len(valid),material_force_cases=len(groups),
                torque_min_pnnm=min((r['torque_pnnm'] for r in valid),default=''),
                torque_max_pnnm=max((r['torque_pnnm'] for r in valid),default=''),
                added_turns_min=min((r['added_turns'] for r in valid),default=''),
                added_turns_max=max((r['added_turns'] for r in valid),default=''),
                cases_with_two_sign_roots=sum(sum(r['case']==case for r in valid)==2 for case in groups)))
    save(OUT/'inverse_families.csv',families)
    counts={status:sum(r['status']==status for r in rows) for status in sorted({r['status'] for r in rows})}
    result=dict(status='passed' if not failures else 'failed_validation',forward_calls=used,forward_cap=2500,
        root_records=len(rows),classifications=counts,failures=failures,
        max_forward_error_nm=max((r['error_nm'] for r in rows if r['status']=='admissible'),default=0.),
        max_rounded_error_nm=max((r['rounded_error_nm'] for r in rows if r['status']=='admissible'),default=0.),
        source_sha256=sha(__file__),forward_source_sha256=sha(REPO/'Supercoiling/two_phase.py'),
        input_sha256=sha(old/'cancellation_scenarios.csv'),
        limitations=['Axial tether inverse only, not a Harju fit or a cellular torque estimate.',
                     'Solution-set ranges conditional on parameter grid; not confidence intervals.',
                     'Zero extension has a flat-branch interval; zero-baseline relative change is undefined.'])
    write(OUT/'inverse_summary.json',result);print(json.dumps(result))
    if failures:raise SystemExit(1)


if __name__=='__main__':main()
