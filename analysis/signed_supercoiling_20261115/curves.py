"""Deterministic 72-curve study and independent thermodynamic fixtures."""
from dataclasses import asdict
from itertools import product
import json
from math import pi

import numpy as np
from scipy.optimize import minimize_scalar

from common import EvaluationBudget, OUT, REPO, sha, within, write_csv, write_json
from two_phase import Material, coefficients, equilibrium


class CachedEvaluator:
    def __init__(self):
        self.budget = EvaluationBudget()
        self.path = OUT/'forward_cache.jsonl'
        self.cache = {}
        if self.path.exists():
            for line in self.path.read_text().splitlines():
                row = json.loads(line)
                self.cache[row['key']] = row['result']
        self.objective_path = OUT/'objective_cache.jsonl'
        self.objectives = {}
        if self.objective_path.exists():
            for line in self.objective_path.read_text().splitlines():
                row = json.loads(line)
                self.objectives[row['key']] = row['value']

    @staticmethod
    def key(m, force, turns):
        return json.dumps([m.bending_nm, m.twist_nm, m.relaxed_shift_turns,
                           m.plectoneme_nm, float(force).hex(), float(turns).hex()], separators=(',', ':'))

    def state(self, m, force, turns):
        key = self.key(m, force, turns)
        if key not in self.cache:
            self.budget.spend('forward_equilibrium')
            try:
                value = dict(valid=True, state=asdict(equilibrium(float(turns), m, float(force))))
            except ValueError as exc:
                value = dict(valid=False, error=str(exc))
            self.cache[key] = value
            with self.path.open('a', encoding='utf-8', newline='\n') as stream:
                stream.write(json.dumps(dict(key=key, result=value), separators=(',', ':'), allow_nan=False)+'\n')
        value = self.cache[key]
        if not value['valid']:
            raise ValueError(value['error'])
        return value['state']

    def minimum(self, m, force, n):
        c = coefficients(m, force)
        omega = 2*pi*n/m.contour_nm
        prefix = self.key(m, force, n)

        def objective(x):
            key = prefix+'|'+float(x).hex()
            if key not in self.objectives:
                self.budget.spend('independent_fraction_objective')
                value = m.contour_nm*(-x*c.g_pn+omega*omega/(2*(x/c.a_pnnm2+(1-x)/c.b_pnnm2)))
                self.objectives[key] = value
                with self.objective_path.open('a', encoding='utf-8', newline='\n') as stream:
                    stream.write(json.dumps(dict(key=key, value=value), separators=(',', ':'))+'\n')
            return self.objectives[key]

        result = minimize_scalar(objective, bounds=(0., 1.), method='bounded',
                                 options=dict(xatol=1e-12, maxiter=80))
        choices = [(objective(0.), 0.), (objective(1.), 1.), (float(result.fun), float(result.x))]
        energy, fraction = min(choices)
        return energy, fraction, bool(result.success)


def cases():
    for index, (F, P, A, C, H) in enumerate(product((.20,.25,.40), (8.,12.,20.),
                                                 (40.,70.), (90.,120.), (0.,14.))):
        yield dict(case=f'c{index:02d}', force_pn=F, A_nm=A, C_nm=C, H_turns=H, P_nm=P)


def material(row):
    return Material(bending_nm=row['A_nm'], twist_nm=row['C_nm'],
                    relaxed_shift_turns=row['H_turns'], plectoneme_nm=row['P_nm'])


def main():
    ev = CachedEvaluator()
    rows, summaries, scenarios, checks = [], [], [], []
    sigmas = [round(-.060+.0005*j, 4) for j in range(281)]
    fixture_keys = {(.25,12.,40.,90.,0.), (.40,20.,70.,120.,14.),
                    (.20,8.,40.,120.,0.), (.25,12.,70.,90.,14.)}

    def check(kind, actual, expected, **info):
        checks.append(dict(kind=kind, actual=float(actual), expected=float(expected),
                           error=float(abs(actual-expected)), passed=bool(within(actual, expected)), **info))

    for case in cases():
        m, F = material(case), case['force_pn']
        try:
            c = coefficients(m, F)
            invalid = ''
        except ValueError as exc:
            c, invalid = None, str(exc)
        case_rows = []
        for sigma in sigmas:
            row = dict(**case, sigma=sigma, valid=False, error=invalid,
                       delta_lk_bare=sigma*m.bare_lk0, relaxed_shift_turns=m.relaxed_shift_turns,
                       excess_turns='', free_energy_pnnm='', torque_pnnm='', extension_nm='',
                       stretched_fraction='', stretched_excess_turns='', plectonemic_excess_turns='',
                       phase='', buckling_turns='', full_plectoneme_turns='', expansion_parameter='',
                       extension_over_L='', delta_from_m002_over_L='', delta_from_m003_over_L='',
                       delta_from_m004_over_L='', delta_from_m006_over_L='')
            try:
                state = ev.state(m, F, row['delta_lk_bare'])
                row.update(state, valid=True, error='', extension_over_L=state['extension_nm']/m.contour_nm)
            except ValueError as exc:
                row['error'] = str(exc)
            case_rows.append(row)
        if all(r['valid'] for r in case_rows):
            lookup = {r['sigma']:r for r in case_rows}
            for initial in (-.02,-.03,-.04,-.06):
                baseline = lookup[initial]
                a = m.relaxed_shift_turns-initial*m.bare_lk0
                returned_sigma = (m.relaxed_shift_turns+a)/m.bare_lk0
                later = [r for r in case_rows if r['sigma'] >= initial]
                field = {-0.02:'delta_from_m002_over_L', -0.03:'delta_from_m003_over_L',
                         -0.04:'delta_from_m004_over_L', -0.06:'delta_from_m006_over_L'}[initial]
                for r in case_rows:
                    r[field] = r['extension_over_L']-baseline['extension_over_L']
                violation = max([max(0., -r[field]) if r['sigma'] <= returned_sigma+1e-14 else
                                 max(0., r[field]) for r in later], default=0.)
                check('cancellation_inequality', violation, 0., case=case['case'], initial_sigma=initial)
                compact = [r for r in later if r[field] < -1e-10]
                extended = [r for r in later if r[field] > 1e-10]
                scenarios.append(dict(**case, initial_sigma=initial,
                    baseline_extension_over_L=baseline['extension_over_L'],
                    baseline_phase=baseline['phase'], initial_mechanical_turns=-a,
                    maximum_extension_sigma=m.relaxed_shift_turns/m.bare_lk0,
                    equal_absolute_excess_sigma=returned_sigma, return_increment_turns=2*a,
                    expansion_seen=bool(extended), recompaction_seen=bool(compact),
                    first_compaction_grid_sigma=compact[0]['sigma'] if compact else '',
                    baseline_zero_extension=bool(baseline['extension_nm']==0.)))
            ordered = sorted(case_rows, key=lambda r: abs(r['excess_turns']))
            violation = max(0., max(np.diff([r['extension_over_L'] for r in ordered])))
            check('even_branch_monotonicity', violation, 0., case=case['case'])
            ledger_error = max(abs(r['stretched_excess_turns']+r['plectonemic_excess_turns']-
                                   r['excess_turns']) for r in case_rows)
            check('phase_linking_allocation', ledger_error, 0., case=case['case'])
        else:
            invalid = invalid or 'At least one forward grid point is invalid'
        summaries.append(dict(**case, valid_points=sum(r['valid'] for r in case_rows),
             invalid_points=sum(not r['valid'] for r in case_rows), error=invalid,
             expansion_parameter=c.expansion_parameter if c else '',
             buckling_turns=case_rows[0]['buckling_turns'],
             full_plectoneme_turns=case_rows[0]['full_plectoneme_turns']))
        rows.extend(case_rows)
        if c is None:
            continue

        ns = m.contour_nm*c.omega_s_per_nm/(2*pi)
        np_ = m.contour_nm*c.omega_p_per_nm/(2*pi)
        # All four signed branch junctions: continuity and one-sided dG/dN.
        for boundary in (-np_, -ns, ns, np_):
            center = ev.state(m, F, m.relaxed_shift_turns+boundary)
            for h in (1e-6,5e-7):
                left = ev.state(m, F, m.relaxed_shift_turns+boundary-h)
                right = ev.state(m, F, m.relaxed_shift_turns+boundary+h)
                for field in ('free_energy_pnnm','torque_pnnm','stretched_fraction'):
                    check('boundary_continuity_'+field, left[field], center[field], case=case['case'], boundary=boundary, step=h)
                    check('boundary_continuity_'+field, right[field], center[field], case=case['case'], boundary=boundary, step=h)
                # A finite offset has a real O(h) extension change. Compare
                # the one-sided extrapolated LIMIT, not z(boundary +/- h)
                # directly with a zero boundary value at a 1e-7-nm tolerance.
                for offset,side_state in ((-h,left),(h,right)):
                    side_n=boundary+offset
                    if side_state['phase']=='stretched':
                        slope=-2*pi*c.aprime*(2*pi*side_n/m.contour_nm)
                    elif side_state['phase']=='coexistence':
                        factor=c.gprime-.5*c.aprime*c.omega_s_per_nm**2
                        slope=-np.sign(side_n)*2*pi*factor/(c.omega_p_per_nm-c.omega_s_per_nm)
                    else:
                        slope=0.
                    limit=side_state['extension_nm']-slope*offset
                    check('boundary_limit_extension_nm',limit,center['extension_nm'],
                          case=case['case'],boundary=boundary,step=h,side='left' if offset<0 else 'right')
                for side, value in [('left',(center['free_energy_pnnm']-left['free_energy_pnnm'])/h),
                                    ('right',(right['free_energy_pnnm']-center['free_energy_pnnm'])/h)]:
                    check('boundary_dG_dN_'+side,value,2*pi*center['torque_pnnm'],case=case['case'],boundary=boundary,step=h)

        if case['P_nm']==12. and F in (.20,.40):
            zero = ev.state(m, F, m.relaxed_shift_turns)
            check('zero_mechanical_torque', zero['torque_pnnm'], 0., case=case['case'])
            check('zero_mechanical_extension', zero['extension_nm'], m.contour_nm*c.gprime, case=case['case'])

        key = (F, case['P_nm'], case['A_nm'], case['C_nm'], case['H_turns'])
        if key not in fixture_keys:
            continue
        mirrored = {}
        for phase_n in (.35*ns, .5*(ns+np_), 1.15*np_):
            for sign in (-1.,1.):
                n = sign*phase_n
                N = n+m.relaxed_shift_turns
                state = ev.state(m, F, N)
                mirrored[(phase_n,sign)] = state
                energy, fraction, optimized = ev.minimum(m, F, n)
                check('independent_minimum_energy', state['free_energy_pnnm'], energy, case=case['case'], n=n)
                check('independent_minimum_fraction', state['stretched_fraction'], fraction, case=case['case'], n=n)
                checks.append(dict(kind='minimizer_terminated', passed=optimized, case=case['case'], n=n))
                for h in (1e-4,5e-5):
                    plus = ev.state(m,F,N+h)['free_energy_pnnm']
                    minus = ev.state(m,F,N-h)['free_energy_pnnm']
                    check('torque_derivative', (plus-minus)/(4*pi*h), state['torque_pnnm'],
                          case=case['case'], n=n, step=h)
                for h in (1e-6,5e-7):
                    plus = ev.state(m,F+h,N)['free_energy_pnnm']
                    minus = ev.state(m,F-h,N)['free_energy_pnnm']
                    check('force_derivative', -(plus-minus)/(2*h), state['extension_nm'],
                          case=case['case'], n=n, step=h)
            plus, minus = mirrored[(phase_n,1.)], mirrored[(phase_n,-1.)]
            for field in ('free_energy_pnnm','extension_nm','stretched_fraction'):
                check('mechanical_sign_even_'+field, plus[field], minus[field], case=case['case'])
            check('mechanical_sign_odd_torque', plus['torque_pnnm'], -minus['torque_pnnm'], case=case['case'])

    failed = [r for r in checks if not r['passed']]
    write_csv(OUT/'curves.csv', rows)
    write_csv(OUT/'curve_parameters.csv', summaries)
    write_csv(OUT/'cancellation_scenarios.csv', scenarios)
    write_json(OUT/'thermodynamic_checks.json', checks)
    result = dict(status='passed' if not failed else 'failed_validation',
        grid_rows=len(rows), curves=len(summaries), valid_points=sum(r['valid'] for r in rows),
        invalid_points=sum(not r['valid'] for r in rows), checks=len(checks), failed_checks=failed,
        evaluations=ev.budget.used, evaluation_kinds=ev.budget.by_kind,
        numerical_tolerances=dict(rtol=1e-5, atol=1e-7),
        scenarios=len(scenarios), zero_baseline_scenarios=sum(r['baseline_zero_extension'] for r in scenarios),
        expansion_and_recompaction_scenarios=sum(r['expansion_seen'] and r['recompaction_seen'] for r in scenarios),
        source_sha256=sha(REPO/'Supercoiling/two_phase.py'),
        limitations=['Force-clamp axial extension is not Harju mean endpoint distance.',
                     'Two-phase low-force approximation; no melting, end-loop or chromosome calibration.',
                     'Sensitivity cases are not a measured joint material distribution.'])
    write_json(OUT/'curves_summary.json', result)
    print(json.dumps({k:v for k,v in result.items() if k!='limitations'}, allow_nan=False))
    if failed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
