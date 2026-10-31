"""Reproduce the conditional source-grounded winding-turnover calculations."""
import csv
import json
import platform
import numpy as np
from pathlib import Path
from model import (Interval,BP_PER_TURN,turns_per_second,stress_inventory,no_sink_build_seconds,
                   source_turns_per_min,steady_sigma,depletion_ratio,propagate,
                   normalized_structural_release)

HERE=Path(__file__).resolve().parent
OUT=HERE/'results'

def write_csv(path,rows):
    if not rows: raise ValueError('Empty table')
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    speeds=[33.,12.] # source Guo p. 5 WT and later depleted window (not matched steady cell states)
    domains=[10.,100.] # conditional nominal domain sizes, not measured bounds
    fractions=[1.,.1,.01,.001]
    rows=[]
    for speed in speeds:
        for domain in domains:
            for alpha in fractions:
                rows.append({'speed_kb_min':speed,'domain_kb':domain,'retained_fraction':alpha,
                             'helical_turns_per_second':turns_per_second(speed),
                             'turns_for_excess_sigma_0p05':stress_inventory(.05,domain),
                             'seconds_to_delta_sigma_0p05_no_sink':no_sink_build_seconds(.05,domain,speed,alpha)})
    write_csv(OUT/'turnover_times.csv',rows)

    ratio=[]
    for r_speed in [12/33,.5,.75,1.]:
        for r_clear in [.25,.5,.75,1.]:
            ratio.append({'speed_ratio':r_speed,'clearance_ratio':r_clear,
                          'retained_excess_stress_ratio':r_speed/r_clear,
                          'stress_increases':int(r_speed/r_clear>1)})
    write_csv(OUT/'rate_ratio_sensitivity.csv',ratio)

    # Conditioned physical scale: alpha=0.10; L=10kb; WT total clearance 6 min^-1,
    # yielding 10-second turnover at speed 33kb/min. Synthetic, not fitted in vivo.
    alpha=.10; L=10.; k_wt=6.;v_wt=33.;v_dep=12.
    initial_T=source_turns_per_min(v_wt,alpha)/k_wt
    initial_sigma=initial_T*BP_PER_TURN/(L*1000)
    step_rows=[]
    for clearance in [k_wt/4,k_wt/2]:
        for second in np.linspace(0,180,181):
            state=propagate((initial_T,0.,0.,initial_T),Interval(second/60,v_dep,alpha,clearance,0.))
            step_rows.append({'depleted_clearance_ratio':clearance/k_wt,'time_after_switch_seconds':second,
                              'delta_sigma':state[0]*BP_PER_TURN/(L*1000),
                              'generated_after_switch_turns':state[3]-initial_T,
                              'removed_after_switch_turns':state[1],
                              'inventory_turns':state[0]})
    write_csv(OUT/'depletion_step.csv',step_rows)

    # Demonstration of long geometrical recovery after fast torsional relaxation;
    # parameters are hypothetical, not experimental measurements.
    memory=[]
    for sec in np.linspace(0,3600,241):
        memory.append({'time_min':sec/60,'excess_torsion_fraction':float(np.exp(-sec/2.)),
                       'slow_geometry_fraction':float(normalized_structural_release(sec,2.,900.)),
                       'equal_rate_control':float(normalized_structural_release(sec,900.,900.))})
    write_csv(OUT/'two_stage_release.csv',memory)
    summary={'date':'2026-10-31','purpose':'conditional winding-turn budget; not topology-resolved or fitted to chromosome strain',
             'experimental_inputs':{'wildtype_velocity_kb_min':33,'gapr_depleted_late_velocity_kb_min':12,
                                    'experimental_source':'Guo et al., Cell 2018 Fig.3G; late depletion window differs in initiation and time',
                                    'bp_per_turn':BP_PER_TURN},
             'hypotheses':{'delta_sigma_target':.05,'domains_kb':domains,
                           'retained_input_fractions':fractions,
                           'clearance_ratios_sensitivity':[.25,.5],
                           'step_example_L_kb':L,'step_example_retained_fraction':alpha,
                           'step_example_k_wt_per_min':k_wt,
                           'structural_tau_seconds':900,'topological_tau_seconds':2},
             'main_results':{'wt_turns_per_second':turns_per_second(v_wt),
                             'late_depletion_turns_per_second':turns_per_second(v_dep),
                             'turns_to_delta_sigma_0p05_in_10kb':stress_inventory(.05,10),
                             'wt_full_retention_build_seconds_10kb':no_sink_build_seconds(.05,10,v_wt,1),
                             'wt_full_retention_build_seconds_100kb':no_sink_build_seconds(.05,100,v_wt,1),
                             'speed_ratio':v_dep/v_wt,
                             'stress_ratio_if_clearance_quarters':depletion_ratio(v_wt,v_dep,1,.25),
                             'stress_ratio_if_clearance_halves':depletion_ratio(v_wt,v_dep,1,.5),
                             'step_wt_steady_excess_sigma':initial_sigma,
                             'step_dep_sigma_if_clearance_quarters':steady_sigma(v_dep,L,alpha,k_wt/4),
                             'step_dep_sigma_if_clearance_halves':steady_sigma(v_dep,L,alpha,k_wt/2)},
             'notes':['q is turn-equivalent, not conserved linking number for a branched chromosome',
                      'retained fraction, domain length and removal rates are not measured',
                      'in vitro topo stimulation factors are not assigned as in vivo clearance factors',
                      'independent T7 torque data do not calibrate Caulobacter motor',
                      'structural relaxation is a separate dynamical variable, not directly compared to measured curves']}
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    return summary

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
