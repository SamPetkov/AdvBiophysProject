"""Configure a C1 build of the authors' ChromMaxEnt4D (HEAD 13183a8). No physics is changed.

Edits (each asserted):
 1. leading Python-style docstring -> C++ comment (did not compile);
 2. define use_fork_distribution = false (definition removed upstream in 8b8ca43, still referenced);
 3. per-thread forks: lin_length[l % number_of_stages] -> lin_length[l] in main.cpp (ori statistics and
    clean_up). Required once threads carry different forks; identical behaviour for a single fork;
 4. optional: read the per-thread fork table with the authors' own read_fork_distribution() right after
    read_input_data() (the call removed in 8b8ca43), file Input/fork_distributions/c1_stage_<t>.txt;
 5. run settings: stage, threads, paths, warm start from warm/Energies/*_0.txt, learning rate for the
    Hi-C energies (the authors' 0.05), position/separation learning off (separation energy kept fixed),
    the authors' schedule mc_moves*sqrt(step+1) with 80 rounds unless --const;
 6. keep every round's configuration (upstream deletes the previous round).
usage: python3 c1_make.py RUNDIR STAGE THREADS IT_STEPS MC_MOVES BURN_IN LR FORKTABLE(yes|no) SCHEDULE(sqrt|const) [INIT_DIR INIT_ITER]
 8. optional (env C1_SEP_LR > 0): learn the ori-separation energy at that rate (the authors' default is 0.5),
    averaging the measured separation over threads whose ori is replicated (the released code divides by all
    threads, diluting it once some threads carry no fork; the authors' removed weighting code restricted it);
 7. optional continuation: start configurations AND energies from INIT_DIR (relative to RUNDIR) at round INIT_ITER
    (the authors' own initConfig / initEnerg readers; the previous run must have kept its configurations).
"""
import os
import pathlib
import shutil
import sys

src = pathlib.Path.home() / 'harju_c0/ChromMaxEnt4D'
run = pathlib.Path(sys.argv[1]).resolve()
stage = int(sys.argv[2])
threads, it_steps, mc_moves, burn = map(int, sys.argv[3:7])
lr = float(sys.argv[7])
forktable = sys.argv[8] == 'yes'
schedule = sys.argv[9]
init_dir = sys.argv[10] if len(sys.argv) > 11 else None
init_iter = sys.argv[11] if len(sys.argv) > 11 else None
build = run / 'build'
build.mkdir(parents=True, exist_ok=True)
for f in src.glob('*.h'):
    shutil.copy(f, build)
s = (src / 'main.cpp').read_text()
i = s.index('"""'); j = s.index('"""', i + 3)
s = s[:i] + '/*' + s[i + 3:j] + '*/' + s[j + 3:]


def rep(old, new, count=1):
    global s
    assert s.count(old) == count, (old, s.count(old))
    s = s.replace(old, new)


rep('const int number_of_threads = 30;', f'const int number_of_threads = {threads};')
rep('const std::vector<int> stages = {10};', f'const std::vector<int> stages = {{{stage}}};')
rep('const int mc_moves = 4e6;', f'const int mc_moves = {mc_moves};')
rep('const int burn_in_steps = 3e7;', f'const int burn_in_steps = {burn};')
rep('const int it_steps = 80;', f'const int it_steps = {it_steps};')
if init_dir is None:
    rep('bool initConfig = true;', 'bool initConfig = false;')
    rep('std::string energy_data_folder = configuration_data_folder;', 'std::string energy_data_folder = "warm/";')
    rep('std::string energy_data_iteration = std::to_string(init_config_number);', 'std::string energy_data_iteration = "0";')
else:
    rep('std::string configuration_data_folder = "configurations/";', f'std::string configuration_data_folder = "{init_dir}/";')
    rep('int init_config_number = 80;', f'int init_config_number = {int(init_iter)};')
    rep('int update_cap_onset {5};', 'int update_cap_onset {-1};  // C1 continuation: keep the update cap from round 0')
rep('std::string dir = "/";', f'std::string dir = "{run}/";')
rep('std::string HiC_file = dir + "Input/GSM1120456_Laublab_BglII_HiC_NA1000_cellcycle_10min_overlap_after_normalization_rotated_rescaled_t0.txt";',
    f'std::string HiC_file = dir + "Input/processed_{stage}min.txt";')
rep('double learning_rate{ 0.05 };', f'double learning_rate{{ {lr} }};')
rep('double learning_rate_means { 0.5 };', 'double learning_rate_means { 0 };')
sep_lr = float(os.environ.get('C1_SEP_LR', '0'))
rep('double learning_rate_separations { 0.5 };', f'double learning_rate_separations {{ {sep_lr} }};')
if sep_lr > 0:
    rep('z_separation_data_tot[l%number_of_stages][i] += z_separation_data[l][i]/number_of_threads*number_of_stages/',
        'z_separation_data_tot[l%number_of_stages][i] += z_separation_data[l][i]/std::max(1, c1_n_rep_sep[i])/')
    rep('        for (int l=0; l < number_of_threads; l++) { //JM: calculation of average z coordinates',
        '        std::vector<int> c1_n_rep_sep(sites_constrained_separation.size(), 0); // C1: replicated threads per site\n'
        '        for (int l = 0; l < number_of_threads; l++)\n'
        '            for (int i = 0; i < (int)sites_constrained_separation.size(); i++)\n'
        '                if (is_replicated[l][sites_constrained_separation[i]]) c1_n_rep_sep[i]++;\n'
        '        for (int l=0; l < number_of_threads; l++) { //JM: calculation of average z coordinates')
rep('lin_length[l%number_of_stages]', 'lin_length[l]', count=6)
rep('bool initEnerg =true;', 'bool initEnerg =true;\nbool use_fork_distribution = false; // C1 build fix: definition removed upstream (8b8ca43), still referenced in files.h')
if forktable:
    rep('    read_input_data();\n', '    read_input_data();\n    read_fork_distribution("c1"); // C1: per-thread forks (authors\' reader; call removed in 8b8ca43)\n')
if schedule == 'const':
    assert s.count('std::round(mc_moves * sqrt(step+1))') >= 3
    s = s.replace('std::round(mc_moves * sqrt(step+1))', 'mc_moves')
(build / 'main.cpp').write_text(s)
f = (build / 'files.h').read_text()
old = '    std::remove(fn_old.str().c_str());'
assert f.count(old) == 1
(build / 'files.h').write_text(f.replace(old, '    // C1: keep all configurations (upstream deletes the previous round here)'))
if os.environ.get('C1_NO_TRANS', '0') == '1':
    # C2-A truth model only: no interaction energy between the two SISTER copies (a replicated ring monomer and a
    # linear-copy monomer). Contacts are still counted; parent (unreplicated) monomers keep their energies with
    # both sisters (Eq. S1 cis-like pairs). The moving copy is identified by the polymer reference passed in.
    e = (build / 'energy_changes.h').read_text()
    old_e = '    double energy_change = 0;\n'
    assert e.count(old_e) == 1
    e = e.replace(old_e, old_e + '    const bool c2_moving_ring = (&polym == &polymer[thread_num]); // C2-A\n', 1)
    ring_hdrs = ['for (auto elem : locations[thread_num][{ prop_move1[0],prop_move1[1],prop_move1[2] }]) {',
                 'for (auto elem : locations[thread_num][{ polym[(site + 1) % pol_length][0],polym[(site + 1) % pol_length][1],polym[(site + 1) % pol_length][2] }]) {']
    lin_hdrs = ['for (auto elem : locations_lin[thread_num][{ prop_move1[0],prop_move1[1],prop_move1[2] }]) {',
                'for (auto elem : locations_lin[thread_num][{ polym[(site + 1) % pol_length][0],polym[(site + 1) % pol_length][1],polym[(site + 1) % pol_length][2] }]) {']
    for h in ring_hdrs:
        assert e.count(h) == 1, h
        e = e.replace(h, h + ' if (!c2_moving_ring && is_replicated[thread_num][elem*reduction_factor]) continue; // C2-A: no sister-sister energy')
    for h in lin_hdrs:
        assert e.count(h) == 1, h
        e = e.replace(h, h + ' if (c2_moving_ring && is_replicated[thread_num][(site+1)%pol_length]) continue; // C2-A: no sister-sister energy')
    (build / 'energy_changes.h').write_text(e)
    print('C2-A: sister-sister interaction energies removed (truth model)')
print('configured', build)
