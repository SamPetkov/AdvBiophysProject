"""Configure a C0 build of the authors' ChromMaxEnt4D (HEAD 13183a8) without touching physics.
Changes: (1) leading Python-style docstring -> C++ comment (did not compile); (2) define
use_fork_distribution=false (definition removed upstream in 8b8ca43, still referenced in files.h);
(3) run settings (threads, stage 30, paths, warm start from converged energies, learning rates,
constant moves per round instead of sqrt growth); (4) keep every round's configuration (sampling).
usage: python3 c0_make.py RUNDIR THREADS IT_STEPS MC_MOVES BURN_IN LEARNING_RATE"""
import pathlib, shutil, sys
src = pathlib.Path.home() / 'harju_c0/ChromMaxEnt4D'
run = pathlib.Path(sys.argv[1]).resolve()
threads, it_steps, mc_moves, burn = map(int, sys.argv[2:6])
lr = float(sys.argv[6])
build = run / 'build'
build.mkdir(parents=True, exist_ok=True)
for f in src.glob('*.h'):
    shutil.copy(f, build)
s = (src / 'main.cpp').read_text()
i = s.index('"""'); j = s.index('"""', i + 3)
s = s[:i] + '/*' + s[i + 3:j] + '*/' + s[j + 3:]
def rep(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)
rep('const int number_of_threads = 30;', f'const int number_of_threads = {threads};')
rep('const std::vector<int> stages = {10};', 'const std::vector<int> stages = {30};')
rep('const int mc_moves = 4e6;', f'const int mc_moves = {mc_moves};')
rep('const int burn_in_steps = 3e7;', f'const int burn_in_steps = {burn};')
rep('const int it_steps = 80;', f'const int it_steps = {it_steps};')
rep('bool initConfig = true;', 'bool initConfig = false;')
rep('std::string energy_data_folder = configuration_data_folder;', 'std::string energy_data_folder = "converged30/";')
rep('std::string energy_data_iteration = std::to_string(init_config_number);', 'std::string energy_data_iteration = "100";')
rep('std::string dir = "/";', f'std::string dir = "{run}/";')
rep('std::string HiC_file = dir + "Input/GSM1120456_Laublab_BglII_HiC_NA1000_cellcycle_10min_overlap_after_normalization_rotated_rescaled_t0.txt";',
    'std::string HiC_file = dir + "Input/processed_30min.txt";')
rep('double learning_rate{ 0.05 };', f'double learning_rate{{ {lr} }};')
rep('double learning_rate_means { 0.5 };', 'double learning_rate_means { 0 };')
rep('double learning_rate_separations { 0.5 };', 'double learning_rate_separations { 0 };')
assert s.count('std::round(mc_moves * sqrt(step+1))') >= 3
s = s.replace('std::round(mc_moves * sqrt(step+1))', 'mc_moves')
rep('bool initEnerg =true;', 'bool initEnerg =true;\nbool use_fork_distribution = false; // C0 fix: definition removed upstream (8b8ca43), still referenced in files.h')
(build / 'main.cpp').write_text(s)
f = (build / 'files.h').read_text()
old = '    std::remove(fn_old.str().c_str());'
assert f.count(old) == 1
(build / 'files.h').write_text(f.replace(old, '    // C0: keep all configurations (upstream deletes the previous round here)'))
print('configured', build)
