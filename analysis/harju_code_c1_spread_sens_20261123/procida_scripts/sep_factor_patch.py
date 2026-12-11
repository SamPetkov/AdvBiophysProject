"""Fork-coupled ori separation (docs/HARJU_CODE_C1_SPREAD_SENSITIVITY_20261123.md, declared 25 Nov).

Applied to a build directory AFTER c1_make.py (which must have been run with C1_SEP_LR > 0). Edits (each asserted):
 1. global.h: extern std::vector<double> c1_sep_factor;
 2. main.cpp: define c1_sep_factor (default 1.0 per thread) and read it from <run>/sep_factor.txt after the inputs
    (one value per thread; missing file or too few values -> exception); the factors are printed;
 3. energy_changes.h: the separation term of delta_E_other is multiplied by c1_sep_factor[thread_num];
 4. main.cpp: the learned separation is averaged over replicated threads with factor > 0 (C1 averaging otherwise).
With every factor 1.0 the arithmetic is identical (x * 1.0 == x; (f > 0 ? x : 0.0) == x).
Optional --fixed-seed: replace the time-based seed by 12345 + thread index (validation runs only).
usage: python3 sep_factor_patch.py BUILD_DIR [--fixed-seed]
"""
import pathlib
import sys

b = pathlib.Path(sys.argv[1]).resolve()
fixed_seed = "--fixed-seed" in sys.argv[2:] or "--seed-only" in sys.argv[2:]
seed_only = "--seed-only" in sys.argv[2:]   # validation reference: the unpatched build with the fixed seed only


def edit(name, pairs):
    p = b / name
    s = p.read_text()
    for old, new in pairs:
        assert s.count(old) == 1, (name, old, s.count(old))
        s = s.replace(old, new)
    p.write_text(s)


if seed_only:
    edit("main.cpp", [("RandomGenerator(int(time_now) + i, pol_length, lin_length[i], oriC)",
                       "RandomGenerator(12345 + i, pol_length, lin_length[i], oriC) /* C1-F validation: fixed seed */")])
    print("C1-F seed only", b)
    sys.exit(0)
edit("global.h", [("extern std::vector<std::unordered_map<int, double>> energy_separation_map;",
                   "extern std::vector<std::unordered_map<int, double>> energy_separation_map;\n"
                   "extern std::vector<double> c1_sep_factor; // C1-F: per-thread separation factor")])
edit("energy_changes.h", [(
    "        energy_change += energy_separation_map[stage][moved_site1] * (std::abs(other_polym[moved_site1][2] - prop_move1[2]) - std::abs(other_polym[moved_site1][2] - polym[moved_site1][2]));",
    "        energy_change += c1_sep_factor[thread_num] * energy_separation_map[stage][moved_site1] * (std::abs(other_polym[moved_site1][2] - prop_move1[2]) - std::abs(other_polym[moved_site1][2] - polym[moved_site1][2])); // C1-F")])
main = [
    ("std::vector<std::unordered_map<int, double>> energy_separation_map(number_of_stages, std::unordered_map<int, double>());",
     "std::vector<std::unordered_map<int, double>> energy_separation_map(number_of_stages, std::unordered_map<int, double>());\n"
     "std::vector<double> c1_sep_factor(number_of_threads, 1.0); // C1-F: per-thread separation factor"),
    ('    read_fork_distribution("c1"); // C1: per-thread forks (authors\' reader; call removed in 8b8ca43)\n',
     '    read_fork_distribution("c1"); // C1: per-thread forks (authors\' reader; call removed in 8b8ca43)\n'
     '    { // C1-F: per-thread separation factors\n'
     '        std::ifstream ff(dir + "sep_factor.txt");\n'
     '        if (ff.fail()) { throw std::invalid_argument("C1-F: missing sep_factor.txt"); }\n'
     '        for (int l = 0; l < number_of_threads; l++) { if (!(ff >> c1_sep_factor[l])) { throw std::invalid_argument("C1-F: sep_factor.txt has too few values"); } }\n'
     '        std::cout << "C1-F sep factors:"; for (int l = 0; l < number_of_threads; l++) { std::cout << " " << c1_sep_factor[l]; } std::cout << std::endl;\n'
     '    }\n'),
    ("                if (is_replicated[l][sites_constrained_separation[i]]) c1_n_rep_sep[i]++;",
     "                if (is_replicated[l][sites_constrained_separation[i]] && c1_sep_factor[l] > 0) c1_n_rep_sep[i]++; // C1-F"),
    ("z_separation_data_tot[l%number_of_stages][i] += z_separation_data[l][i]/std::max(1, c1_n_rep_sep[i])/",
     "z_separation_data_tot[l%number_of_stages][i] += (c1_sep_factor[l] > 0 ? z_separation_data[l][i] : 0.0)/std::max(1, c1_n_rep_sep[i])/"),
]
edit("main.cpp", main)
if fixed_seed:
    edit("main.cpp", [("RandomGenerator(int(time_now) + i, pol_length, lin_length[i], oriC)",
                       "RandomGenerator(12345 + i, pol_length, lin_length[i], oriC) /* C1-F validation: fixed seed */")])
print("C1-F patched", b, "(fixed seed)" if fixed_seed else "")
