// Phase 24 Track B (L1 v2): Audit-Proof 3D Two-Sister Braided Polymer (Precatenane) MC
// Upgrades over v1:
//   1) Larger global crankshaft arc (k up to N/3) at low rate (0.8%) + 99.2% exact swept-triangle
//      local isotopy for full two-sided tight==loose equilibration even at high Ca.
//   2) Optional cylindrical Caulobacter nucleoid confinement: x^2 + y^2 <= R_conf^2 (D = 630 nm -> R = 315 nm),
//      using a z-aligned racetrack torus initialization that fits cleanly inside the cylinder.
//   3) Optional ParABS pulling force F_pN (kBT = 4.114 pN*nm) applied along z between antipodal sites
//      (0 and N/2) of Sister 2 (pull_mode="sister2") or both sisters ("both"), measuring Sister 1 and
//      Sister 2 observables SEPARATELY to test mechanical tension transfer across precatenanes!
//
// Compile: g++ -O3 -std=c++17 precatenane_3d_mc_v2.cpp -o precatenane_3d_mc_v2.exe
// Usage:   precatenane_3d_mc_v2.exe <mode> <N> <Ca> <a_nm> <lp_nm> <deff_nm> <R_conf_nm> <F_pN> <pull_mode> <burn> <prod> <seed> <init_type> <out_json>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;
static constexpr double KBT_PN_NM = 4.114;

struct Vec3 {
    double x, y, z;
    Vec3 operator+(const Vec3& o) const { return {x + o.x, y + o.y, z + o.z}; }
    Vec3 operator-(const Vec3& o) const { return {x - o.x, y - o.y, z - o.z}; }
    Vec3 operator*(double s) const { return {x * s, y * s, z * s}; }
};

inline double dot(const Vec3& a, const Vec3& b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
inline double norm2(const Vec3& a) { return dot(a, a); }
inline double norm(const Vec3& a) { return std::sqrt(norm2(a)); }

inline Vec3 rotate_axis(const Vec3& p, const Vec3& o, const Vec3& u, double c, double s) {
    Vec3 v = p - o;
    Vec3 uv = cross(u, v);
    double udv = dot(u, v);
    return o + v * c + uv * s + u * (udv * (1.0 - c));
}

double calibrate_kappa(double a_nm, double lp_nm) {
    double target = std::exp(-a_nm / lp_nm);
    double lo = 1e-6, hi = 1e4;
    for (int it = 0; it < 100; ++it) {
        double mid = 0.5 * (lo + hi);
        double L = (mid > 50.0) ? (1.0 - 1.0 / mid) : (1.0 / std::tanh(mid) - 1.0 / mid);
        if (L < target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

inline double seg_seg_dist2(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2) {
    Vec3 d1 = q1 - p1, d2 = q2 - p2, r = p1 - p2;
    double a = dot(d1, d1), e = dot(d2, d2), f = dot(d2, r);
    double s = 0.0, t = 0.0;
    const double EPS = 1e-12;
    if (a <= EPS && e <= EPS) return dot(r, r);
    if (a <= EPS) {
        t = std::clamp(f / e, 0.0, 1.0);
    } else {
        double c = dot(d1, r);
        if (e <= EPS) {
            s = std::clamp(-c / a, 0.0, 1.0);
        } else {
            double b = dot(d1, d2);
            double denom = a * e - b * b;
            s = (denom > EPS) ? std::clamp((b * f - c * e) / denom, 0.0, 1.0) : 0.0;
            t = (b * s + f) / e;
            if (t < 0.0) { t = 0.0; s = std::clamp(-c / a, 0.0, 1.0); }
            else if (t > 1.0) { t = 1.0; s = std::clamp((b - c) / a, 0.0, 1.0); }
        }
    }
    return norm2((p1 + d1 * s) - (p2 + d2 * t));
}

inline double solid_angle_tri(const Vec3& u, const Vec3& v, const Vec3& w) {
    double lu = norm(u), lv = norm(v), lw = norm(w);
    double num = dot(u, cross(v, w));
    double den = lu * lv * lw + dot(u, v) * lw + dot(v, w) * lu + dot(w, u) * lv;
    return 2.0 * std::atan2(num, den);
}

inline double gauss_seg_seg(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    Vec3 p00 = a - c, p10 = b - c, p11 = b - d, p01 = a - d;
    return -(solid_angle_tri(p00, p10, p11) + solid_angle_tri(p00, p11, p01));
}

double total_gauss_linking(const std::vector<Vec3>& c1, const std::vector<Vec3>& c2) {
    int n1 = (int)c1.size(), n2 = (int)c2.size();
    double sum = 0.0;
    for (int i = 0; i < n1; ++i) {
        const Vec3& a = c1[i];
        const Vec3& b = c1[(i + 1) % n1];
        for (int j = 0; j < n2; ++j) sum += gauss_seg_seg(a, b, c2[j], c2[(j + 1) % n2]);
    }
    return sum / (4.0 * PI);
}

inline bool seg_bbox_far(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2, double d) {
    if (std::max(p2.x, q2.x) < std::min(p1.x, q1.x) - d || std::min(p2.x, q2.x) > std::max(p1.x, q1.x) + d) return true;
    if (std::max(p2.y, q2.y) < std::min(p1.y, q1.y) - d || std::min(p2.y, q2.y) > std::max(p1.y, q1.y) + d) return true;
    if (std::max(p2.z, q2.z) < std::min(p1.z, q1.z) - d || std::min(p2.z, q2.z) > std::max(p1.z, q1.z) + d) return true;
    return false;
}

inline bool seg_tri_intersect(const Vec3& c, const Vec3& d,
                              const Vec3& v0, const Vec3& v1, const Vec3& v2) {
    double txmin = std::min({v0.x, v1.x, v2.x}), txmax = std::max({v0.x, v1.x, v2.x});
    if (std::max(c.x, d.x) < txmin - 1e-9 || std::min(c.x, d.x) > txmax + 1e-9) return false;
    double tymin = std::min({v0.y, v1.y, v2.y}), tymax = std::max({v0.y, v1.y, v2.y});
    if (std::max(c.y, d.y) < tymin - 1e-9 || std::min(c.y, d.y) > tymax + 1e-9) return false;
    double tzmin = std::min({v0.z, v1.z, v2.z}), tzmax = std::max({v0.z, v1.z, v2.z});
    if (std::max(c.z, d.z) < tzmin - 1e-9 || std::min(c.z, d.z) > tzmax + 1e-9) return false;
    Vec3 e1 = v1 - v0, e2 = v2 - v0, dir = d - c;
    Vec3 h = cross(dir, e2);
    double a = dot(e1, h);
    if (std::abs(a) < 1e-13) return true;
    double f = 1.0 / a;
    Vec3 s = c - v0;
    double u = f * dot(s, h);
    if (u < -1e-9 || u > 1.0 + 1e-9) return false;
    Vec3 q = cross(s, e1);
    double v = f * dot(dir, q);
    if (v < -1e-9 || u + v > 1.0 + 1e-9) return false;
    double t = f * dot(e2, q);
    return (t >= -1e-9 && t <= 1.0 + 1e-9);
}

// Build closed twin rings (elongated ellipse in x-z plane so it fits inside cylinder x^2+y^2 <= R_conf^2 when R_conf > 0!)
// Vertex 0 sits near z_min and vertex N/2 sits near z_max so pulling along z acts cleanly between 0 and N/2!
void init_linked_rings_v2(int N, int Ca, double a_nm, double deff_nm, double R_conf_nm,
                          const std::string& init_type, std::vector<Vec3>& c1, std::vector<Vec3>& c2) {
    double L = N * a_nm;
    double r_tight = std::max(0.95 * deff_nm, 0.70 * deff_nm + 2.0);
    double r_loose_target = std::max(2.5 * deff_nm, 0.06 * L / (2.0 * PI));
    double r_minor = (init_type == "loose") ? r_loose_target : r_tight;
    if (R_conf_nm > 0.0) {
        r_minor = std::min(r_minor, 0.15 * R_conf_nm);
        r_minor = std::max(r_minor, 0.90 * deff_nm);
    }
    if (Ca > 0) {
        double r_cap = (L / (2.0 * PI)) / std::sqrt((double)Ca * (double)Ca + 5.0);
        r_minor = std::min(r_minor, 0.85 * r_cap);
        if (r_minor < 0.80 * deff_nm) r_minor = 0.80 * deff_nm;
    }

    // Centerline ellipse in x-z plane: x_c(t) = Rx * sin(t), z_c(t) = -Rz * cos(t)
    // At t = 0: (0, 0, -Rz); at t = pi (i = N/2): (0, 0, +Rz).
    // Choose Rx <= 0.72 * R_conf_nm if confined, else circular Rx = Rz (tight) or folded ellipse (loose)!
    double aspect_x = 1.0; // Rx / Rz
    if (R_conf_nm > 0.0) {
        // Approximate perimeter ~ 2*pi * sqrt((Rx^2 + Rz^2)/2) -> pick Rx = 0.55 * R_conf_nm
        double R_circ = L / (2.0 * PI);
        double Rx_max = 0.55 * (R_conf_nm - r_minor - deff_nm);
        aspect_x = std::min(1.0, Rx_max / std::max(1.0, R_circ));
    } else if (init_type == "loose") {
        // Start from a MORE COMPACT folded/creased ellipse so tight (wide) and loose (compact) bracket equilibrium!
        aspect_x = 0.35;
    }

    auto eval_curve = [&](double t, double scale_R, double phase) -> Vec3 {
        double Rz = scale_R;
        double Rx = scale_R * aspect_x;
        // Centerline point and tangent in x-z plane
        double xc = Rx * std::sin(t);
        double zc = -Rz * std::cos(t);
        Vec3 T = {Rx * std::cos(t), 0.0, Rz * std::sin(t)};
        double tl = norm(T);
        T = T * (1.0 / tl);
        // Normal in x-z plane (outward) and binormal along +y
        Vec3 Nv = {T.z, 0.0, -T.x};
        Vec3 Bv = {0.0, 1.0, 0.0};
        if (Ca == 0) {
            double shift = (phase < 1.0 ? -1.0 : 1.0) * (init_type == "loose" ? 2.5 * deff_nm : 1.2 * deff_nm);
            return {xc, shift, zc};
        }
        double phi = Ca * t + phase;
        return Vec3{xc, 0.0, zc} + Nv * (r_minor * std::cos(phi)) + Bv * (r_minor * std::sin(phi));
    };

    auto build_curve = [&](double phase, std::vector<Vec3>& pts) {
        const int M = 8000;
        double scale_R = L / (2.0 * PI * std::sqrt(0.5 * (1.0 + aspect_x * aspect_x)));
        // Rescale so arc length equals L approximately before exact SHAKE projection
        auto sample = [&](double sc) {
            std::vector<double> ts(M + 1), ss(M + 1, 0.0);
            Vec3 prev = eval_curve(0.0, sc, phase);
            ts[0] = 0.0;
            for (int k = 1; k <= M; ++k) {
                ts[k] = 2.0 * PI * k / M;
                Vec3 cur = eval_curve(ts[k], sc, phase);
                ss[k] = ss[k - 1] + norm(cur - prev);
                prev = cur;
            }
            return std::make_pair(ts, ss);
        };
        for (int adj = 0; adj < 4; ++adj) {
            auto [ts, ss] = sample(scale_R);
            scale_R *= (L / ss[M]);
        }
        auto [ts, ss] = sample(scale_R);
        double total_s = ss[M];
        pts.resize(N);
        int k = 0;
        for (int i = 0; i < N; ++i) {
            double target_s = total_s * i / N;
            while (k < M - 1 && ss[k + 1] < target_s) ++k;
            double frac = (ss[k + 1] > ss[k]) ? (target_s - ss[k]) / (ss[k + 1] - ss[k]) : 0.0;
            pts[i] = eval_curve(ts[k] + frac * (ts[k + 1] - ts[k]), scale_R, phase);
        }
        // SHAKE exact bond projection
        for (int iter = 0; iter < 6000; ++iter) {
            double max_err = 0.0;
            for (int i = 0; i < N; ++i) {
                int j = (i + 1) % N;
                Vec3 d = pts[j] - pts[i];
                double len = norm(d);
                double err = std::abs(len - a_nm);
                if (err > max_err) max_err = err;
                Vec3 corr = d * (0.5 * (len - a_nm) / len);
                pts[i] = pts[i] + corr;
                pts[j] = pts[j] - corr;
            }
            if (max_err < 1e-11) break;
        }
    };
    build_curve(0.0, c1);
    build_curve(PI, c2);
}

double min_ev_distance(const std::vector<Vec3>& c1, const std::vector<Vec3>& c2, bool two_rings) {
    int N = (int)c1.size();
    double best2 = 1e30;
    auto check_intra = [&](const std::vector<Vec3>& c) {
        for (int i = 0; i < N; ++i)
            for (int j = i + 2; j < N; ++j) {
                if (i == 0 && j == N - 1) continue;
                best2 = std::min(best2, seg_seg_dist2(c[i], c[(i + 1) % N], c[j], c[(j + 1) % N]));
            }
    };
    check_intra(c1);
    if (two_rings) {
        check_intra(c2);
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j)
                best2 = std::min(best2, seg_seg_dist2(c1[i], c1[(i + 1) % N], c2[j], c2[(j + 1) % N]));
    }
    return std::sqrt(best2);
}

int run_selftest() {
    for (double R_conf : {0.0, 315.0}) {
        for (int Ca : {0, 10, 20}) {
            for (std::string itype : {"tight", "loose"}) {
                std::vector<Vec3> r1, r2;
                init_linked_rings_v2(120, Ca, 20.0, 5.0, R_conf, itype, r1, r2);
                double lk = total_gauss_linking(r1, r2);
                double dmin = min_ev_distance(r1, r2, true);
                double max_rxy = 0.0, max_berr = 0.0;
                for (int i = 0; i < 120; ++i) {
                    max_rxy = std::max(max_rxy, std::hypot(r1[i].x, r1[i].y));
                    max_rxy = std::max(max_rxy, std::hypot(r2[i].x, r2[i].y));
                    max_berr = std::max(max_berr, std::abs(norm(r1[(i + 1) % 120] - r1[i]) - 20.0));
                    max_berr = std::max(max_berr, std::abs(norm(r2[(i + 1) % 120] - r2[i]) - 20.0));
                }
                if (std::abs(std::abs(lk) - Ca) > 1e-6 || dmin < 5.0 || max_berr > 1e-8 ||
                    (R_conf > 0.0 && max_rxy >= R_conf - 2.5)) {
                    std::cerr << "FAIL init R_conf=" << R_conf << " Ca=" << Ca << " " << itype
                              << " Lk=" << lk << " dmin=" << dmin << " max_rxy=" << max_rxy << "\n";
                    return 1;
                }
            }
        }
    }
    std::cout << "SELFTEST_V2 PASSED\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) return 1;
    std::string mode = argv[1];
    if (mode == "selftest") return run_selftest();
    if (argc < 15) { std::cerr << "Expected 14 args\n"; return 1; }

    int N = std::stoi(argv[2]);
    int Ca = std::stoi(argv[3]);
    double a_nm = std::stod(argv[4]);
    double lp_nm = std::stod(argv[5]);
    double deff_nm = std::stod(argv[6]);
    double R_conf_nm = std::stod(argv[7]); // 0 = unconfined; 315.0 = D=630 nm Caulobacter cylinder
    double F_pN = std::stod(argv[8]);      // 0 = zero tension; >0 = axial pull between 0 and N/2
    std::string pull_mode = argv[9];       // "none" | "sister2" | "both"
    long long sweeps_burn = std::stoll(argv[10]);
    long long sweeps_prod = std::stoll(argv[11]);
    uint64_t seed = std::stoull(argv[12]);
    std::string init_type = argv[13];
    std::string out_json = argv[14];

    bool two_rings = (mode == "catenane");
    double p_local = 0.992; // 99.2% fast swept-triangle isotopy + 0.8% large global crankshaft (k up to N/3)
    int max_k = std::min(40, N / 3);
    double kappa = calibrate_kappa(a_nm, lp_nm);
    double inv_a2 = 1.0 / (a_nm * a_nm);
    double deff2 = deff_nm * deff_nm;
    double r_wall_eff = (R_conf_nm > 0.0) ? (R_conf_nm - 0.5 * deff_nm) : 0.0;
    double r_wall2 = r_wall_eff * r_wall_eff;
    double f_beta = F_pN / KBT_PN_NM; // 1/nm
    int half_N = N / 2;

    std::vector<Vec3> c1, c2;
    init_linked_rings_v2(N, two_rings ? Ca : 0, a_nm, deff_nm, R_conf_nm, init_type, c1, c2);
    double lk_init = two_rings ? total_gauss_linking(c1, c2) : 0.0;

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    std::vector<Vec3> trial(N);
    long long total_sweeps = sweeps_burn + sweeps_prod;
    int moves_per_sweep = two_rings ? (2 * N) : N;

    std::vector<int> seps;
    for (int s : {1, 2, 4, 6, 10, 15, 20, 25, 30, 40, 50, 60}) {
        if (s <= N / 2) seps.push_back(s);
    }
    int n_seps = (int)seps.size();
    // Separate Sister 1 (unpulled) and Sister 2 (pulled when pull_mode=="sister2")!
    std::vector<double> sum_R1(n_seps, 0.0), sum_R2(n_seps, 0.0);
    std::vector<std::vector<double>> q1_R(4, std::vector<double>(n_seps, 0.0));
    std::vector<std::vector<double>> q2_R(4, std::vector<double>(n_seps, 0.0));
    std::vector<long long> q_cnt(4, 0);
    double sum_Rg1 = 0.0, sum_Rg2 = 0.0, sum_dz1 = 0.0, sum_dz2 = 0.0, sum_inter = 0.0;
    long long n_samp = 0;
    long long sample_every = std::max(1LL, sweeps_prod / 600);

    auto pull_energy = [&](int which, const Vec3& p0, const Vec3& pH) -> double {
        if (f_beta == 0.0) return 0.0;
        if (pull_mode == "both" || (pull_mode == "sister2" && which == 1)) {
            return -f_beta * (pH.z - p0.z);
        }
        return 0.0;
    };

    for (long long sw = 0; sw < total_sweeps; ++sw) {
        for (int mv = 0; mv < moves_per_sweep; ++mv) {
            int which = two_rings ? ((U(rng) < 0.5) ? 0 : 1) : 0;
            std::vector<Vec3>& cur = (which == 0) ? c1 : c2;
            const std::vector<Vec3>& oth = (which == 0) ? c2 : c1;

            bool is_local = (U(rng) < p_local);
            int k = is_local ? 1 : (2 + (int)(U(rng) * (max_k - 1)));
            int i0 = (int)(U(rng) * N);
            int i1 = (i0 + k + 1) % N;

            Vec3 axis = cur[i1] - cur[i0];
            double ax_len = norm(axis);
            if (ax_len < 1e-9) continue;
            Vec3 u = axis * (1.0 / ax_len);

            double max_ang = is_local ? 1.05 : (1.3 / std::sqrt((double)k));
            double ang = (2.0 * U(rng) - 1.0) * max_ang;
            double ca = std::cos(ang), sa = std::sin(ang);

            // Build rotated vertices & check cylindrical wall first (ultra-cheap!)
            bool wall_hit = false;
            trial[0] = cur[i0];
            trial[k + 1] = cur[i1];
            Vec3 p0_new = cur[0], pH_new = cur[half_N];
            for (int m = 1; m <= k; ++m) {
                int idx = (i0 + m) % N;
                Vec3 pn = rotate_axis(cur[idx], cur[i0], u, ca, sa);
                if (r_wall2 > 0.0 && (pn.x * pn.x + pn.y * pn.y > r_wall2)) { wall_hit = true; break; }
                trial[m] = pn;
                if (idx == 0) p0_new = pn;
                if (idx == half_N) pH_new = pn;
            }
            if (wall_hit) continue;

            // Bending + pulling dE
            int i0_prev = (i0 - 1 + N) % N, i0_next = (i0 + 1) % N;
            int i1_prev = (i1 - 1 + N) % N, i1_next = (i1 + 1) % N;
            Vec3 e_in0 = cur[i0] - cur[i0_prev];
            Vec3 e_out0_old = cur[i0_next] - cur[i0], e_out0_new = trial[1] - cur[i0];
            Vec3 e_in1_old = cur[i1] - cur[i1_prev], e_in1_new = cur[i1] - trial[k];
            Vec3 e_out1 = cur[i1_next] - cur[i1];
            double dE = kappa * inv_a2 * (
                (dot(e_in0, e_out0_old) - dot(e_in0, e_out0_new)) +
                (dot(e_in1_old, e_out1) - dot(e_in1_new, e_out1))
            );
            dE += pull_energy(which, p0_new, pH_new) - pull_energy(which, cur[0], cur[half_N]);
            if (dE > 0.0 && U(rng) >= std::exp(-dE)) continue;

            // EV check (same ring + other ring)
            bool overlap = false;
            for (int m = 0; m <= k && !overlap; ++m) {
                int seg_a = (i0 + m) % N;
                const Vec3& p1 = trial[m];
                const Vec3& q1 = trial[m + 1];
                for (int r = k + 1; r < N; ++r) {
                    int seg_b = (i0 + r) % N;
                    if ((seg_a + 1) % N == seg_b || (seg_b + 1) % N == seg_a) continue;
                    const Vec3& p2 = cur[seg_b];
                    const Vec3& q2 = cur[(seg_b + 1) % N];
                    if (seg_bbox_far(p1, q1, p2, q2, deff_nm)) continue;
                    if (seg_seg_dist2(p1, q1, p2, q2) < deff2) { overlap = true; break; }
                }
            }
            if (overlap) continue;

            if (two_rings) {
                for (int m = 0; m <= k && !overlap; ++m) {
                    const Vec3& p1 = trial[m];
                    const Vec3& q1 = trial[m + 1];
                    for (int j = 0; j < N; ++j) {
                        const Vec3& p2 = oth[j];
                        const Vec3& q2 = oth[(j + 1) % N];
                        if (seg_bbox_far(p1, q1, p2, q2, deff_nm)) continue;
                        if (seg_seg_dist2(p1, q1, p2, q2) < deff2) { overlap = true; break; }
                    }
                }
                if (overlap) continue;
            }

            // Topology preservation
            if (is_local) {
                const Vec3& p_old = cur[i0_next];
                const Vec3& p_new = trial[1];
                const Vec3& v0 = cur[i0];
                const Vec3& v1 = cur[i1];
                bool crossed = false;
                for (int r = 2; r < N; ++r) {
                    int seg_b = (i0 + r) % N;
                    const Vec3& c = cur[seg_b];
                    const Vec3& d = cur[(seg_b + 1) % N];
                    if (seg_b != i0_prev && seg_tri_intersect(c, d, v0, p_old, p_new)) { crossed = true; break; }
                    if (seg_b != i1 && seg_tri_intersect(c, d, v1, p_old, p_new)) { crossed = true; break; }
                }
                if (!crossed && two_rings) {
                    for (int j = 0; j < N; ++j) {
                        const Vec3& c = oth[j];
                        const Vec3& d = oth[(j + 1) % N];
                        if (seg_tri_intersect(c, d, v0, p_old, p_new) ||
                            seg_tri_intersect(c, d, v1, p_old, p_new)) { crossed = true; break; }
                    }
                }
                if (crossed) continue;
            } else if (two_rings) {
                double d_omega = 0.0;
                for (int m = 0; m <= k; ++m) {
                    int seg_a = (i0 + m) % N;
                    const Vec3& a_old = cur[seg_a], &b_old = cur[(seg_a + 1) % N];
                    const Vec3& a_new = trial[m], &b_new = trial[m + 1];
                    for (int j = 0; j < N; ++j) {
                        const Vec3& c = oth[j], &d = oth[(j + 1) % N];
                        d_omega += gauss_seg_seg(a_new, b_new, c, d) - gauss_seg_seg(a_old, b_old, c, d);
                    }
                }
                if (std::abs(d_omega) > 2.0 * PI) continue;
            }

            for (int m = 1; m <= k; ++m) cur[(i0 + m) % N] = trial[m];
        }

        if (sw >= sweeps_burn && ((sw - sweeps_burn) % sample_every == 0)) {
            int qidx = (int)std::min(3LL, (4 * (sw - sweeps_burn)) / std::max(1LL, sweeps_prod));
            auto meas_ring = [&](const std::vector<Vec3>& c, std::vector<double>& sR,
                                 std::vector<std::vector<double>>& qR, double& sRg, double& sdz) {
                Vec3 cm = {0, 0, 0};
                for (const auto& p : c) cm = cm + p;
                cm = cm * (1.0 / N);
                double rg2 = 0.0;
                for (const auto& p : c) rg2 += norm2(p - cm);
                sRg += rg2 / N;
                sdz += (c[half_N].z - c[0].z);
                for (int si = 0; si < n_seps; ++si) {
                    int s = seps[si];
                    double r_acc = 0.0;
                    for (int i = 0; i < N; ++i) r_acc += norm(c[(i + s) % N] - c[i]);
                    sR[si] += r_acc / N;
                    qR[qidx][si] += r_acc / N;
                }
            };
            meas_ring(c1, sum_R1, q1_R, sum_Rg1, sum_dz1);
            if (two_rings) {
                meas_ring(c2, sum_R2, q2_R, sum_Rg2, sum_dz2);
                double d_inter = 0.0;
                for (int i = 0; i < N; ++i) {
                    double best2 = 1e30;
                    for (int j = 0; j < N; ++j) best2 = std::min(best2, norm2(c1[i] - c2[j]));
                    d_inter += std::sqrt(best2);
                }
                sum_inter += d_inter / N;
            }
            q_cnt[qidx] += 1;
            n_samp += 1;
        }
    }

    double lk_final = two_rings ? total_gauss_linking(c1, c2) : 0.0;
    double dmin_final = min_ev_distance(c1, c2, two_rings);
    double max_bond_err = 0.0, max_rxy = 0.0;
    for (int i = 0; i < N; ++i) {
        max_bond_err = std::max(max_bond_err, std::abs(norm(c1[(i + 1) % N] - c1[i]) - a_nm));
        max_rxy = std::max(max_rxy, std::hypot(c1[i].x, c1[i].y));
        if (two_rings) {
            max_bond_err = std::max(max_bond_err, std::abs(norm(c2[(i + 1) % N] - c2[i]) - a_nm));
            max_rxy = std::max(max_rxy, std::hypot(c2[i].x, c2[i].y));
        }
    }

    std::ofstream ofs(out_json);
    ofs << std::setprecision(10);
    ofs << "{\n";
    ofs << "  \"mode\": \"" << mode << "\", \"init_type\": \"" << init_type << "\",\n";
    ofs << "  \"N\": " << N << ", \"Ca\": " << Ca << ", \"sigma_cat\": " << (two_rings ? (Ca * 10.5 * 0.34 / (N * a_nm)) : 0.0) << ",\n";
    ofs << "  \"R_conf_nm\": " << R_conf_nm << ", \"F_pN\": " << F_pN << ", \"pull_mode\": \"" << pull_mode << "\",\n";
    ofs << "  \"lk_init\": " << lk_init << ", \"lk_final\": " << lk_final << ", \"lk_drift\": " << std::abs(lk_final - lk_init) << ",\n";
    ofs << "  \"dmin_final_nm\": " << dmin_final << ", \"max_bond_err_nm\": " << max_bond_err << ", \"max_rxy_nm\": " << max_rxy << ",\n";
    ofs << "  \"n_samples\": " << n_samp << ",\n";
    ofs << "  \"Rg1_rms_nm\": " << std::sqrt(sum_Rg1 / std::max(1LL, n_samp)) << ",\n";
    ofs << "  \"Rg2_rms_nm\": " << (two_rings ? std::sqrt(sum_Rg2 / std::max(1LL, n_samp)) : 0.0) << ",\n";
    ofs << "  \"mean_dz1_nm\": " << (sum_dz1 / std::max(1LL, n_samp)) << ",\n";
    ofs << "  \"mean_dz2_nm\": " << (two_rings ? (sum_dz2 / std::max(1LL, n_samp)) : 0.0) << ",\n";
    ofs << "  \"inter_sister_nearest_nm\": " << (two_rings ? (sum_inter / std::max(1LL, n_samp)) : 0.0) << ",\n";
    ofs << "  \"seps_seg\": [";
    for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << seps[i];
    ofs << "],\n  \"mean_R1_nm\": [";
    for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << (sum_R1[i] / std::max(1LL, n_samp));
    ofs << "],\n  \"mean_R2_nm\": [";
    for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << (two_rings ? (sum_R2[i] / std::max(1LL, n_samp)) : 0.0);
    ofs << "],\n  \"q1_s20_nm\": [";
    int i20 = (int)(std::find(seps.begin(), seps.end(), 20) - seps.begin());
    for (int q = 0; q < 4; ++q) ofs << (q ? ", " : "") << (q1_R[q][i20] / std::max(1LL, q_cnt[q]));
    ofs << "],\n  \"q2_s20_nm\": [";
    for (int q = 0; q < 4; ++q) ofs << (q ? ", " : "") << (two_rings ? (q2_R[q][i20] / std::max(1LL, q_cnt[q])) : 0.0);
    ofs << "]\n}\n";
    return 0;
}
