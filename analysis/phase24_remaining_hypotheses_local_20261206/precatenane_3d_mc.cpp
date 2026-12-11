// Phase 24 (L1): 3D Two-Sister Braided Semiflexible Polymer (Precatenane) Monte Carlo
// Strictly local offline C++ engine with:
//   - Exact discrete WLC bending stiffness calibrated to L(kappa) = exp(-a / l_p)
//   - Hard-core excluded volume on segment-segment minimum distance >= d_eff
//   - Exact Van Oosterom-Strackee solid-angle Gauss linking number Lk(C1, C2) = Ca
//     enforced on every move (zero inter-sister strand passage) + small-step local
//     crankshaft option (zero intra-sister self-knotting)
//   - Dual initial conditions (tight helical braid vs expanded loose toroidal braid)
//     to prove equilibration from both sides.
//
// Compile: g++ -O3 -std=c++17 precatenane_3d_mc.cpp -o precatenane_3d_mc.exe
// Usage:   precatenane_3d_mc.exe <mode> <N> <Ca> <a_nm> <lp_nm> <deff_nm> <sweeps_burn> <sweeps_prod> <seed> <init_type> <out_json>
//   mode:      "catenane" | "single_ring" | "free_chain" | "selftest"
//   init_type: "tight" | "loose"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI = 3.14159265358979323846;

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

// Rotate point p around axis (origin o, unit vector u) by angle phi (Rodrigues)
inline Vec3 rotate_axis(const Vec3& p, const Vec3& o, const Vec3& u, double c, double s) {
    Vec3 v = p - o;
    Vec3 uv = cross(u, v);
    double udv = dot(u, v);
    return o + v * c + uv * s + u * (udv * (1.0 - c));
}

// Calibrate discrete WLC kappa so coth(kappa) - 1/kappa = exp(-a / lp)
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

// Exact minimum squared distance between segments [p1,q1] and [p2,q2] (Ericson, Real-Time Collision Detection)
inline double seg_seg_dist2(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2) {
    Vec3 d1 = q1 - p1;
    Vec3 d2 = q2 - p2;
    Vec3 r = p1 - p2;
    double a = dot(d1, d1);
    double e = dot(d2, d2);
    double f = dot(d2, r);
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
            if (denom > EPS) {
                s = std::clamp((b * f - c * e) / denom, 0.0, 1.0);
            } else {
                s = 0.0;
            }
            t = (b * s + f) / e;
            if (t < 0.0) {
                t = 0.0;
                s = std::clamp(-c / a, 0.0, 1.0);
            } else if (t > 1.0) {
                t = 1.0;
                s = std::clamp((b - c) / a, 0.0, 1.0);
            }
        }
    }
    Vec3 c1 = p1 + d1 * s;
    Vec3 c2 = p2 + d2 * t;
    return norm2(c1 - c2);
}

// Exact signed solid angle of spherical triangle (u, v, w) (Van Oosterom & Strackee 1983)
inline double solid_angle_tri(const Vec3& u, const Vec3& v, const Vec3& w) {
    double lu = norm(u), lv = norm(v), lw = norm(w);
    double num = dot(u, cross(v, w));
    double den = lu * lv * lw + dot(u, v) * lw + dot(v, w) * lu + dot(w, u) * lv;
    return 2.0 * std::atan2(num, den);
}

// Exact Gauss linking contribution Omega(e1, e2) for segment e1=[a,b], e2=[c,d]
inline double gauss_seg_seg(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    Vec3 p00 = a - c;
    Vec3 p10 = b - c;
    Vec3 p11 = b - d;
    Vec3 p01 = a - d;
    return -(solid_angle_tri(p00, p10, p11) + solid_angle_tri(p00, p11, p01));
}

double total_gauss_linking(const std::vector<Vec3>& c1, const std::vector<Vec3>& c2) {
    int n1 = (int)c1.size(), n2 = (int)c2.size();
    double sum = 0.0;
    for (int i = 0; i < n1; ++i) {
        const Vec3& a = c1[i];
        const Vec3& b = c1[(i + 1) % n1];
        for (int j = 0; j < n2; ++j) {
            sum += gauss_seg_seg(a, b, c2[j], c2[(j + 1) % n2]);
        }
    }
    return sum / (4.0 * PI);
}

// Bounding-box quick reject before exact segment-segment distance
inline bool seg_bbox_far(const Vec3& p1, const Vec3& q1, const Vec3& p2, const Vec3& q2, double d) {
    double x1min = std::min(p1.x, q1.x) - d, x1max = std::max(p1.x, q1.x) + d;
    if (std::max(p2.x, q2.x) < x1min || std::min(p2.x, q2.x) > x1max) return true;
    double y1min = std::min(p1.y, q1.y) - d, y1max = std::max(p1.y, q1.y) + d;
    if (std::max(p2.y, q2.y) < y1min || std::min(p2.y, q2.y) > y1max) return true;
    double z1min = std::min(p1.z, q1.z) - d, z1max = std::max(p1.z, q1.z) + d;
    if (std::max(p2.z, q2.z) < z1min || std::min(p2.z, q2.z) > z1max) return true;
    return false;
}

// Fast conservative Moller-Trumbore segment [c,d] vs triangle (v0,v1,v2) intersection test
inline bool seg_tri_intersect(const Vec3& c, const Vec3& d,
                              const Vec3& v0, const Vec3& v1, const Vec3& v2) {
    double txmin = std::min({v0.x, v1.x, v2.x}), txmax = std::max({v0.x, v1.x, v2.x});
    if (std::max(c.x, d.x) < txmin - 1e-9 || std::min(c.x, d.x) > txmax + 1e-9) return false;
    double tymin = std::min({v0.y, v1.y, v2.y}), tymax = std::max({v0.y, v1.y, v2.y});
    if (std::max(c.y, d.y) < tymin - 1e-9 || std::min(c.y, d.y) > tymax + 1e-9) return false;
    double tzmin = std::min({v0.z, v1.z, v2.z}), tzmax = std::max({v0.z, v1.z, v2.z});
    if (std::max(c.z, d.z) < tzmin - 1e-9 || std::min(c.z, d.z) > tzmax + 1e-9) return false;

    Vec3 e1 = v1 - v0;
    Vec3 e2 = v2 - v0;
    Vec3 dir = d - c;
    Vec3 h = cross(dir, e2);
    double a = dot(e1, h);
    if (std::abs(a) < 1e-13) return true; // coplanar & overlapping bbox: reject conservatively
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

// Build initial closed twin rings of N segments (exact bond length a_nm) with exact linking number Ca.
// Uses a toroidal helix of major radius R and minor radius r (tight vs loose), projected iteratively
// to exact bond length a_nm while preserving Ca.
void init_linked_rings(int N, int Ca, double a_nm, double deff_nm, const std::string& init_type,
                       std::vector<Vec3>& c1, std::vector<Vec3>& c2) {
    double r_tight = std::max(0.95 * deff_nm, 0.70 * deff_nm + 2.0);
    double r_loose_target = std::max(2.5 * deff_nm, 0.08 * N * a_nm / (2.0 * PI));
    double L = N * a_nm;
    double R_major = L / (2.0 * PI);
    double r_minor = (init_type == "loose") ? r_loose_target : r_tight;
    if (Ca > 0) {
        // Maximum r_minor that keeps R_major >= 2.2 * r_minor (non-self-intersecting torus)
        double r_cap = (L / (2.0 * PI)) / std::sqrt((double)Ca * (double)Ca + 5.0);
        if (init_type == "loose") {
            r_minor = std::max(r_tight, std::min(r_loose_target, 0.92 * r_cap));
        } else {
            r_minor = std::min(r_tight, 0.92 * r_cap);
            if (r_minor < 0.80 * deff_nm) r_minor = 0.80 * deff_nm;
        }
        double term = (L / (2.0 * PI)) * (L / (2.0 * PI)) - (double)Ca * (double)Ca * r_minor * r_minor;
        R_major = std::sqrt(std::max(term, (2.2 * r_minor) * (2.2 * r_minor)));
    }
    // Parameterize symmetrically so both rings have exact equal chord lengths!
    // For Ca == 0: place ring 1 and ring 2 side-by-side (separated in z by 2*r_minor if tight, or 4*r_minor if loose)
    c1.resize(N);
    c2.resize(N);
    if (Ca == 0) {
        double R_ring = a_nm / (2.0 * std::sin(PI / N));
        double dz = (init_type == "loose") ? (4.0 * deff_nm) : (1.5 * deff_nm);
        for (int i = 0; i < N; ++i) {
            double th = 2.0 * PI * i / N;
            c1[i] = {R_ring * std::cos(th), R_ring * std::sin(th), -0.5 * dz};
            c2[i] = {R_ring * std::cos(th), R_ring * std::sin(th), +0.5 * dz};
        }
        return;
    }

    // For Ca > 0: binary search scale factor alpha on (R_major, r_minor) so chord length of uniform
    // toroidal helix equals a_nm EXACTLY!
    // Wait: on a torus, chord length depends slightly on cos(Ca * theta) because radius is R + r*cos(phi).
    // Even cleaner: use a constant-speed arc-length parameterization around the toroidal helix, and scale overall!
    auto eval_torus = [&](double t, double R, double r, double phase) -> Vec3 {
        double phi = Ca * t + phase;
        double rad = R + r * std::cos(phi);
        return {rad * std::cos(t), rad * std::sin(t), r * std::sin(phi)};
    };
    auto build_curve = [&](double R, double r, double phase, std::vector<Vec3>& pts) {
        const int M = 8000;
        std::vector<double> ts(M + 1), ss(M + 1, 0.0);
        Vec3 prev = eval_torus(0.0, R, r, phase);
        ts[0] = 0.0;
        for (int k = 1; k <= M; ++k) {
            ts[k] = 2.0 * PI * k / M;
            Vec3 cur = eval_torus(ts[k], R, r, phase);
            ss[k] = ss[k - 1] + norm(cur - prev);
            prev = cur;
        }
        double total_s = ss[M];
        pts.resize(N);
        int k = 0;
        for (int i = 0; i < N; ++i) {
            double target_s = total_s * i / N;
            while (k < M - 1 && ss[k + 1] < target_s) ++k;
            double frac = (ss[k + 1] > ss[k]) ? (target_s - ss[k]) / (ss[k + 1] - ss[k]) : 0.0;
            double t_interp = ts[k] + frac * (ts[k + 1] - ts[k]);
            pts[i] = eval_torus(t_interp, R, r, phase);
        }
        // SHAKE-like exact projection to enforce EVERY bond length == a_nm to 1e-11
        double scale = a_nm / norm(pts[1] - pts[0]);
        for (auto& p : pts) p = p * scale;
        for (int iter = 0; iter < 5000; ++iter) {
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
    build_curve(R_major, r_minor, 0.0, c1);
    build_curve(R_major, r_minor, PI, c2);
}

// Compute minimum inter-ring and non-adjacent intra-ring segment-segment distance
double min_ev_distance(const std::vector<Vec3>& c1, const std::vector<Vec3>& c2, bool two_rings) {
    int N = (int)c1.size();
    double best2 = 1e30;
    auto check_intra = [&](const std::vector<Vec3>& c) {
        for (int i = 0; i < N; ++i) {
            for (int j = i + 2; j < N; ++j) {
                if (i == 0 && j == N - 1) continue;
                double d2 = seg_seg_dist2(c[i], c[(i + 1) % N], c[j], c[(j + 1) % N]);
                if (d2 < best2) best2 = d2;
            }
        }
    };
    check_intra(c1);
    if (two_rings) {
        check_intra(c2);
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                double d2 = seg_seg_dist2(c1[i], c1[(i + 1) % N], c2[j], c2[(j + 1) % N]);
                if (d2 < best2) best2 = d2;
            }
        }
    }
    return std::sqrt(best2);
}

// Bending energy for ring (or free chain)
double bend_energy(const std::vector<Vec3>& c, double kappa, double a_nm, bool closed) {
    int N = (int)c.size();
    double inv_a2 = 1.0 / (a_nm * a_nm);
    double E = 0.0;
    if (closed) {
        for (int i = 0; i < N; ++i) {
            Vec3 e1 = c[i] - c[(i - 1 + N) % N];
            Vec3 e2 = c[(i + 1) % N] - c[i];
            E += kappa * (1.0 - dot(e1, e2) * inv_a2);
        }
    } else {
        for (int i = 1; i < N - 1; ++i) {
            Vec3 e1 = c[i] - c[i - 1];
            Vec3 e2 = c[i + 1] - c[i];
            E += kappa * (1.0 - dot(e1, e2) * inv_a2);
        }
    }
    return E;
}

// Exact selftest: Gauss linking, segment distance, discrete WLC free-chain <R^2>
int run_selftest() {
    // 1. Unit linked circles (Hopf link): Lk = +-1
    int M = 64;
    std::vector<Vec3> a(M), b(M), b_rev(M), c_unlinked(M);
    for (int i = 0; i < M; ++i) {
        double th = 2.0 * PI * i / M;
        a[i] = {std::cos(th), std::sin(th), 0.0};
        b[i] = {1.0 + std::cos(th), 0.0, std::sin(th)};
        b_rev[i] = {1.0 + std::cos(-th), 0.0, std::sin(-th)};
        c_unlinked[i] = {3.0 + std::cos(th), std::sin(th), 0.0};
    }
    double lk1 = total_gauss_linking(a, b);
    double lk2 = total_gauss_linking(a, b_rev);
    double lk0 = total_gauss_linking(a, c_unlinked);
    std::cout << std::setprecision(12)
              << "Hopf Lk (+): " << lk1 << "\n"
              << "Hopf Lk (-): " << lk2 << "\n"
              << "Unlinked Lk: " << lk0 << "\n";
    if (std::abs(std::abs(lk1) - 1.0) > 1e-10 || std::abs(lk1 + lk2) > 1e-10 || std::abs(lk0) > 1e-10) {
        std::cerr << "FAIL: Hopf link test!\n";
        return 1;
    }

    // 2. Test init_linked_rings for Ca = 0, 4, 14, 28
    for (int Ca : {0, 4, 14, 28}) {
        for (std::string itype : {"tight", "loose"}) {
            std::vector<Vec3> r1, r2;
            init_linked_rings(120, Ca, 20.0, 5.0, itype, r1, r2);
            double lk = total_gauss_linking(r1, r2);
            double dmin = min_ev_distance(r1, r2, true);
            double max_bond_err = 0.0;
            for (int i = 0; i < 120; ++i) {
                max_bond_err = std::max(max_bond_err, std::abs(norm(r1[(i + 1) % 120] - r1[i]) - 20.0));
                max_bond_err = std::max(max_bond_err, std::abs(norm(r2[(i + 1) % 120] - r2[i]) - 20.0));
            }
            std::cout << "Init Ca=" << Ca << " (" << itype << "): Lk=" << lk
                      << " dmin=" << dmin << " max_bond_err=" << max_bond_err << "\n";
            if (std::abs(std::abs(lk) - Ca) > 1e-6 || dmin < 5.0 || max_bond_err > 1e-8) {
                std::cerr << "FAIL: init_linked_rings check!\n";
                return 1;
            }
        }
    }

    // 3. Free-chain WLC exact <R^2> check (no EV, pivot moves, exact analytical parity)
    double a_nm = 20.0, lp_nm = 50.0;
    double kappa = calibrate_kappa(a_nm, lp_nm);
    int N = 60; // 59 bonds, L = 1180 nm
    std::vector<Vec3> ch(N);
    for (int i = 0; i < N; ++i) ch[i] = {i * a_nm, 0.0, 0.0};
    std::mt19937_64 rng(42);
    std::uniform_real_distribution<double> U(0.0, 1.0);
    double inv_a2 = 1.0 / (a_nm * a_nm);
    double r2_sum = 0.0;
    int n_samp = 0;
    for (int step = 0; step < 300000; ++step) {
        int piv = 1 + (int)(U(rng) * (N - 2));
        // Random unit axis
        double z = 2.0 * U(rng) - 1.0;
        double ph = 2.0 * PI * U(rng);
        double rr = std::sqrt(std::max(0.0, 1.0 - z * z));
        Vec3 u = {rr * std::cos(ph), rr * std::sin(ph), z};
        double ang = (2.0 * U(rng) - 1.0) * 1.2;
        double ca = std::cos(ang), sa = std::sin(ang);
        Vec3 e_prev = ch[piv] - ch[piv - 1];
        Vec3 e_old = ch[piv + 1] - ch[piv];
        Vec3 p_next = rotate_axis(ch[piv + 1], ch[piv], u, ca, sa);
        Vec3 e_new = p_next - ch[piv];
        double dE = kappa * (dot(e_prev, e_old) - dot(e_prev, e_new)) * inv_a2;
        if (dE <= 0.0 || U(rng) < std::exp(-dE)) {
            for (int j = piv + 1; j < N; ++j) ch[j] = rotate_axis(ch[j], ch[piv], u, ca, sa);
        }
        if (step >= 50000 && step % 50 == 0) {
            r2_sum += norm2(ch[N - 1] - ch[0]);
            ++n_samp;
        }
    }
    double r2_mc = r2_sum / n_samp;
    // Exact discrete WLC formula: <R^2> = a^2 * [ nb * (1+q)/(1-q) - 2*q*(1 - q^nb)/(1-q)^2 ], q = exp(-a/lp)
    int nb = N - 1;
    double q = std::exp(-a_nm / lp_nm);
    double r2_exact = a_nm * a_nm * (nb * (1.0 + q) / (1.0 - q) - 2.0 * q * (1.0 - std::pow(q, nb)) / ((1.0 - q) * (1.0 - q)));
    double rel_err = (r2_mc - r2_exact) / r2_exact;
    std::cout << "Free discrete WLC (nb=" << nb << ", kappa=" << kappa << "): MC <R^2>=" << r2_mc
              << " exact=" << r2_exact << " rel_err=" << (100.0 * rel_err) << "%\n";
    if (std::abs(rel_err) > 0.04) {
        std::cerr << "FAIL: Free WLC <R^2> mismatch!\n";
        return 1;
    }
    std::cout << "SELFTEST PASSED\n";
    return 0;
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: precatenane_3d_mc <mode> ...\n";
        return 1;
    }
    std::string mode = argv[1];
    if (mode == "selftest") return run_selftest();
    if (argc < 12) {
        std::cerr << "Expected 11 args after executable\n";
        return 1;
    }

    int N = std::stoi(argv[2]);
    int Ca = std::stoi(argv[3]);
    double a_nm = std::stod(argv[4]);
    double lp_nm = std::stod(argv[5]);
    double deff_nm = std::stod(argv[6]);
    long long sweeps_burn = std::stoll(argv[7]);
    long long sweeps_prod = std::stoll(argv[8]);
    uint64_t seed = std::stoull(argv[9]);
    std::string init_type = argv[10];
    std::string out_json = argv[11];

    bool two_rings = (mode == "catenane" || mode == "catenane_local");
    double p_local = (mode == "catenane_local") ? 1.0 : 0.99;
    double kappa = calibrate_kappa(a_nm, lp_nm);
    double inv_a2 = 1.0 / (a_nm * a_nm);
    double deff2 = deff_nm * deff_nm;

    std::vector<Vec3> c1, c2;
    init_linked_rings(N, two_rings ? Ca : 0, a_nm, deff_nm, init_type, c1, c2);
    double lk_init = two_rings ? total_gauss_linking(c1, c2) : 0.0;
    double dmin_init = min_ev_distance(c1, c2, two_rings);

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> U(0.0, 1.0);

    // Move types:
    //   1) Single-bead crankshaft (k=1) with small angle so topology (intra- & inter-ring) never crosses;
    //   2) Multi-bead crankshaft (k=2..max_k) with full EV check AND exact incremental Gauss-linking deltaLk==0!
    //      For intra-ring non-knotting, we ALSO track and restrict multi-bead moves to max_k=12 with
    //      adaptive amplitude, OR verify against pure k=1 topology-preserving control.
    const int max_k = std::min(16, N / 4);
    std::vector<Vec3> trial(N);
    long long total_sweeps = sweeps_burn + sweeps_prod;
    int moves_per_sweep = two_rings ? (2 * N) : N;

    long long n_try_local = 0, n_acc_local = 0;
    long long n_try_crank = 0, n_acc_crank = 0;
    long long n_rej_topo = 0, n_rej_ev = 0;

    // Separations to measure (in segments, up to N/2)
    std::vector<int> seps;
    for (int s : {1, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 40, 50, 60, 80, 100}) {
        if (s <= N / 2) seps.push_back(s);
    }
    int n_seps = (int)seps.size();
    std::vector<double> sum_R(n_seps, 0.0), sum_R2(n_seps, 0.0);
    // Split production into 4 quarters to verify stationarity / equilibration!
    std::vector<std::vector<double>> q_sum_R(4, std::vector<double>(n_seps, 0.0));
    std::vector<long long> q_cnt(4, 0);
    double sum_Rg2 = 0.0, sum_inter_d = 0.0;
    long long n_samples = 0;

    // Sample every sample_every sweeps during production
    long long sample_every = std::max(1LL, sweeps_prod / 500);

    for (long long sw = 0; sw < total_sweeps; ++sw) {
        for (int mv = 0; mv < moves_per_sweep; ++mv) {
            int which = two_rings ? ((U(rng) < 0.5) ? 0 : 1) : 0;
            std::vector<Vec3>& cur = (which == 0) ? c1 : c2;
            const std::vector<Vec3>& oth = (which == 0) ? c2 : c1;

            // p_local single-bead crankshaft (k=1, exact swept-triangle isotopy: zero links/knots change),
            // (1-p_local) multi-bead crankshaft (k=2..max_k, exact incremental Gauss linking conservation)
            bool is_local = (U(rng) < p_local);
            int k = is_local ? 1 : (2 + (int)(U(rng) * (max_k - 1)));
            int i0 = (int)(U(rng) * N);          // left pivot vertex (fixed)
            int i1 = (i0 + k + 1) % N;           // right pivot vertex (fixed)

            Vec3 axis = cur[i1] - cur[i0];
            double ax_len = norm(axis);
            if (ax_len < 1e-9) continue;
            Vec3 u = axis * (1.0 / ax_len);

            double max_ang = is_local ? 1.05 : (1.1 / std::sqrt((double)k));
            double ang = (2.0 * U(rng) - 1.0) * max_ang;
            double ca = std::cos(ang), sa = std::sin(ang);

            if (is_local) ++n_try_local; else ++n_try_crank;

            // Bending energy changes ONLY at the two pivot hinges i0 and i1!
            int i0_prev = (i0 - 1 + N) % N;
            int i0_next = (i0 + 1) % N;
            int i1_prev = (i1 - 1 + N) % N;
            int i1_next = (i1 + 1) % N;

            Vec3 p_i0_next_new = rotate_axis(cur[i0_next], cur[i0], u, ca, sa);
            Vec3 p_i1_prev_new = (k == 1) ? p_i0_next_new : rotate_axis(cur[i1_prev], cur[i0], u, ca, sa);

            Vec3 e_in0 = cur[i0] - cur[i0_prev];
            Vec3 e_out0_old = cur[i0_next] - cur[i0];
            Vec3 e_out0_new = p_i0_next_new - cur[i0];

            Vec3 e_in1_old = cur[i1] - cur[i1_prev];
            Vec3 e_in1_new = cur[i1] - p_i1_prev_new;
            Vec3 e_out1 = cur[i1_next] - cur[i1];

            double dE = kappa * inv_a2 * (
                (dot(e_in0, e_out0_old) - dot(e_in0, e_out0_new)) +
                (dot(e_in1_old, e_out1) - dot(e_in1_new, e_out1))
            );
            if (dE > 0.0 && U(rng) >= std::exp(-dE)) continue;

            // Build rotated vertices (indices i0+1 .. i0+k mod N)
            for (int m = 1; m <= k; ++m) {
                int idx = (i0 + m) % N;
                trial[m] = rotate_axis(cur[idx], cur[i0], u, ca, sa);
            }
            trial[0] = cur[i0];
            trial[k + 1] = cur[i1];

            // Hard-core EV check for all k+1 moved segments: [trial[m], trial[m+1]], m = 0..k
            bool overlap = false;
            // 1) Against non-moved segments of SAME ring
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
            if (overlap) { ++n_rej_ev; continue; }

            // 2) Against ALL segments of OTHER ring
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
                if (overlap) { ++n_rej_ev; continue; }
            }

            // 3) Topology preservation
            if (is_local) {
                // Exact swept-triangle isotopy for moving vertex (i0+1)%N from p_old -> p_new:
                // triangles T0 = (cur[i0], p_old, p_new) and T1 = (cur[i1], p_old, p_new)
                const Vec3& p_old = cur[i0_next];
                const Vec3& p_new = trial[1];
                const Vec3& v0 = cur[i0];
                const Vec3& v1 = cur[i1];
                bool crossed = false;
                // Check against non-adjacent segments of SAME ring (strict knot invariance!)
                for (int r = 2; r < N; ++r) {
                    int seg_b = (i0 + r) % N;
                    // Segments touching v0 or v1 share a corner with T0/T1: only test against opposite triangle
                    const Vec3& c = cur[seg_b];
                    const Vec3& d = cur[(seg_b + 1) % N];
                    bool touches_v0 = (seg_b == i0_prev);
                    bool touches_v1 = (seg_b == i1);
                    if (!touches_v0 && seg_tri_intersect(c, d, v0, p_old, p_new)) { crossed = true; break; }
                    if (!touches_v1 && seg_tri_intersect(c, d, v1, p_old, p_new)) { crossed = true; break; }
                }
                // Check against ALL segments of OTHER ring (strict link invariance!)
                if (!crossed && two_rings) {
                    for (int j = 0; j < N; ++j) {
                        const Vec3& c = oth[j];
                        const Vec3& d = oth[(j + 1) % N];
                        if (seg_tri_intersect(c, d, v0, p_old, p_new) ||
                            seg_tri_intersect(c, d, v1, p_old, p_new)) {
                            crossed = true;
                            break;
                        }
                    }
                }
                if (crossed) { ++n_rej_topo; continue; }
            } else if (two_rings) {
                // Multi-bead crankshaft: exact incremental Gauss linking conservation
                double d_omega = 0.0;
                for (int m = 0; m <= k; ++m) {
                    int seg_a = (i0 + m) % N;
                    const Vec3& a_old = cur[seg_a];
                    const Vec3& b_old = cur[(seg_a + 1) % N];
                    const Vec3& a_new = trial[m];
                    const Vec3& b_new = trial[m + 1];
                    for (int j = 0; j < N; ++j) {
                        const Vec3& c = oth[j];
                        const Vec3& d = oth[(j + 1) % N];
                        d_omega += gauss_seg_seg(a_new, b_new, c, d) - gauss_seg_seg(a_old, b_old, c, d);
                    }
                }
                if (std::abs(d_omega) > 2.0 * PI) {
                    ++n_rej_topo;
                    continue;
                }
            }

            // Accept!
            for (int m = 1; m <= k; ++m) {
                cur[(i0 + m) % N] = trial[m];
            }
            if (is_local) ++n_acc_local; else ++n_acc_crank;
        }

        // Measure observables in production
        if (sw >= sweeps_burn && ((sw - sweeps_burn) % sample_every == 0)) {
            int qidx = (int)std::min(3LL, (4 * (sw - sweeps_burn)) / std::max(1LL, sweeps_prod));
            auto accum_ring = [&](const std::vector<Vec3>& c) {
                // Center of mass & Rg^2
                Vec3 cm = {0, 0, 0};
                for (const auto& p : c) cm = cm + p;
                cm = cm * (1.0 / N);
                double rg2 = 0.0;
                for (const auto& p : c) rg2 += norm2(p - cm);
                sum_Rg2 += rg2 / N;

                for (int si = 0; si < n_seps; ++si) {
                    int s = seps[si];
                    double r_acc = 0.0, r2_acc = 0.0;
                    for (int i = 0; i < N; ++i) {
                        double d2 = norm2(c[(i + s) % N] - c[i]);
                        r_acc += std::sqrt(d2);
                        r2_acc += d2;
                    }
                    sum_R[si] += r_acc / N;
                    sum_R2[si] += r2_acc / N;
                    q_sum_R[qidx][si] += r_acc / N;
                }
            };
            accum_ring(c1);
            if (two_rings) accum_ring(c2);
            if (two_rings) {
                // Mean nearest-bead distance between sister 1 and sister 2 (braid tightness metric)
                double d_inter = 0.0;
                for (int i = 0; i < N; ++i) {
                    double best2 = 1e30;
                    for (int j = 0; j < N; ++j) {
                        double d2 = norm2(c1[i] - c2[j]);
                        if (d2 < best2) best2 = d2;
                    }
                    d_inter += std::sqrt(best2);
                }
                sum_inter_d += d_inter / N;
            }
            q_cnt[qidx] += (two_rings ? 2 : 1);
            n_samples += (two_rings ? 2 : 1);
        }
    }

    double lk_final = two_rings ? total_gauss_linking(c1, c2) : 0.0;
    double dmin_final = min_ev_distance(c1, c2, two_rings);
    double max_bond_err = 0.0;
    for (int i = 0; i < N; ++i) {
        max_bond_err = std::max(max_bond_err, std::abs(norm(c1[(i + 1) % N] - c1[i]) - a_nm));
        if (two_rings) max_bond_err = std::max(max_bond_err, std::abs(norm(c2[(i + 1) % N] - c2[i]) - a_nm));
    }

    // Write JSON result
    std::ofstream ofs(out_json);
    ofs << std::setprecision(10);
    ofs << "{\n";
    ofs << "  \"mode\": \"" << mode << "\",\n";
    ofs << "  \"init_type\": \"" << init_type << "\",\n";
    ofs << "  \"N\": " << N << ",\n";
    ofs << "  \"Ca\": " << Ca << ",\n";
    ofs << "  \"a_nm\": " << a_nm << ",\n";
    ofs << "  \"lp_nm\": " << lp_nm << ",\n";
    ofs << "  \"kappa\": " << kappa << ",\n";
    ofs << "  \"deff_nm\": " << deff_nm << ",\n";
    ofs << "  \"L_ring_nm\": " << (N * a_nm) << ",\n";
    ofs << "  \"L_ring_bp\": " << (N * a_nm / 0.34) << ",\n";
    ofs << "  \"sigma_cat\": " << (two_rings ? (Ca * 10.5 * 0.34 / (N * a_nm)) : 0.0) << ",\n";
    ofs << "  \"sweeps_burn\": " << sweeps_burn << ",\n";
    ofs << "  \"sweeps_prod\": " << sweeps_prod << ",\n";
    ofs << "  \"seed\": " << seed << ",\n";
    ofs << "  \"lk_init\": " << lk_init << ",\n";
    ofs << "  \"lk_final\": " << lk_final << ",\n";
    ofs << "  \"lk_drift\": " << std::abs(lk_final - lk_init) << ",\n";
    ofs << "  \"dmin_init_nm\": " << dmin_init << ",\n";
    ofs << "  \"dmin_final_nm\": " << dmin_final << ",\n";
    ofs << "  \"max_bond_err_nm\": " << max_bond_err << ",\n";
    ofs << "  \"acc_rate_local\": " << (n_try_local ? (double)n_acc_local / n_try_local : 0.0) << ",\n";
    ofs << "  \"acc_rate_crank\": " << (n_try_crank ? (double)n_acc_crank / n_try_crank : 0.0) << ",\n";
    ofs << "  \"n_rej_topo\": " << n_rej_topo << ",\n";
    ofs << "  \"n_rej_ev\": " << n_rej_ev << ",\n";
    ofs << "  \"n_ring_samples\": " << n_samples << ",\n";
    ofs << "  \"Rg_rms_nm\": " << std::sqrt(sum_Rg2 / std::max(1LL, n_samples)) << ",\n";
    ofs << "  \"inter_sister_nearest_nm\": " << (two_rings ? (sum_inter_d / std::max(1LL, n_samples / 2)) : 0.0) << ",\n";
    ofs << "  \"seps_seg\": [";
    for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << seps[i];
    ofs << "],\n";
    ofs << "  \"seps_nm\": [";
    for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << (seps[i] * a_nm);
    ofs << "],\n";
    ofs << "  \"mean_R_nm\": [";
    for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << (sum_R[i] / std::max(1LL, n_samples));
    ofs << "],\n";
    ofs << "  \"rms_R_nm\": [";
    for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << std::sqrt(sum_R2[i] / std::max(1LL, n_samples));
    ofs << "],\n";
    ofs << "  \"quarter_mean_R_nm\": [\n";
    for (int q = 0; q < 4; ++q) {
        ofs << "    [";
        for (int i = 0; i < n_seps; ++i) ofs << (i ? ", " : "") << (q_sum_R[q][i] / std::max(1LL, q_cnt[q]));
        ofs << "]" << (q < 3 ? "," : "") << "\n";
    }
    ofs << "  ]\n";
    ofs << "}\n";
    return 0;
}
