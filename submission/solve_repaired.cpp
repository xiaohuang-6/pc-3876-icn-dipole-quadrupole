// Repaired PC-3876 illustrative dipole-quadrupole toy Langevin SDE solver.
// Note: Coefficients (0.4, 0.6, 1.4), initial state (1, 0.12, 0), tp=6, and parameter
// ranges are illustrative toy-model choices inherited from solve_original.cpp (dynamo(),
// pc==3876), not derived from 3D rotating-MHD dynamo theory or Earth-core parameters.
// Fixes relative to archived solve_original.cpp (dynamo(), pc==3876):
//   1. Guards REPS with #ifndef so callers can override ensemble size.
//   2. Outputs 17-digit IEEE-754 precision (replaces default setprecision(6)).
//   3. Records pre-step timestamps so t=0 holds the true initial state (d0, m0, u0).
//   4. Starts integration at t_start = min(0, t_peak - 6*w) to prevent Gaussian pulse
//      truncation (1.313% area loss at w=2.7) and allow m_0 to relax before pulse onset.
//   5. Extends t_end to 150.0 (from 30.0) to resolve critical slowing down near q_c = 5/3.
//   6. Tracks reversals (d<0), quadrupole takeover (|m|>|d|), and peak |m| sign at every
//      integration step (eliminating k%125 subsampling misses).
//   7. Supports both Euler-Maruyama (--heun=0) and stochastic Heun (--heun=1) with exact
//      paired Brownian increments for strong-convergence auditing.
//   8. Emits per-call normal_distribution replay checks, (A, w) takeover sweep beyond
//      the archived A<=7.1 box, t_end=500 check on slow q<5/3 relaxation, noisy
//      subthreshold Regime-II test (q=0.5, sigma=0.065, u=0.95*u_q), and coupled
//      lagged-d transient gain comparison (Gamma_qs vs Gamma_dyn).
//
// Compile: g++ -O3 -std=c++17 -fopenmp submission/solve_repaired.cpp -o solve_repaired
// Run:     OMP_NUM_THREADS=4 ./solve_repaired --stats data/repaired_stats.json

#ifndef REPS
#define REPS 1024
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

inline double sq(double x) { return x * x; }

struct Params {
    int pc;
    int sh;
    int idx;
    long long seed;
    double width;
    double buoyancy;
    double mode_coupling;
    double noise;
};

Params draw_params(int pc, int sh, int idx, std::mt19937_64& rng) {
    long long seed = pc * 1000000000LL + sh * 1000000LL + idx;
    rng.seed(seed);
    auto un = [&]() { return std::generate_canonical<double, 53>(rng); };
    double width = 0.1 * std::pow(3.0, sh);
    double amp = 0.1 + 7.0 * un();
    double quench = 0.35 + 1.8 * un();
    double noise = 0.005 + 0.06 * un();
    return {pc, sh, idx, seed, width, amp, quench, noise};
}

struct TraceSummary {
    double d_end;
    double m_end;
    double u_end;
    double min_d;
    double max_d;
    double min_abs_d;
    double max_abs_m;
    int rev;
    int dom;
    int m_sign_at_peak;
    int final_class;  // 0=+d, 1=-d, 2=quad, 3=transient
    double t_rec;     // time from u dropping below 0.5 post-peak to |d|>0.5 (-1 if N/A)
};

inline int classify_state(double d, double m) {
    if (d > 0.5 && std::fabs(m) < 0.3) return 0;
    if (d < -0.5 && std::fabs(m) < 0.3) return 1;
    if (std::fabs(d) < 0.3 && std::fabs(m) > 0.5) return 2;
    return 3;
}

TraceSummary integrate_trajectory(
    const Params& p,
    std::mt19937_64 rng,
    double dt,
    double t_start,
    double t_end,
    int mode,
    bool use_heun,
    double d0 = 1.0,
    double m0 = 0.12,
    double u0 = 0.0,
    double tp = 6.0,
    bool per_call_nd = false
) {
    std::normal_distribution<double> nd;
    double d = d0, m = m0, u = u0;
    double min_d = d, max_d = d, min_abs_d = std::fabs(d), max_abs_m = std::fabs(m);
    int rev = (d < 0.0) ? 1 : 0;
    int dom = (std::fabs(m) > std::fabs(d)) ? 1 : 0;
    int msign = (m >= 0.0) ? 1 : -1;
    double t_u_drop = -1.0, t_rec = -1.0;

    long long nsteps = std::llround((t_end - t_start) / dt);
    double sqrt_dt = std::sqrt(dt);

    for (long long k = 0; k < nsteps; ++k) {
        double t = t_start + dt * static_cast<double>(k);
        double pump1 = (mode ? p.buoyancy : 0.0) * std::exp(-0.5 * sq((t - tp) / p.width));
        double g1 = per_call_nd ? std::normal_distribution<double>()(rng) : nd(rng);
        double g2 = per_call_nd ? std::normal_distribution<double>()(rng) : nd(rng);
        double dW1 = sqrt_dt * p.noise * g1;
        double dW2 = sqrt_dt * p.noise * g2;

        if (!use_heun) {
            u += dt * (pump1 - u);
            double dd = (1.0 + 0.4 * u - d * d - p.mode_coupling * m * m) * d;
            double dm = (0.6 + u - m * m - 1.4 * d * d) * m;
            d += dt * dd + dW1;
            m += dt * dm + dW2;
        } else {
            double t_next = t + dt;
            double pump2 = (mode ? p.buoyancy : 0.0) * std::exp(-0.5 * sq((t_next - tp) / p.width));
            double u_pred = u + dt * (pump1 - u);
            double dd1 = (1.0 + 0.4 * u - d * d - p.mode_coupling * m * m) * d;
            double dm1 = (0.6 + u - m * m - 1.4 * d * d) * m;
            double d_pred = d + dt * dd1 + dW1;
            double m_pred = m + dt * dm1 + dW2;
            double u_next = u + 0.5 * dt * ((pump1 - u) + (pump2 - u_pred));
            double dd2 = (1.0 + 0.4 * u_next - d_pred * d_pred - p.mode_coupling * m_pred * m_pred) * d_pred;
            double dm2 = (0.6 + u_next - m_pred * m_pred - 1.4 * d_pred * d_pred) * m_pred;
            u = u_next;
            d += 0.5 * dt * (dd1 + dd2) + dW1;
            m += 0.5 * dt * (dm1 + dm2) + dW2;
        }

        if (!std::isfinite(d) || !std::isfinite(m) || !std::isfinite(u)) {
            std::cerr << "Non-finite state encountered for seed " << p.seed << "\n";
            std::abort();
        }

        double t_post = t + dt;
        if (d < min_d) min_d = d;
        if (d > max_d) max_d = d;
        if (std::fabs(d) < min_abs_d) min_abs_d = std::fabs(d);
        if (std::fabs(m) > max_abs_m) {
            max_abs_m = std::fabs(m);
            msign = (m >= 0.0) ? 1 : -1;
        }
        if (d < 0.0) rev = 1;
        if (std::fabs(m) > std::fabs(d)) dom = 1;
        if (t_post > tp + 2.0 && u < 0.5 && t_u_drop < 0.0) t_u_drop = t_post;
        if (t_u_drop > 0.0 && dom && std::fabs(d) > 0.5 && t_rec < 0.0) t_rec = t_post - t_u_drop;
    }

    return {d, m, u, min_d, max_d, min_abs_d, max_abs_m, rev, dom, msign, classify_state(d, m), t_rec};
}

struct ShardAgg {
    int sh = 0;
    double width = 0.0;
    int n = 0;
    int end_pos_d = 0, end_neg_d = 0, end_quad = 0, end_trans = 0;
    int end_neg_q_lt_qc = 0, end_neg_q_ge_qc = 0;
    int end_quad_q_lt_qc = 0, end_quad_q_ge_qc = 0;
    int rev = 0, dom = 0, m_pos_dom = 0, m_neg_dom = 0;
    int q_le_04_n = 0, q_le_04_dom = 0, q_le_04_rev = 0;
    int q_lt_qh_n = 0, q_lt_qh_dom = 0, q_lt_qh_rev = 0;
    int ctrl_rev = 0, ctrl_dom = 0;
};

ShardAgg run_ensemble_shard(
    int sh, double dt, double t_end, bool untruncated, bool use_heun, int mode = 1, bool per_call_nd = false
) {
    ShardAgg agg;
    agg.sh = sh;
    agg.width = 0.1 * std::pow(3.0, sh);
    agg.n = REPS;
    const double qc = 5.0 / 3.0;
    const double qh = 5.0 / 7.0;

    std::vector<std::tuple<Params, TraceSummary, TraceSummary>> results(REPS);

    #pragma omp parallel for schedule(static)
    for (int i = 0; i < REPS; ++i) {
        std::mt19937_64 rng;
        Params p = draw_params(3876, sh, i, rng);
        double t0 = untruncated ? std::min(0.0, 6.0 - 6.0 * p.width) : 0.0;
        TraceSummary s_pulse = integrate_trajectory(p, rng, dt, t0, t_end, mode, use_heun, 1.0, 0.12, 0.0, 6.0, per_call_nd);
        TraceSummary s_ctrl = integrate_trajectory(p, rng, dt, t0, t_end, 0, use_heun, 1.0, 0.12, 0.0, 6.0, per_call_nd);
        results[i] = std::make_tuple(p, s_pulse, s_ctrl);
    }

    for (int i = 0; i < REPS; ++i) {
        const auto& p = std::get<0>(results[i]);
        const auto& sp = std::get<1>(results[i]);
        const auto& sc = std::get<2>(results[i]);
        if (sp.final_class == 0) ++agg.end_pos_d;
        else if (sp.final_class == 1) {
            ++agg.end_neg_d;
            if (p.mode_coupling < qc) ++agg.end_neg_q_lt_qc;
            else ++agg.end_neg_q_ge_qc;
        } else if (sp.final_class == 2) {
            ++agg.end_quad;
            if (p.mode_coupling < qc) ++agg.end_quad_q_lt_qc;
            else ++agg.end_quad_q_ge_qc;
        } else ++agg.end_trans;
        agg.rev += sp.rev;
        agg.dom += sp.dom;
        if (sp.dom) {
            if (sp.m_sign_at_peak > 0) ++agg.m_pos_dom;
            else ++agg.m_neg_dom;
        }
        if (p.mode_coupling <= 0.4) {
            ++agg.q_le_04_n;
            agg.q_le_04_dom += sp.dom;
            agg.q_le_04_rev += sp.rev;
        }
        if (p.mode_coupling < qh) {
            ++agg.q_lt_qh_n;
            agg.q_lt_qh_dom += sp.dom;
            agg.q_lt_qh_rev += sp.rev;
        }
        agg.ctrl_rev += sc.rev;
        agg.ctrl_dom += sc.dom;
    }
    return agg;
}

void write_agg_json(std::ostream& os, const ShardAgg& a) {
    os << "{\"shard\":" << a.sh
       << ",\"width\":" << std::setprecision(17) << a.width
       << ",\"n\":" << a.n
       << ",\"end_pos_d\":" << a.end_pos_d
       << ",\"end_neg_d\":" << a.end_neg_d
       << ",\"end_quad\":" << a.end_quad
       << ",\"end_trans\":" << a.end_trans
       << ",\"end_neg_q_lt_qc\":" << a.end_neg_q_lt_qc
       << ",\"end_neg_q_ge_qc\":" << a.end_neg_q_ge_qc
       << ",\"end_quad_q_lt_qc\":" << a.end_quad_q_lt_qc
       << ",\"end_quad_q_ge_qc\":" << a.end_quad_q_ge_qc
       << ",\"rev\":" << a.rev
       << ",\"dom\":" << a.dom
       << ",\"m_pos_dom\":" << a.m_pos_dom
       << ",\"m_neg_dom\":" << a.m_neg_dom
       << ",\"q_le_04_n\":" << a.q_le_04_n
       << ",\"q_le_04_dom\":" << a.q_le_04_dom
       << ",\"q_le_04_rev\":" << a.q_le_04_rev
       << ",\"q_lt_qh_n\":" << a.q_lt_qh_n
       << ",\"q_lt_qh_dom\":" << a.q_lt_qh_dom
       << ",\"q_lt_qh_rev\":" << a.q_lt_qh_rev
       << ",\"ctrl_rev\":" << a.ctrl_rev
       << ",\"ctrl_dom\":" << a.ctrl_dom
       << "}";
}

struct ConvEntry {
    double dt;
    double rms_l2;
    double max_l2;
    int cls_diff;
};

struct AWSweepEntry {
    double w;
    double amp;
    int n;
    double dt;
    double t_end;
    double u_max;
    double dur;
    double gamma;
    int dom;
    int rev;
    int end_neg_d;
    int end_quad;
    int q_le_04_n;
    int q_le_04_rev;
};

double u_exact_lag(double t, double amp, double w, double t0 = 0.0, double tp = 6.0) {
    double z0 = (t0 - tp - w * w) / (std::sqrt(2.0) * w);
    double z1 = (t - tp - w * w) / (std::sqrt(2.0) * w);
    return amp * w * std::sqrt(M_PI / 2.0) * std::exp(0.5 * w * w - (t - tp))
           * (std::erf(z1) - std::erf(z0));
}

AWSweepEntry run_aw_point(double w, double amp, int n_runs, double dt, double t_end) {
    const double tp = 6.0;
    const double t0 = std::min(0.0, tp - 6.0 * w);
    int dom = 0, rev = 0, end_neg = 0, end_quad = 0, q_le_04_n = 0, q_le_04_rev = 0;

    #pragma omp parallel for schedule(static) reduction(+:dom,rev,end_neg,end_quad,q_le_04_n,q_le_04_rev)
    for (int i = 0; i < n_runs; ++i) {
        std::mt19937_64 rng(3876009000000LL + i);
        auto un = [&]() { return std::generate_canonical<double, 53>(rng); };
        double q = 0.35 + 1.8 * un();
        double sig = 0.005 + 0.06 * un();
        Params p{3876, -1, i, 3876009000000LL + i, w, amp, q, sig};
        TraceSummary s = integrate_trajectory(p, rng, dt, t0, t_end, 1, false, 1.0, 0.12, 0.0, tp, false);
        dom += s.dom;
        rev += s.rev;
        if (s.final_class == 1) ++end_neg;
        else if (s.final_class == 2) ++end_quad;
        if (q <= 0.4) {
            ++q_le_04_n;
            q_le_04_rev += s.rev;
        }
    }

    // Exact erf lag-filter peak, duration above u_d=20/11, and Gamma(A, w)
    double dt_g = std::min(0.0005, w / 20.0);
    long long ng = std::llround((t_end - t0) / dt_g);
    double u_max = 0.0, dur = 0.0, gamma = 0.0;
    for (long long k = 0; k < ng; ++k) {
        double t = t0 + (static_cast<double>(k) + 0.5) * dt_g;
        double ue = u_exact_lag(t, amp, w, t0, tp);
        if (ue > u_max) u_max = ue;
        double g = 0.44 * ue - 0.8;
        if (g > 0.0) {
            gamma += g * dt_g;
            dur += dt_g;
        }
    }
    return {w, amp, n_runs, dt, t_end, u_max, dur, gamma, dom, rev, end_neg, end_quad, q_le_04_n, q_le_04_rev};
}

}  // namespace

int main(int argc, char** argv) {
    std::string stats_path;
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--stats" && i + 1 < argc) {
            stats_path = argv[++i];
        }
    }
    if (stats_path.empty()) {
        std::cerr << "Usage: solve_repaired --stats <out.json>\n";
        return 1;
    }

    // 1. Original-window (t0=0, t_end=30) full-step Euler-Maruyama vs Heun audit
    std::vector<ShardAgg> orig_full30, orig_full150, orig_heun30, repaired_150;
    for (int sh = 0; sh < 4; ++sh) {
        orig_full30.push_back(run_ensemble_shard(sh, 0.002, 30.0, false, false));
        orig_full150.push_back(run_ensemble_shard(sh, 0.002, 150.0, false, false));
        orig_heun30.push_back(run_ensemble_shard(sh, 0.002, 30.0, false, true));
        repaired_150.push_back(run_ensemble_shard(sh, 0.002, 150.0, true, false));
    }

    // 2. Strong convergence vs Heun(dt=0.0005) on first 32 sh=3 paths with A > 4.0
    std::vector<Params> sel;
    for (int i = 0; i < REPS && sel.size() < 32; ++i) {
        std::mt19937_64 r;
        Params p = draw_params(3876, 3, i, r);
        if (p.buoyancy > 4.0) sel.push_back(p);
    }
    const double dt_f = 0.0005, t_conv_end = 30.0;
    const int nf = static_cast<int>(std::llround(t_conv_end / dt_f));
    const int dts_m[4] = {8, 4, 2, 1};
    double rms_sq[4] = {0, 0, 0, 0};
    double max_e[4] = {0, 0, 0, 0};
    int cls_diff[4] = {0, 0, 0, 0};

    std::vector<double> W1(nf), W2(nf);
    for (size_t si = 0; si < sel.size(); ++si) {
        const Params& p = sel[si];
        std::mt19937_64 r(p.seed + 999999);
        std::normal_distribution<double> nd;
        for (int k = 0; k < nf; ++k) {
            W1[k] = std::sqrt(dt_f) * p.noise * nd(r);
            W2[k] = std::sqrt(dt_f) * p.noise * nd(r);
        }
        double dr = 1.0, mr = 0.12, ur = 0.0;
        for (int k = 0; k < nf; ++k) {
            double t = k * dt_f, t2 = (k + 1) * dt_f;
            double pump1 = p.buoyancy * std::exp(-0.5 * sq((t - 6.0) / p.width));
            double pump2 = p.buoyancy * std::exp(-0.5 * sq((t2 - 6.0) / p.width));
            double u1 = ur + dt_f * (pump1 - ur);
            double dd1 = (1.0 + 0.4 * ur - dr * dr - p.mode_coupling * mr * mr) * dr;
            double dm1 = (0.6 + ur - mr * mr - 1.4 * dr * dr) * mr;
            double dp = dr + dt_f * dd1 + W1[k];
            double mp = mr + dt_f * dm1 + W2[k];
            double u2 = ur + 0.5 * dt_f * ((pump1 - ur) + (pump2 - u1));
            double dd2 = (1.0 + 0.4 * u2 - dp * dp - p.mode_coupling * mp * mp) * dp;
            double dm2 = (0.6 + u2 - mp * mp - 1.4 * dp * dp) * mp;
            ur = u2;
            dr += 0.5 * dt_f * (dd1 + dd2) + W1[k];
            mr += 0.5 * dt_f * (dm1 + dm2) + W2[k];
        }
        int cr = classify_state(dr, mr);
        for (int j = 0; j < 4; ++j) {
            int ms = dts_m[j];
            double dt = dt_f * ms;
            double d = 1.0, m = 0.12, u = 0.0;
            for (int k = 0; k < nf; k += ms) {
                double w1 = 0.0, w2 = 0.0;
                for (int q = 0; q < ms; ++q) {
                    w1 += W1[k + q];
                    w2 += W2[k + q];
                }
                double t = k * dt_f;
                double pump = p.buoyancy * std::exp(-0.5 * sq((t - 6.0) / p.width));
                u += dt * (pump - u);
                double dd = (1.0 + 0.4 * u - d * d - p.mode_coupling * m * m) * d;
                double dm = (0.6 + u - m * m - 1.4 * d * d) * m;
                d += dt * dd + w1;
                m += dt * dm + w2;
            }
            double e = std::hypot(d - dr, m - mr);
            rms_sq[j] += e * e;
            if (e > max_e[j]) max_e[j] = e;
            if (classify_state(d, m) != cr) ++cls_diff[j];
        }
    }

    // 3. Detailed branching ratio in sh=3 (t0=0, t_end=150) and (t0=-10.2, t_end=150)
    auto branching_stats = [&](bool untrunc) {
        int pos = 0, neg = 0, quad = 0, tr = 0;
        int qge_neg = 0;
        double qge_neg_max_q = 0.0, qge_neg_min_sig = 1.0;
        const double qc = 5.0 / 3.0, qh = 5.0 / 7.0;
        for (int i = 0; i < REPS; ++i) {
            std::mt19937_64 r;
            Params p = draw_params(3876, 3, i, r);
            double t0 = untrunc ? std::min(0.0, 6.0 - 6.0 * p.width) : 0.0;
            TraceSummary s = integrate_trajectory(p, r, 0.002, t0, 150.0, 1, false);
            if (p.mode_coupling > qh && p.mode_coupling < qc && s.dom && s.min_abs_d < 0.2) {
                if (s.final_class == 0) ++pos;
                else if (s.final_class == 1) ++neg;
                else if (s.final_class == 2) ++quad;
                else ++tr;
            }
            if (p.mode_coupling >= qc && s.final_class == 1) {
                ++qge_neg;
                if (p.mode_coupling > qge_neg_max_q) qge_neg_max_q = p.mode_coupling;
                if (p.noise < qge_neg_min_sig) qge_neg_min_sig = p.noise;
            }
        }
        return std::make_tuple(pos, neg, quad, tr, qge_neg, qge_neg_max_q, qge_neg_min_sig);
    };
    auto br_orig = branching_stats(false);
    auto br_rep = branching_stats(true);

    // 4. Per-call std::normal_distribution replay check (backs exact solve_original.cpp stream)
    struct PerCallRow { int untrunc; double t_end; ShardAgg agg; };
    std::vector<PerCallRow> per_call_rows;
    for (int untrunc : {0, 1}) {
        double te = untrunc ? 150.0 : 30.0;
        for (int sh : {2, 3}) {
            per_call_rows.push_back({untrunc, te, run_ensemble_shard(sh, 0.002, te, untrunc != 0, false, 1, true)});
        }
    }

    // 5. Slow q < 5/3 relaxation check at t=150 vs t=500 (sh=3, i=806, untruncated)
    int slow_idx = 806;
    std::mt19937_64 r_slow;
    Params p_slow = draw_params(3876, 3, slow_idx, r_slow);
    TraceSummary s_slow_150 = integrate_trajectory(p_slow, r_slow, 0.002, -10.2, 150.0, 1, false);
    TraceSummary s_slow_500 = integrate_trajectory(p_slow, r_slow, 0.002, -10.2, 500.0, 1, false);

    // 6. (A, w) takeover-boundary sweep beyond archived A<=7.1 (N=400, t_end=30)
    std::vector<AWSweepEntry> aw_sweep;
    for (double amp : {7.1, 10.0, 15.0, 20.0, 30.0, 50.0}) {
        aw_sweep.push_back(run_aw_point(0.3, amp, 400, 0.002, 30.0));
    }
    for (double amp : {7.1, 15.0, 30.0, 50.0, 100.0}) {
        aw_sweep.push_back(run_aw_point(0.1, amp, 400, 0.002, 30.0));
    }
    for (double amp : {7.1, 500.0, 1000.0, 2000.0, 5000.0, 10000.0}) {
        aw_sweep.push_back(run_aw_point(0.002, amp, 400, 0.0002, 30.0));
    }

    // 6b. Noisy subthreshold Regime-II check (q=0.5, sigma=0.065, constant u=0.95*u_q=6.65, t_end=100, N=400)
    int r2_n = 400, r2_rev = 0, r2_dom = 0;
    const double r2_q = 0.5, r2_sig = 0.065, r2_uq = (1.0 - 0.6 * r2_q) / (r2_q - 0.4);
    const double r2_u = 0.95 * r2_uq, r2_t_end = 100.0, r2_dt = 0.002;
    #pragma omp parallel for schedule(static) reduction(+:r2_rev,r2_dom)
    for (int i = 0; i < r2_n; ++i) {
        std::mt19937_64 rng(3876010000000LL + i);
        std::normal_distribution<double> nd;
        double d = 1.0, m = 0.12, sqrt_dt = std::sqrt(r2_dt);
        int rev = 0, dom = 0;
        long long nsteps = std::llround(r2_t_end / r2_dt);
        for (long long k = 0; k < nsteps; ++k) {
            double dd = (1.0 + 0.4 * r2_u - d * d - r2_q * m * m) * d;
            double dm = (0.6 + r2_u - m * m - 1.4 * d * d) * m;
            d += r2_dt * dd + sqrt_dt * r2_sig * nd(rng);
            m += r2_dt * dm + sqrt_dt * r2_sig * nd(rng);
            if (d < 0.0) rev = 1;
            if (std::fabs(m) > std::fabs(d)) dom = 1;
        }
        r2_rev += rev;
        r2_dom += dom;
    }

    // 6c. Lagged-d noise-free transient m-mode gain vs quasi-steady Gamma_qs (A=7.1, sh=0..3)
    struct LagGainRow { int sh; double w; double amp; double t0; double gam_qs; double gam_dyn; };
    std::vector<LagGainRow> lag_gain_rows;
    for (int sh = 0; sh < 4; ++sh) {
        double w = 0.1 * std::pow(3.0, sh);
        double amp = 7.1, tp = 6.0, dt_l = 0.001, t_end_l = 30.0;
        for (int untrunc : {0, 1}) {
            if (sh < 3 && untrunc == 1) continue;
            double t0 = untrunc ? std::min(0.0, tp - 6.0 * w) : 0.0;
            long long nl = std::llround((t_end_l - t0) / dt_l);
            double d = 1.0, gam_qs = 0.0, gam_dyn = 0.0;
            for (long long k = 0; k < nl; ++k) {
                double t = t0 + static_cast<double>(k) * dt_l;
                double ue = u_exact_lag(t, amp, w, t0, tp);
                double ue_mid = u_exact_lag(t + 0.5 * dt_l, amp, w, t0, tp);
                double k1 = (1.0 + 0.4 * ue - d * d) * d;
                double d_mid = d + 0.5 * dt_l * k1;
                double k2 = (1.0 + 0.4 * ue_mid - d_mid * d_mid) * d_mid;
                d += dt_l * k2;
                double g_qs = 0.44 * ue_mid - 0.8;
                if (g_qs > 0.0) gam_qs += g_qs * dt_l;
                double g_dyn = 0.6 + ue_mid - 1.4 * d_mid * d_mid;
                if (g_dyn > 0.0) gam_dyn += g_dyn * dt_l;
            }
            lag_gain_rows.push_back({sh, w, amp, t0, gam_qs, gam_dyn});
        }
    }

    // 7. Write deterministic JSON (17-digit precision, no timestamps or paths)
    std::ofstream out(stats_path);
    if (!out) {
        std::cerr << "Failed to open output file: " << stats_path << "\n";
        return 1;
    }
    out << std::setprecision(17);
    out << "{\n";
    out << "  \"pc\": 3876,\n";
    out << "  \"replicas_per_shard\": " << REPS << ",\n";
    out << "  \"dt\": 0.002,\n";

    auto emit_arr = [&](const char* key, const std::vector<ShardAgg>& v) {
        out << "  \"" << key << "\": [\n";
        for (size_t i = 0; i < v.size(); ++i) {
            out << "    ";
            write_agg_json(out, v[i]);
            out << (i + 1 < v.size() ? "," : "") << "\n";
        }
        out << "  ],\n";
    };
    emit_arr("orig_full_t30_em", orig_full30);
    emit_arr("orig_full_t150_em", orig_full150);
    emit_arr("orig_full_t30_heun", orig_heun30);
    emit_arr("repaired_untrunc_t150_em", repaired_150);

    out << "  \"strong_convergence_vs_heun_dt0p0005\": [\n";
    for (int j = 0; j < 4; ++j) {
        double dt = dt_f * dts_m[j];
        out << "    {\"dt\":" << dt
            << ",\"n_paths\":" << sel.size()
            << ",\"rms_l2\":" << std::sqrt(rms_sq[j] / static_cast<double>(sel.size()))
            << ",\"max_l2\":" << max_e[j]
            << ",\"cls_diff\":" << cls_diff[j] << "}"
            << (j < 3 ? "," : "") << "\n";
    }
    out << "  ],\n";

    auto emit_br = [&](const char* key, const decltype(br_orig)& b, bool comma) {
        out << "  \"" << key << "\": {\"pos_d\":" << std::get<0>(b)
            << ",\"neg_d\":" << std::get<1>(b)
            << ",\"quad\":" << std::get<2>(b)
            << ",\"trans\":" << std::get<3>(b)
            << ",\"q_ge_qc_end_neg\":" << std::get<4>(b)
            << ",\"q_ge_qc_end_neg_max_q\":" << std::get<5>(b)
            << ",\"q_ge_qc_end_neg_min_noise\":" << std::get<6>(b)
            << "}" << (comma ? "," : "") << "\n";
    };
    emit_br("sh3_branching_orig_t150", br_orig, true);
    emit_br("sh3_branching_repaired_t150", br_rep, true);

    out << "  \"per_call_nd_replay\": [\n";
    for (size_t i = 0; i < per_call_rows.size(); ++i) {
        out << "    {\"untrunc\":" << per_call_rows[i].untrunc
            << ",\"t_end\":" << per_call_rows[i].t_end
            << ",\"agg\":";
        write_agg_json(out, per_call_rows[i].agg);
        out << "}" << (i + 1 < per_call_rows.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    out << "  \"sh3_slow_relaxation_check\": {\"idx\":" << slow_idx
        << ",\"seed\":" << p_slow.seed
        << ",\"q\":" << p_slow.mode_coupling
        << ",\"buoyancy\":" << p_slow.buoyancy
        << ",\"noise\":" << p_slow.noise
        << ",\"d_t150\":" << s_slow_150.d_end
        << ",\"m_t150\":" << s_slow_150.m_end
        << ",\"class_t150\":" << s_slow_150.final_class
        << ",\"d_t500\":" << s_slow_500.d_end
        << ",\"m_t500\":" << s_slow_500.m_end
        << ",\"class_t500\":" << s_slow_500.final_class
        << "},\n";

    out << "  \"aw_dependence_sweep\": [\n";
    for (size_t i = 0; i < aw_sweep.size(); ++i) {
        const auto& e = aw_sweep[i];
        out << "    {\"w\":" << e.w
            << ",\"A\":" << e.amp
            << ",\"n\":" << e.n
            << ",\"dt\":" << e.dt
            << ",\"t_end\":" << e.t_end
            << ",\"u_max\":" << e.u_max
            << ",\"dur\":" << e.dur
            << ",\"gamma\":" << e.gamma
            << ",\"dom\":" << e.dom
            << ",\"rev\":" << e.rev
            << ",\"end_neg_d\":" << e.end_neg_d
            << ",\"end_quad\":" << e.end_quad
            << ",\"q_le_04_n\":" << e.q_le_04_n
            << ",\"q_le_04_rev\":" << e.q_le_04_rev
            << "}" << (i + 1 < aw_sweep.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    out << "  \"regime2_noisy_subthreshold_test\": {\"q\":" << r2_q
        << ",\"u_q\":" << r2_uq
        << ",\"u_const\":" << r2_u
        << ",\"sigma\":" << r2_sig
        << ",\"t_end\":" << r2_t_end
        << ",\"dt\":" << r2_dt
        << ",\"n\":" << r2_n
        << ",\"dom\":" << r2_dom
        << ",\"rev\":" << r2_rev
        << "},\n";

    out << "  \"lagged_d_gain_audit\": [\n";
    for (size_t i = 0; i < lag_gain_rows.size(); ++i) {
        const auto& r = lag_gain_rows[i];
        out << "    {\"shard\":" << r.sh
            << ",\"w\":" << r.w
            << ",\"A\":" << r.amp
            << ",\"t0\":" << r.t0
            << ",\"gamma_qs\":" << r.gam_qs
            << ",\"gain_qs\":" << std::exp(r.gam_qs)
            << ",\"gamma_dyn\":" << r.gam_dyn
            << ",\"gain_dyn\":" << std::exp(r.gam_dyn)
            << "}" << (i + 1 < lag_gain_rows.size() ? "," : "") << "\n";
    }
    out << "  ],\n";

    // 5. High-precision step-0 check for sh=3 seed 3876003000000 (proves 6-digit formatting bug)
    {
        std::mt19937_64 r;
        Params p = draw_params(3876, 3, 0, r);
        std::normal_distribution<double> nd;
        double g1 = nd(r), g2 = nd(r);
        double dt = 0.002;
        double u1 = dt * p.buoyancy * std::exp(-0.5 * sq((0.0 - 6.0) / p.width));
        double d0 = 1.0 + dt * (1.0 - 1.0 - p.mode_coupling * 0.0144) * 1.0 + std::sqrt(dt) * p.noise * g1;
        double d1 = 1.0 + dt * (1.0 + 0.4 * u1 - 1.0 - p.mode_coupling * 0.0144) * 1.0 + std::sqrt(dt) * p.noise * g1;
        double m0 = 0.12 + dt * (0.6 - 0.0144 - 1.4) * 0.12 + std::sqrt(dt) * p.noise * g2;
        double m1 = 0.12 + dt * (0.6 + u1 - 0.0144 - 1.4) * 0.12 + std::sqrt(dt) * p.noise * g2;
        out << "  \"step0_precision_demo\": {\"seed\":" << p.seed
            << ",\"u1\":" << u1
            << ",\"d_ctrl\":" << d0
            << ",\"d_pulse\":" << d1
            << ",\"d_diff_exact\":" << (d1 - d0)
            << ",\"d_diff_expected\":" << (dt * 0.4 * u1)
            << ",\"m_ctrl\":" << m0
            << ",\"m_pulse\":" << m1
            << ",\"m_diff_exact\":" << (m1 - m0)
            << ",\"m_diff_expected\":" << (dt * 1.0 * u1 * 0.12)
            << "}\n";
    }
    out << "}\n";
    out.close();
    if (!out) {
        std::cerr << "Write error on " << stats_path << "\n";
        return 1;
    }
    return 0;
}
