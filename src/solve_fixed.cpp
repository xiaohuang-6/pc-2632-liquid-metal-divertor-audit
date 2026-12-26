#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using D = vector<double>;

struct Run {
    int pc, c, a, b, rep;
    mt19937_64 rng;
    normal_distribution<double> normal;
    Run(int n, int case_id, int r)
        : pc(n), c(case_id), a(case_id % 4), b(case_id / 4), rep(r),
          rng(1000003ULL * static_cast<uint64_t>(n) + static_cast<uint64_t>(r)) {}
    double U() { return generate_canonical<double, 53>(rng); }
    double G() { return normal(rng); }
};

static inline double flux_orig(double h, double B, double d) {
    return d * h * h / (h + B * B);
}

static inline double flux_orig_prime(double h, double B, double d) {
    double b2 = B * B, s = h + b2;
    return d * h * (h + 2.0 * b2) / (s * s);
}

// Exact Theorem 3 open-channel Hartmann MHD flux (normalized so f(h=1, Ha->0) = d)
// f_norm(h; Ha0, cw) = d * h^3 * [3 * (1+cw) * (1 - G(Ha)) / (Ha^2 * (cw + G(Ha)))]
// where Ha = Ha0 * h, G(Ha) = tanh(Ha)/Ha.
static inline double G_hartmann(double x) {
    if (x < 1e-4) {
        double x2 = x * x;
        return 1.0 - x2 / 3.0 + (2.0 / 15.0) * x2 * x2 - (17.0 / 315.0) * x2 * x2 * x2;
    }
    return tanh(x) / x;
}

static inline double one_minus_G_over_x2(double x) {
    if (x < 1e-3) {
        double x2 = x * x;
        return 1.0 / 3.0 - (2.0 / 15.0) * x2 + (17.0 / 315.0) * x2 * x2 - (62.0 / 2835.0) * x2 * x2 * x2;
    }
    return (1.0 - tanh(x) / x) / (x * x);
}

static inline double flux_hartmann(double h, double B, double d, double cw, bool cw_inf, double ha_scale = 2.0) {
    double Ha = ha_scale * B * h;
    if (cw_inf) {
        return d * h * h * h * 3.0 * one_minus_G_over_x2(Ha);
    }
    double G = G_hartmann(Ha);
    return d * h * h * h * 3.0 * (1.0 + cw) * one_minus_G_over_x2(Ha) / (cw + G);
}

static inline double evap_orig(double h, double T) {
    return min(0.1 * h, 0.005 * exp(min(8.0, 5.0 * (T - 1.0))));
}

static inline double evap_unclamped_exp(double T, double& dE) {
    double x = min(50.0, 5.0 * (T - 1.0));
    double e = 0.005 * exp(x);
    dE = 5.0 * e;
    return e;
}

// Arrhenius Hertz-Knudsen matched to value=0.005 and rel slope=5 at T=1: Bv=5.5, A=0.005*exp(5.5)
static inline double evap_arrhenius(double T, double& dE) {
    constexpr double Bv = 5.5;
    static const double A = 0.005 * exp(Bv);
    if (T <= 1e-9) { dE = 0.0; return 0.0; }
    double e = A * exp(-Bv / T) / sqrt(T);
    dE = e * (Bv / (T * T) - 0.5 / T);
    return e;
}

// Continuum Theorem 1b lower bound at x=1 for original flux with alpha=0.1
static inline double Phi_B(double h, double B) {
    double b2 = B * B;
    return log(h + b2) - b2 / (h + b2);
}

static double h_sat_cont(double x, double B, double d, double alpha = 0.1) {
    double target = Phi_B(1.0, B) - (alpha / d) * x;
    if (target <= Phi_B(0.0, B)) return 0.0;
    double lo = 0.0, hi = 1.0;
    for (int it = 0; it < 100; it++) {
        double mid = 0.5 * (lo + hi);
        if (Phi_B(mid, B) < target) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

// Exact discrete upwind recursion for saturated evaporation alpha*h
static double h_sat_disc_outlet(int N, double B, double d, double alpha = 0.1) {
    double dx = 1.0 / N;
    double f_prev = flux_orig(1.0, B, d);
    double h = 1.0;
    for (int i = 0; i < N; i++) {
        // Solve f(h_i) + alpha*dx*h_i = f_prev
        double lo = 0.0, hi = h;
        if (f_prev <= 0.0) return 0.0;
        for (int it = 0; it < 80; it++) {
            double mid = 0.5 * (lo + hi);
            double val = flux_orig(mid, B, d) + alpha * dx * mid;
            if (val < f_prev) lo = mid; else hi = mid;
        }
        h = 0.5 * (lo + hi);
        f_prev = flux_orig(h, B, d);
    }
    return h;
}

struct AuditStats {
    int c, rep;
    double B, d, f0, minFilm, peakT, minT, evaporated;
    double t_minFilm, x_minFilm, t_peakT, x_peakT;
    double mass_err, energy_err;
    double h_out_final, h_out_peakphase, T_out_final, T_max_final;
    double h_sat_c, h_sat_d;
    long long clamp_h_hits, clamp_exp_hits;
    int nonmono_final, min_not_outlet;
    D depth_final;
};

static AuditStats run_audit_replay(int c, int rep, int N = 96, int n = 24000, double dt = 0.001, bool cell_center = false) {
    Run r(2632, c, rep);
    double dx = 1.0 / N;
    double B = 0.1 + r.U() * 2.0;
    double load = 0.5 + 0.35 * r.a;
    double drive = 0.7 + 0.4 * r.U();
    double f0 = drive / (1.0 + B * B);
    double q0 = 0.2 * f0;

    D h(N, 1.0), E(N, 0.2), f(N + 1, 0.0), q(N + 1, 0.0);
    D h_peakphase(N, 1.0);
    double forcing = 0.0, loss = 0.0, minh = 1.0, maxT = 0.0, minT = 0.2;
    double t_minh = 0.0, x_minh = 0.0, t_maxT = 0.0, x_maxT = 0.0;
    long long clamp_h_hits = 0, clamp_exp_hits = 0;

    double H0 = N * 1.0 * dx;
    double E0 = N * 0.2 * dx;
    double int_f_in = 0.0, int_f_out = 0.0;
    double int_q_in = 0.0, int_q_out = 0.0, int_Q = 0.0, int_cool = 0.0, int_lat = 0.0;

    D sp(N);
    for (int i = 0; i < N; i++) {
        double x = cell_center ? (i + 0.5) * dx : i * dx;
        sp[i] = exp(-pow((x - 0.5) / 0.23, 2));
    }

    for (int t = 0; t < n; t++) {
        forcing = 0.995 * forcing + 0.1 * r.G();
        double tf = 1.0 + 0.2 * tanh(forcing) + r.b * 2.0 * exp(-pow(((t % 1000) - 300) / 60.0, 2));
        f[0] = f0; q[0] = q0;
        for (int i = 0; i < N; i++) {
            f[i + 1] = flux_orig(h[i], B, drive);
            q[i + 1] = f[i + 1] * E[i] / h[i];
        }
        int_f_in += f[0] * dt; int_f_out += f[N] * dt;
        int_q_in += q[0] * dt; int_q_out += q[N] * dt;
        for (int i = 0; i < N; i++) {
            double T = E[i] / h[i];
            double raw_arg = 5.0 * (T - 1.0);
            if (raw_arg >= 8.0) clamp_exp_hits++;
            double ev_exp = 0.005 * exp(min(8.0, raw_arg));
            double ev_cap = 0.1 * h[i];
            if (ev_exp >= ev_cap) clamp_h_hits++;
            double ev = min(ev_cap, ev_exp);
            double heat = load * tf * sp[i];
            h[i] += dt * ((f[i] - f[i + 1]) / dx - ev);
            E[i] += dt * ((q[i] - q[i + 1]) / dx + heat - 0.55 * T - (2.0 + T) * ev);
            loss += ev * dx * dt;
            int_Q += heat * dx * dt;
            int_cool += 0.55 * T * dx * dt;
            int_lat += (2.0 + T) * ev * dx * dt;
            if (h[i] < minh) { minh = h[i]; t_minh = (t + 1) * dt; x_minh = (i + 0.5) * dx; }
            if (T > maxT) { maxT = T; t_maxT = t * dt; x_maxT = (i + 0.5) * dx; }
            if (T < minT) { minT = T; }
        }
        if (t == 23300) h_peakphase = h;
    }

    double Hend = 0.0, Eend = 0.0, Tmax_f = 0.0;
    int nonmono = 0;
    int argmin_i = 0;
    for (int i = 0; i < N; i++) {
        Hend += h[i] * dx;
        Eend += E[i] * dx;
        double Tf = E[i] / h[i];
        if (Tf > Tmax_f) Tmax_f = Tf;
        if (i > 0 && h[i] > h[i - 1]) nonmono = 1;
        if (h[i] < h[argmin_i]) argmin_i = i;
    }
    AuditStats st;
    st.c = c; st.rep = rep; st.B = B; st.d = drive; st.f0 = f0;
    st.minFilm = minh; st.peakT = maxT; st.minT = minT; st.evaporated = loss;
    st.t_minFilm = t_minh; st.x_minFilm = x_minh; st.t_peakT = t_maxT; st.x_peakT = x_maxT;
    st.mass_err = (Hend - H0) - (int_f_in - int_f_out - loss);
    st.energy_err = (Eend - E0) - (int_q_in - int_q_out + int_Q - int_cool - int_lat);
    st.h_out_final = h[N - 1]; st.h_out_peakphase = h_peakphase[N - 1];
    st.T_out_final = E[N - 1] / h[N - 1]; st.T_max_final = Tmax_f;
    st.h_sat_c = h_sat_cont(1.0, B, drive);
    st.h_sat_d = h_sat_disc_outlet(N, B, drive);
    st.clamp_h_hits = clamp_h_hits; st.clamp_exp_hits = clamp_exp_hits;
    st.nonmono_final = nonmono; st.min_not_outlet = (argmin_i != N - 1) ? 1 : 0;
    st.depth_final = move(h);
    return st;
}

// Scheme-comparison runner for convergence study (Forward Euler vs SSPRK2 Heun)
struct ConvOut { double minFilm, peakT, evaporated, h_out, T_max_final, mass_err, energy_err; };

static ConvOut run_conv(int c, int rep, int N, double dt, bool cell_center, bool ssprk2) {
    Run r(2632, c, rep);
    int n = static_cast<int>(llround(24.0 / dt));
    double dx = 1.0 / N;
    double B = 0.1 + r.U() * 2.0;
    double load = 0.5 + 0.35 * r.a;
    double drive = 0.7 + 0.4 * r.U();
    double f0 = drive / (1.0 + B * B), q0 = 0.2 * f0;

    // Precompute deterministic forcing on the base dt_base=0.001 grid and interpolate linearly for fair refinement!
    int n_base = 24000;
    D Fbase(n_base + 1, 0.0);
    for (int k = 1; k <= n_base; k++) Fbase[k] = 0.995 * Fbase[k - 1] + 0.1 * r.G();
    auto F_at = [&](double t_val) {
        double s = max(0.0, min(static_cast<double>(n_base), t_val / 0.001));
        int k = min(n_base - 1, static_cast<int>(floor(s)));
        double w = s - k;
        return (1.0 - w) * Fbase[k] + w * Fbase[k + 1];
    };
    auto pulse_at = [&](double t_val) {
        double ph = fmod(t_val, 1.0);
        if (ph < 0.0) ph += 1.0;
        return exp(-pow((ph - 0.3) / 0.06, 2));
    };

    D sp(N);
    for (int i = 0; i < N; i++) {
        double x = cell_center ? (i + 0.5) * dx : i * dx;
        sp[i] = exp(-pow((x - 0.5) / 0.23, 2));
    }

    D h(N, 1.0), E(N, 0.2), h1(N), E1(N), kh1(N), kE1(N), kh2(N), kE2(N), f(N + 1), q(N + 1);
    double loss = 0.0, minh = 1.0, maxT = 0.0;
    double int_fin = 0.0, int_fout = 0.0, int_qin = 0.0, int_qout = 0.0, int_Q = 0.0, int_cool = 0.0, int_lat = 0.0;

    auto rhs = [&](const D& hh, const D& EE, double t_val, D& dh, D& dE, double& ev_sum, double& fout, double& qout, double& Qsum, double& Csum, double& Lsum) {
        double tf = 1.0 + 0.2 * tanh(F_at(t_val + 0.001)) + r.b * 2.0 * pulse_at(t_val);
        f[0] = f0; q[0] = q0;
        for (int i = 0; i < N; i++) {
            f[i + 1] = flux_orig(hh[i], B, drive);
            q[i + 1] = f[i + 1] * EE[i] / hh[i];
        }
        ev_sum = 0.0; Qsum = 0.0; Csum = 0.0; Lsum = 0.0;
        fout = f[N]; qout = q[N];
        for (int i = 0; i < N; i++) {
            double T = EE[i] / hh[i];
            double ev = evap_orig(hh[i], T);
            double heat = load * tf * sp[i];
            dh[i] = (f[i] - f[i + 1]) / dx - ev;
            dE[i] = (q[i] - q[i + 1]) / dx + heat - 0.55 * T - (2.0 + T) * ev;
            ev_sum += ev * dx; Qsum += heat * dx; Csum += 0.55 * T * dx; Lsum += (2.0 + T) * ev * dx;
        }
    };

    for (int t = 0; t < n; t++) {
        double tv = t * dt;
        double ev1, fo1, qo1, Q1, C1, L1;
        rhs(h, E, tv, kh1, kE1, ev1, fo1, qo1, Q1, C1, L1);
        for (int i = 0; i < N; i++) { maxT = max(maxT, E[i] / h[i]); }
        if (!ssprk2) {
            for (int i = 0; i < N; i++) {
                h[i] += dt * kh1[i];
                E[i] += dt * kE1[i];
                minh = min(minh, h[i]);
            }
            loss += dt * ev1; int_fin += dt * f0; int_fout += dt * fo1;
            int_qin += dt * q0; int_qout += dt * qo1; int_Q += dt * Q1; int_cool += dt * C1; int_lat += dt * L1;
        } else {
            for (int i = 0; i < N; i++) {
                h1[i] = h[i] + dt * kh1[i];
                E1[i] = E[i] + dt * kE1[i];
            }
            double ev2, fo2, qo2, Q2, C2, L2;
            rhs(h1, E1, tv + dt, kh2, kE2, ev2, fo2, qo2, Q2, C2, L2);
            for (int i = 0; i < N; i++) {
                h[i] += 0.5 * dt * (kh1[i] + kh2[i]);
                E[i] += 0.5 * dt * (kE1[i] + kE2[i]);
                minh = min(minh, h[i]);
            }
            loss += 0.5 * dt * (ev1 + ev2); int_fin += dt * f0; int_fout += 0.5 * dt * (fo1 + fo2);
            int_qin += dt * q0; int_qout += 0.5 * dt * (qo1 + qo2);
            int_Q += 0.5 * dt * (Q1 + Q2); int_cool += 0.5 * dt * (C1 + C2); int_lat += 0.5 * dt * (L1 + L2);
        }
    }
    double Hend = 0.0, Eend = 0.0, Tmax_f = 0.0;
    for (int i = 0; i < N; i++) { Hend += h[i] * dx; Eend += E[i] * dx; Tmax_f = max(Tmax_f, E[i] / h[i]); }
    return {minh, maxT, loss, h[N - 1], Tmax_f, (Hend - 1.0) - (int_fin - int_fout - loss), (Eend - 0.2) - (int_qin - int_qout + int_Q - int_cool - int_lat)};
}

// Semi-implicit positivity-preserving solver for ablation models!
// Variant: "orig_imp", "unclamped_exp", "shield_exp", "arrhenius", "const_flux", "hartmann_insul", "hartmann_cond"
struct AblOut {
    double minFilm, peakT, evaporated, mass_err, energy_err;
    int dryout;
    double t_dry;
};

static double solve_implicit_T(double hstar, double Tstar, double heat, double dt, double gamma_s, bool arrhenius) {
    constexpr double kappa = 0.55, L = 2.0;
    double rhs = hstar * Tstar;
    auto eval = [&](double T, double& g, double& dg) {
        double dE = 0.0;
        double ev = arrhenius ? evap_arrhenius(T, dE) : evap_unclamped_exp(T, dE);
        double denom = 1.0 + gamma_s * ev;
        double Qnet = heat / denom;
        double dQnet = -heat * gamma_s * dE / (denom * denom);
        g = (hstar + kappa * dt) * T + L * dt * ev - dt * Qnet - rhs;
        dg = (hstar + kappa * dt) + L * dt * dE - dt * dQnet;
    };
    double lo = 0.0, hi = max({1.0, Tstar, heat / kappa + 0.5});
    // Guarantee bracket
    double glo, dlo, ghi, dhi;
    eval(lo, glo, dlo);
    while (glo > 0.0 && lo > -10.0) { lo -= 1.0; eval(lo, glo, dlo); }
    eval(hi, ghi, dhi);
    while (ghi < 0.0) { hi *= 2.0; eval(hi, ghi, dhi); }
    double T = max(lo, min(hi, Tstar));
    for (int it = 0; it < 40; it++) {
        double g, dg;
        eval(T, g, dg);
        if (abs(g) <= 1e-13 * max(1.0, abs(rhs) + abs(heat * dt))) return T;
        if (g < 0.0) lo = T; else hi = T;
        double Tnew = (dg > 1e-15) ? (T - g / dg) : 0.5 * (lo + hi);
        if (!(Tnew > lo && Tnew < hi)) Tnew = 0.5 * (lo + hi);
        T = Tnew;
    }
    return 0.5 * (lo + hi);
}

static AblOut run_ablation(int c, int rep, const string& variant, double gamma_s = 0.0, int N = 96, double dt = 0.001) {
    Run r(2632, c, rep);
    int n = static_cast<int>(llround(24.0 / dt));
    double dx = 1.0 / N;
    double B = 0.1 + r.U() * 2.0;
    double load = 0.5 + 0.35 * r.a;
    double drive = 0.7 + 0.4 * r.U();

    double f0 = 0.0;
    bool use_arrh = (variant == "arrhenius");
    bool hm_ins = (variant == "hartmann_insul" || variant == "hartmann_insul_unrescaled_f0B1p1" || variant == "hartmann_insul_self_f0");
    bool hm_cond = (variant == "hartmann_cond" || variant == "hartmann_cond_unrescaled_f0B1p1" || variant == "hartmann_cond_self_f0");
    bool hm_rescale = (variant == "hartmann_insul" || variant == "hartmann_cond");
    bool hm_self_f0 = (variant == "hartmann_insul_self_f0" || variant == "hartmann_cond_self_f0");
    bool use_unclamped = (variant == "unclamped_exp" || variant == "unclamped_only_left" || variant == "shield_exp" || use_arrh || variant == "const_flux" || variant == "const_f0_only_unclamped_cc" || hm_ins || hm_cond);
    bool const_f0 = (variant == "const_f0_only_left" || variant == "const_f0_bulk_B1p1_left" || variant == "const_f0_only_unclamped_cc" || variant == "const_flux" || hm_rescale || variant == "hartmann_insul_unrescaled_f0B1p1" || variant == "hartmann_cond_unrescaled_f0B1p1");
    bool const_bulk_B = (variant == "bulk_B1p1_only_left" || variant == "const_f0_bulk_B1p1_left" || variant == "const_flux");
    bool cell_center = !(variant == "orig_left_face" || variant == "const_f0_only_left" || variant == "bulk_B1p1_only_left" || variant == "const_f0_bulk_B1p1_left" || variant == "unclamped_only_left");

    // Note: all Hartmann variants use Ha = 2*B*h (ha_scale = 2.0).
    // Only hartmann_insul / hartmann_cond rescale drive_h so flux_hartmann(1.0, B, drive_h) == f0 (canceling B-dependence at h=1).
    if (hm_self_f0) {
        f0 = flux_hartmann(1.0, B, drive, 0.0, hm_cond, 2.0);
    } else if (const_f0) {
        f0 = drive / (1.0 + 1.1 * 1.1); // fixed at mean B=1.1, decoupled from B
    } else {
        f0 = flux_orig(1.0, B, drive);
    }
    double q0 = 0.2 * f0;

    double drive_h = drive;
    if (hm_rescale) {
        double unit = flux_hartmann(1.0, B, 1.0, 0.0, hm_cond, 2.0);
        drive_h = f0 / unit;
    }

    D sp(N);
    for (int i = 0; i < N; i++) {
        double x = cell_center ? (i + 0.5) * dx : i * dx;
        sp[i] = exp(-pow((x - 0.5) / 0.23, 2));
    }
    D h(N, 1.0), E(N, 0.2), f(N + 1), q(N + 1);
    double forcing = 0.0, loss = 0.0, minh = 1.0, maxT = 0.0;
    double int_fin = 0.0, int_fout = 0.0, int_qin = 0.0, int_qout = 0.0, int_Q = 0.0, int_cool = 0.0, int_lat = 0.0;
    int dryout = 0; double t_dry = -1.0;

    for (int t = 0; t < n; t++) {
        forcing = 0.995 * forcing + 0.1 * r.G();
        double tf = 1.0 + 0.2 * tanh(forcing) + r.b * 2.0 * exp(-pow(((t % 1000) - 300) / 60.0, 2));
        f[0] = f0; q[0] = q0;
        for (int i = 0; i < N; i++) {
            double fi;
            if (hm_ins) fi = flux_hartmann(h[i], B, drive_h, 0.0, false, 2.0);
            else if (hm_cond) fi = flux_hartmann(h[i], B, drive_h, 0.0, true, 2.0);
            else if (const_bulk_B) fi = flux_orig(h[i], 1.1, drive);
            else fi = flux_orig(h[i], B, drive);
            f[i + 1] = fi;
            q[i + 1] = fi * E[i] / h[i];
        }
        int_fin += f[0] * dt; int_fout += f[N] * dt;
        int_qin += q[0] * dt; int_qout += q[N] * dt;
        for (int i = 0; i < N; i++) {
            double heat = load * tf * sp[i];
            if (!use_unclamped) {
                double T = E[i] / h[i];
                double ev = evap_orig(h[i], T);
                h[i] += dt * ((f[i] - f[i + 1]) / dx - ev);
                E[i] += dt * ((q[i] - q[i + 1]) / dx + heat - 0.55 * T - (2.0 + T) * ev);
                loss += ev * dx * dt;
                int_Q += heat * dx * dt; int_cool += 0.55 * T * dx * dt; int_lat += (2.0 + T) * ev * dx * dt;
                minh = min(minh, h[i]); maxT = max(maxT, T);
            } else {
                // Advection step
                double hs = h[i] + dt * (f[i] - f[i + 1]) / dx;
                double Es = E[i] + dt * (q[i] - q[i + 1]) / dx;
                if (hs <= 1e-4) { dryout = 1; t_dry = (t + 1) * dt; minh = 0.0; goto done; }
                double Ts = Es / hs;
                double Tn = solve_implicit_T(hs, Ts, heat, dt, gamma_s, use_arrh);
                double dummy;
                double ev = use_arrh ? evap_arrhenius(Tn, dummy) : evap_unclamped_exp(Tn, dummy);
                double Qnet = heat / (1.0 + gamma_s * ev);
                double hn = hs - dt * ev;
                if (hn <= 1e-4) {
                    dryout = 1; t_dry = (t + 1) * dt; minh = 0.0; maxT = max(maxT, Tn); goto done;
                }
                double En = hn * Tn;
                h[i] = hn; E[i] = En;
                loss += ev * dx * dt;
                int_Q += Qnet * dx * dt; int_cool += 0.55 * Tn * dx * dt; int_lat += (2.0 + Tn) * ev * dx * dt;
                minh = min(minh, hn); maxT = max(maxT, Tn);
            }
        }
    }
done:
    double Hend = 0.0, Eend = 0.0;
    for (int i = 0; i < N; i++) { Hend += h[i] * dx; Eend += E[i] * dx; }
    double merr = dryout ? 0.0 : (Hend - 1.0) - (int_fin - int_fout - loss);
    double eerr = dryout ? 0.0 : (Eend - 0.2) - (int_qin - int_qout + int_Q - int_cool - int_lat);
    return {minh, maxT, loss, merr, eerr, dryout, t_dry};
}

static void write_summary_ablation(ofstream& out, const string& label, double gamma_s, int reps, bool first_entry) {
    if (!first_entry) out << ",";
    out << "{\"variant\":\"" << label << "\",\"gamma_s\":" << gamma_s << ",\"reps_per_case\":" << reps << ",\"cases\":[";
    for (int c = 0; c < 8; c++) {
        vector<AblOut> res(reps);
        #pragma omp parallel for schedule(dynamic, 8)
        for (int rep = 0; rep < reps; rep++) {
            res[rep] = run_ablation(c, rep, label, gamma_s);
        }
        int nd = 0;
        double sm = 0, st = 0, se = 0, min_mf = 1e9, max_pt = 0, mmax_err = 0, emax_err = 0;
        double sm_wet = 0, st_wet = 0; int nw = 0;
        for (auto& x : res) {
            nd += x.dryout;
            sm += x.minFilm; st += x.peakT; se += x.evaporated;
            min_mf = min(min_mf, x.minFilm); max_pt = max(max_pt, x.peakT);
            mmax_err = max(mmax_err, abs(x.mass_err));
            emax_err = max(emax_err, abs(x.energy_err));
            if (!x.dryout) { sm_wet += x.minFilm; st_wet += x.peakT; nw++; }
        }
        if (c > 0) out << ",";
        out << "{\"case\":" << c << ",\"dryouts\":" << nd
            << ",\"minFilm_mean\":" << sm / reps << ",\"minFilm_min\":" << min_mf
            << ",\"peakT_mean\":" << st / reps << ",\"peakT_max\":" << max_pt
            << ",\"evap_mean\":" << se / reps
            << ",\"wet_count\":" << nw
            << ",\"wet_minFilm_mean\":" << (nw ? sm_wet / nw : 0.0)
            << ",\"wet_peakT_mean\":" << (nw ? st_wet / nw : 0.0)
            << ",\"max_mass_err\":" << mmax_err
            << ",\"max_energy_err\":" << emax_err << "}";
    }
    out << "]}";
}

int main(int argc, char** argv) {
    string mode = (argc > 1) ? argv[1] : "all";
    string outdir = (argc > 2) ? argv[2] : ".";
    cout << setprecision(17);

    // 1. Full 8,192-row audit replay (exact original scheme + extra diagnostics)
    if (mode == "all" || mode == "replay") {
        int nrep = 1024;
        vector<AuditStats> all(8 * nrep);
        #pragma omp parallel for schedule(dynamic, 16)
        for (int idx = 0; idx < 8 * nrep; idx++) {
            all[idx] = run_audit_replay(idx / nrep, idx % nrep, 96, 24000, 0.001, false);
        }
        ofstream f(outdir + "/replay_audit.json");
        f << setprecision(17);
        f << "{\"rows\":" << all.size() << ",\"cases\":[";
        for (int c = 0; c < 8; c++) {
            double smf = 0, spt = 0, sev = 0, minmf = 1e9, maxpt = 0, minT_all = 1e9;
            double max_merr = 0, max_eerr = 0, min_mc = 1e9, min_md = 1e9;
            double max_gap_final = 0, max_gap_pk = 0;
            long long total_ch = 0, total_ce = 0;
            int runs_ch = 0, runs_ce = 0, nonm = 0, not_out = 0;
            for (int r = 0; r < nrep; r++) {
                const auto& st = all[c * nrep + r];
                smf += st.minFilm; spt += st.peakT; sev += st.evaporated;
                minmf = min(minmf, st.minFilm); maxpt = max(maxpt, st.peakT);
                minT_all = min(minT_all, st.minT);
                max_merr = max(max_merr, abs(st.mass_err));
                max_eerr = max(max_eerr, abs(st.energy_err));
                min_mc = min(min_mc, st.minFilm - st.h_sat_c);
                min_md = min(min_md, st.minFilm - st.h_sat_d);
                max_gap_final = max(max_gap_final, st.h_out_final - st.minFilm);
                max_gap_pk = max(max_gap_pk, st.h_out_peakphase - st.minFilm);
                total_ch += st.clamp_h_hits; total_ce += st.clamp_exp_hits;
                if (st.clamp_h_hits > 0) runs_ch++;
                if (st.clamp_exp_hits > 0) runs_ce++;
                nonm += st.nonmono_final; not_out += st.min_not_outlet;
            }
            if (c > 0) f << ",";
            f << "{\"case\":" << c
              << ",\"minFilm_mean\":" << smf / nrep << ",\"minFilm_min\":" << minmf
              << ",\"peakT_mean\":" << spt / nrep << ",\"peakT_max\":" << maxpt
              << ",\"minT_min\":" << minT_all
              << ",\"evap_mean\":" << sev / nrep
              << ",\"max_mass_err\":" << max_merr << ",\"max_energy_err\":" << max_eerr
              << ",\"min_margin_cont\":" << min_mc << ",\"min_margin_disc\":" << min_md
              << ",\"max_hout_minus_minFilm\":" << max_gap_final
              << ",\"max_hpeak_minus_minFilm\":" << max_gap_pk
              << ",\"clamp_h_cellsteps\":" << total_ch << ",\"clamp_h_runs\":" << runs_ch
              << ",\"clamp_exp_cellsteps\":" << total_ce << ",\"clamp_exp_runs\":" << runs_ce
              << ",\"nonmono_final\":" << nonm << ",\"min_not_outlet\":" << not_out << "}";
        }
        f << "],\"spot_checks\":[";
        // Save full exact 17-digit rows for selected reps (c, rep) to compare directly with archive
        vector<pair<int,int>> spots = {{0,0},{3,0},{6,0},{7,0},{7,176},{7,448},{7,775},{7,66},{7,14},{7,87}};
        for (size_t k = 0; k < spots.size(); k++) {
            const auto& st = all[spots[k].first * nrep + spots[k].second];
            if (k > 0) f << ",";
            f << "{\"case\":" << st.c << ",\"rep\":" << st.rep
              << ",\"field\":" << st.B << ",\"drive\":" << st.d << ",\"f0\":" << st.f0
              << ",\"minFilm\":" << st.minFilm << ",\"t_minFilm\":" << st.t_minFilm << ",\"x_minFilm\":" << st.x_minFilm
              << ",\"peakT\":" << st.peakT << ",\"t_peakT\":" << st.t_peakT << ",\"x_peakT\":" << st.x_peakT
              << ",\"evaporated\":" << st.evaporated << ",\"h_out_final\":" << st.h_out_final
              << ",\"T_out_final\":" << st.T_out_final << ",\"T_max_final\":" << st.T_max_final
              << ",\"h_sat_cont\":" << st.h_sat_c << ",\"h_sat_disc\":" << st.h_sat_d
              << ",\"clamp_h_hits\":" << st.clamp_h_hits << ",\"clamp_exp_hits\":" << st.clamp_exp_hits
              << ",\"mass_err\":" << st.mass_err << ",\"energy_err\":" << st.energy_err << "}";
        }
        // Also dump compact per-run arrays for exact archive verification (all 8192)
        ofstream fr(outdir + "/replay_rows.tsv");
        fr << setprecision(17);
        fr << "case\trep\tfield\tdrive\tminFilm\tpeakT\tevaporated\tclamp_h_hits\tmass_err\tenergy_err\th_sat_cont\th_sat_disc\tt_minFilm\tt_peakT\n";
        for (const auto& st : all) {
            fr << st.c << "\t" << st.rep << "\t" << st.B << "\t" << st.d << "\t"
               << st.minFilm << "\t" << st.peakT << "\t" << st.evaporated << "\t"
               << st.clamp_h_hits << "\t" << st.mass_err << "\t" << st.energy_err << "\t"
               << st.h_sat_c << "\t" << st.h_sat_d << "\t" << st.t_minFilm << "\t" << st.t_peakT << "\n";
        }
        f << "]}\n";
    }

    // 2. Grid/time-step & scheme convergence + cell-center shift audit
    if (mode == "all" || mode == "conv") {
        vector<pair<int,int>> probes = {{0,0},{3,0},{7,0},{7,448}};
        vector<pair<int,double>> levels = {{48,0.002},{96,0.001},{192,0.0005},{384,0.00025},{768,0.000125}};
        ofstream f(outdir + "/convergence.json");
        f << setprecision(17);
        f << "{\"runs\":[";
        struct Job { int c, rep, N; double dt; bool cc, rk; };
        vector<Job> jobs;
        for (auto p : probes) {
            for (auto lv : levels) {
                jobs.push_back({p.first, p.second, lv.first, lv.second, false, false}); // orig FE, left face
                jobs.push_back({p.first, p.second, lv.first, lv.second, true, false});  // FE, cell center
                if (lv.first <= 384)
                    jobs.push_back({p.first, p.second, lv.first, lv.second, true, true}); // SSPRK2, cell center
            }
        }
        vector<ConvOut> outs(jobs.size());
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t k = 0; k < jobs.size(); k++) {
            const auto& j = jobs[k];
            outs[k] = run_conv(j.c, j.rep, j.N, j.dt, j.cc, j.rk);
        }
        for (size_t k = 0; k < jobs.size(); k++) {
            const auto& j = jobs[k]; const auto& o = outs[k];
            if (k > 0) f << ",";
            f << "{\"case\":" << j.c << ",\"rep\":" << j.rep
              << ",\"N\":" << j.N << ",\"dt\":" << j.dt
              << ",\"cell_center\":" << (j.cc ? "true" : "false")
              << ",\"ssprk2\":" << (j.rk ? "true" : "false")
              << ",\"minFilm\":" << o.minFilm << ",\"peakT\":" << o.peakT
              << ",\"evaporated\":" << o.evaporated << ",\"h_out\":" << o.h_out
              << ",\"T_max_final\":" << o.T_max_final
              << ",\"mass_err\":" << o.mass_err << ",\"energy_err\":" << o.energy_err << "}";
        }
        f << "]}\n";
    }

    // 3. Physics ablations across 1,024 CRN replicates per case (including isolated one-change-at-a-time variants)
    if (mode == "all" || mode == "ablation") {
        ofstream f(outdir + "/ablation.json");
        f << setprecision(17);
        f << "{\"variants\":[";
        write_summary_ablation(f, "orig_cell_center", 0.0, 1024, true);
        write_summary_ablation(f, "unclamped_exp", 0.0, 1024, false);
        write_summary_ablation(f, "shield_exp", 1.0, 1024, false);
        write_summary_ablation(f, "shield_exp", 5.0, 1024, false);
        write_summary_ablation(f, "shield_exp", 10.0, 1024, false);
        write_summary_ablation(f, "shield_exp", 20.0, 1024, false);
        write_summary_ablation(f, "arrhenius", 0.0, 1024, false);
        write_summary_ablation(f, "arrhenius", 5.0, 1024, false);
        write_summary_ablation(f, "const_flux", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_insul", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_cond", 0.0, 1024, false);
        write_summary_ablation(f, "orig_left_face", 0.0, 1024, false);
        write_summary_ablation(f, "const_f0_only_left", 0.0, 1024, false);
        write_summary_ablation(f, "bulk_B1p1_only_left", 0.0, 1024, false);
        write_summary_ablation(f, "const_f0_bulk_B1p1_left", 0.0, 1024, false);
        write_summary_ablation(f, "unclamped_only_left", 0.0, 1024, false);
        write_summary_ablation(f, "const_f0_only_unclamped_cc", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_insul_unrescaled_f0B1p1", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_cond_unrescaled_f0B1p1", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_insul_self_f0", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_cond_self_f0", 0.0, 1024, false);
        f << "]}\n";
    }
    if (mode == "ablation_r2") {
        ofstream f(outdir + "/ablation_r2.json");
        f << setprecision(17);
        f << "{\"variants\":[";
        write_summary_ablation(f, "hartmann_insul_unrescaled_f0B1p1", 0.0, 1024, true);
        write_summary_ablation(f, "hartmann_cond_unrescaled_f0B1p1", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_insul_self_f0", 0.0, 1024, false);
        write_summary_ablation(f, "hartmann_cond_self_f0", 0.0, 1024, false);
        f << "]}\n";
    }

    // 4. Negative-temperature pathology witness (Theorem 1d) & uniform-heat dry-out scan (Theorem 2c)
    if (mode == "all" || mode == "witness") {
        ofstream f(outdir + "/witnesses.json");
        f << setprecision(17);
        // Negative T witness: load=0, T_in=0, h=1, E=0, B=1.0, d=0.8
        int N = 96; double dt = 0.001, dx = 1.0 / N, B = 1.0, d = 0.8;
        D h(N, 1.0), E(N, 0.0), ff(N + 1), q(N + 1);
        double minT_neg = 0.0;
        for (int t = 0; t < 2000; t++) {
            ff[0] = d / (1.0 + B * B); q[0] = 0.0;
            for (int i = 0; i < N; i++) { ff[i + 1] = flux_orig(h[i], B, d); q[i + 1] = ff[i + 1] * E[i] / h[i]; }
            for (int i = 0; i < N; i++) {
                double T = E[i] / h[i];
                double ev = evap_orig(h[i], T);
                h[i] += dt * ((ff[i] - ff[i + 1]) / dx - ev);
                E[i] += dt * ((q[i] - q[i + 1]) / dx - 0.55 * T - (2.0 + T) * ev);
                minT_neg = min(minT_neg, E[i] / h[i]);
            }
        }
        // Uniform-heat unclamped dry-out threshold verification vs Theorem 2c
        f << "{\"neg_T_witness\":{\"load\":0.0,\"T_in\":0.0,\"B\":1.0,\"d\":0.8,\"steps\":2000,\"minT\":" << minT_neg
          << ",\"final_T_out\":" << (E[N - 1] / h[N - 1]) << "},\"dryout_scan\":[";
        vector<pair<double,double>> bds = {{0.5,0.9},{1.0,0.9},{1.5,0.9},{2.0,0.7},{2.1,0.7}};
        for (size_t idx = 0; idx < bds.size(); idx++) {
            double Bb = bds[idx].first, dd = bds[idx].second;
            double f_in = dd / (1.0 + Bb * Bb);
            // Analytic prediction: ev(T_eq) = f_in => T_eq = 1 + ln(f_in/0.005)/5, Q_dry = 0.55*T_eq + 2.0*f_in
            double T_dry_th = 1.0 + log(f_in / 0.005) / 5.0;
            double Q_dry_th = 0.55 * T_dry_th + 2.0 * f_in;
            // Bisect numerical Q_dry with steady uniform heating Q on N=192
            auto hits_dry = [&](double Qval) {
                int M = 192; double dxx = 1.0 / M, dtt = 0.001;
                D hh(M, 1.0), EE(M, 0.2), fl(M + 1), qq(M + 1);
                for (int t = 0; t < 25000; t++) {
                    fl[0] = f_in; qq[0] = 0.2 * f_in;
                    for (int i = 0; i < M; i++) { fl[i + 1] = flux_orig(hh[i], Bb, dd); qq[i + 1] = fl[i + 1] * EE[i] / hh[i]; }
                    for (int i = 0; i < M; i++) {
                        double hs = hh[i] + dtt * (fl[i] - fl[i + 1]) / dxx;
                        double Es = EE[i] + dtt * (qq[i] - qq[i + 1]) / dxx;
                        if (hs <= 1e-4) return true;
                        double Tn = solve_implicit_T(hs, Es / hs, Qval, dtt, 0.0, false);
                        double dummy; double ev = evap_unclamped_exp(Tn, dummy);
                        double hn = hs - dtt * ev;
                        if (hn <= 1e-4) return true;
                        hh[i] = hn; EE[i] = hn * Tn;
                    }
                }
                return hh[M - 1] <= 1e-3;
            };
            double lo = 0.5 * Q_dry_th, hi = 1.5 * Q_dry_th;
            for (int it = 0; it < 20; it++) {
                double mid = 0.5 * (lo + hi);
                if (hits_dry(mid)) hi = mid; else lo = mid;
            }
            if (idx > 0) f << ",";
            f << "{\"B\":" << Bb << ",\"d\":" << dd << ",\"f0\":" << f_in
              << ",\"T_dry_theory\":" << T_dry_th << ",\"Q_dry_theory\":" << Q_dry_th
              << ",\"Q_dry_num_lo\":" << lo << ",\"Q_dry_num_hi\":" << hi << "}";
        }
        f << "]}\n";
    }

    return 0;
}
