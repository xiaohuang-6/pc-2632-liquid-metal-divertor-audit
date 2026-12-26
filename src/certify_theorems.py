#!/usr/bin/env python3
"""Portable SymPy + 80-dps python-flint (Arb) / mpmath certification for PC-2632 Theorems 1-4."""
import json
import math
import pathlib
import sys

import flint
from flint import arb
import mpmath as mp
import numpy as np
from scipy.integrate import solve_bvp
import sympy as sp

flint.ctx.dps = 80
mp.mp.dps = 80


def certify():
    out = {"precision_dps": 80}

    # --- THEOREM 1: Convex flux, Phi_B antiderivative, dry-out length, discrete lower bound ---
    h, B, d, alpha, x = sp.symbols("h B d alpha x", positive=True)
    f = d * h**2 / (h + B**2)
    fp = sp.simplify(sp.diff(f, h))
    fpp = sp.simplify(sp.diff(f, h, 2))
    assert sp.simplify(fp - d * h * (h + 2 * B**2) / (h + B**2) ** 2) == 0
    assert sp.simplify(fpp - 2 * d * B**4 / (h + B**2) ** 3) == 0
    cu_ratio = sp.simplify(fp / (f / h))
    assert sp.simplify(cu_ratio - (1 + B**2 / (h + B**2))) == 0

    Phi = sp.log(h + B**2) - B**2 / (h + B**2)
    dPhi = sp.simplify(sp.diff(Phi, h))
    assert sp.simplify(dPhi - fp / (d * h)) == 0
    xdry_sym = sp.simplify((d / alpha) * (Phi.subs(h, 1) - Phi.subs(h, 0)))
    xdry_expected = (d / alpha) * (sp.log(1 + 1 / B**2) + 1 / (1 + B**2))
    assert sp.simplify(xdry_sym - xdry_expected) == 0

    def arb_Phi(hv, Bv):
        b2 = Bv * Bv
        return (hv + b2).log() - b2 / (hv + b2)

    def arb_xdry(Bv, dv, al=arb("0.1")):
        b2 = Bv * Bv
        return (dv / al) * ((1 + 1 / b2).log() + 1 / (1 + b2))

    def arb_hsat(xv, Bv, dv, al=arb("0.1")):
        target = arb_Phi(arb(1), Bv) - (al / dv) * xv
        assert target > arb_Phi(arb(0), Bv)
        lo, hi = arb(0), arb(1)
        for _ in range(300):
            mid = (lo + hi) / 2
            if arb_Phi(mid, Bv) < target:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    def arb_hsat_disc(N, Bv, dv, al=arb("0.1")):
        dxv = arb(1) / N
        fprev = dv / (1 + Bv * Bv)
        hv = arb(1)
        for _ in range(N):
            lo, hi = arb(0), hv
            for _ in range(280):
                mid = (lo + hi) / 2
                val = dv * mid * mid / (mid + Bv * Bv) + al * dxv * mid
                if val < fprev:
                    lo = mid
                else:
                    hi = mid
            hv = (lo + hi) / 2
            fprev = dv * hv * hv / (hv + Bv * Bv)
        return hv

    xdry_worst = arb_xdry(arb("2.1"), arb("0.7"))
    hsat_worst = arb_hsat(arb(1), arb("2.1"), arb("0.7"))
    hd_worst = arb_hsat_disc(96, arb("2.1"), arb("0.7"))
    assert hd_worst > hsat_worst
    xdry_minB = arb_xdry(arb("0.1"), arb("0.7"))
    hsat_minB = arb_hsat(arb(1), arb("0.1"), arb("0.7"))
    lam_max = arb("1.1") * arb("0.001") * arb(96) + arb("0.1") * arb("0.001")
    assert lam_max < arb(1)

    out["theorem1"] = {
        "flux_identities_sympy": "EXACT",
        "Phi_B_antiderivative_sympy": "EXACT",
        "xdry_worst_B2p1_d0p7": xdry_worst.str(30),
        "hsat1_cont_worst_B2p1_d0p7": hsat_worst.str(30),
        "hsat1_disc96_worst_B2p1_d0p7": hd_worst.str(30),
        "disc_minus_cont_worst": (hd_worst - hsat_worst).str(20),
        "xdry_B0p1_d0p7": xdry_minB.str(30),
        "hsat1_cont_B0p1_d0p7": hsat_minB.str(30),
        "max_discrete_cfl_plus_evap": lam_max.str(20),
        "evap_at_T0": (arb("0.005") * arb(-5).exp()).str(20),
    }

    # --- THEOREM 2: Lambert-W equilibrium, clamp slope jump, vapor shielding Arrhenius asymptotics ---
    kappa = mp.mpf("0.55")
    L = mp.mpf("2")
    c0 = mp.mpf("0.005")
    beta = mp.mpf("5")
    al = mp.mpf("0.1")

    def T_eq_lambert(Q):
        z = (beta * L * c0 / kappa) * mp.exp(beta * (Q / kappa - 1))
        return Q / kappa - mp.lambertw(z) / beta

    lambert_checks = []
    for Qv in ["0.2", "0.5", "0.85", "1.0", "1.0795"]:
        Q = mp.mpf(Qv)
        Te = T_eq_lambert(Q)
        res = kappa * Te + L * c0 * mp.exp(beta * (Te - 1)) - Q
        assert abs(res) < mp.mpf("1e-75")
        lambert_checks.append({"Q": Qv, "T_eq": mp.nstr(Te, 25), "abs_res": mp.nstr(abs(res), 6)})

    T_clamp_1 = 1 + mp.log(al / c0) / beta
    Q_clamp_1 = kappa * T_clamp_1 + L * al
    slope_below = 1 / (kappa + beta * L * al)
    slope_above = 1 / kappa
    slope_jump = slope_above / slope_below
    assert abs(slope_jump - mp.mpf(31) / mp.mpf(11)) < mp.mpf("1e-78")

    # Vapor shielding fixed point:
    # (a) Unclamped exponential evap E(T) = c0 * exp(beta*(T-1)) (strictly increasing, unbounded on R):
    #     (kappa*T + L*E)*(1 + gamma_s*E) = Q0  =>  T*(Q0) = 1 + ln(Q0/(L*gamma_s*c0^2))/(2*beta) + o(1)
    gamma_s = mp.mpf("5")
    shield_exp_asym = []
    for Q0_exp in [1, 2, 4, 8, 16]:
        Q0 = mp.mpf(10) ** Q0_exp
        lo, hi = mp.mpf("0.0"), mp.mpf("30.0")
        for _ in range(320):
            mid = (lo + hi) / 2
            e = c0 * mp.exp(beta * (mid - 1))
            if (kappa * mid + L * e) * (1 + gamma_s * e) < Q0:
                lo = mid
            else:
                hi = mid
        Ts = (lo + hi) / 2
        e_s = c0 * mp.exp(beta * (Ts - 1))
        T_asym = 1 + mp.log(Q0 / (L * gamma_s * c0**2)) / (2 * beta)
        shield_exp_asym.append({
            "Q0": f"1e{Q0_exp}",
            "T_star": mp.nstr(Ts, 20),
            "T_asym": mp.nstr(T_asym, 20),
            "T_star_minus_T_asym": mp.nstr(Ts - T_asym, 10),
            "ratio_T_star_over_T_asym": mp.nstr(Ts / T_asym, 12),
            "evap_star": mp.nstr(e_s, 12),
            "shield_factor_Q0_over_Qnet": mp.nstr(1 + gamma_s * e_s, 12),
        })

    # (b) Hertz-Knudsen Arrhenius E(T) = A * T^(-1/2) * exp(-Bv/T), monotone ONLY on (0, 2*Bv)
    Bv = mp.mpf("5.5")
    A_arr = c0 * mp.exp(Bv)
    def ev_arr(T):
        return A_arr * mp.exp(-Bv / T) / mp.sqrt(T)
    T_peak_arr = 2 * Bv
    e_peak_arr = ev_arr(T_peak_arr)
    Q0_monotone_max = (kappa * T_peak_arr + L * e_peak_arr) * (1 + gamma_s * e_peak_arr)
    shield_arr_points = []
    for Q0_val in ["1", "2", "5", "10"]:
        Q0 = mp.mpf(Q0_val)
        assert Q0 < Q0_monotone_max
        lo, hi = mp.mpf("0.01"), T_peak_arr
        for _ in range(300):
            mid = (lo + hi) / 2
            e = ev_arr(mid)
            if (kappa * mid + L * e) * (1 + gamma_s * e) < Q0:
                lo = mid
            else:
                hi = mid
        Ts = (lo + hi) / 2
        e_s = ev_arr(Ts)
        shield_arr_points.append({
            "Q0": Q0_val,
            "T_star": mp.nstr(Ts, 20),
            "evap_star": mp.nstr(e_s, 12),
            "shield_factor": mp.nstr(1 + gamma_s * e_s, 12),
        })

    f0_w = mp.mpf("0.7") / (1 + mp.mpf("2.1") ** 2)
    T_dry_w = 1 + mp.log(f0_w / c0) / beta
    Q_dry_w = kappa * T_dry_w + L * f0_w

    out["theorem2"] = {
        "lambert_checks": lambert_checks,
        "T_clamp_h1": mp.nstr(T_clamp_1, 30),
        "Q_clamp_h1": mp.nstr(Q_clamp_1, 30),
        "slope_below_h1": mp.nstr(slope_below, 25),
        "slope_above_h1": mp.nstr(slope_above, 25),
        "slope_jump_exact_ratio": "31/11",
        "slope_jump_float": mp.nstr(slope_jump, 25),
        "unclamped_Qdry_eq_lower_bound_B2p1_d0p7": mp.nstr(Q_dry_w, 25),
        "unclamped_Tdry_eq_B2p1_d0p7": mp.nstr(T_dry_w, 25),
        "shield_exp_gamma5_asym": shield_exp_asym,
        "arrhenius_Bv5p5_monotone_limit_T": mp.nstr(T_peak_arr, 12),
        "arrhenius_Bv5p5_monotone_limit_Q0_gamma5": mp.nstr(Q0_monotone_max, 12),
        "shield_arrhenius_gamma5_points": shield_arr_points,
    }

    # --- THEOREM 3: Exact open-channel Hartmann MHD velocity profile & wall conductance dichotomy ---
    y, hh, mu, sig, Bs, f0s, cw, Ha = sp.symbols("y h mu sigma B f0 cw Ha", positive=True)
    G = sp.tanh(Ha) / Ha
    ubar = (f0s * hh**2 / mu) * (1 + cw) * (1 - G) / (Ha**2 * (cw + G))
    Ez = -ubar * Bs / (1 + cw)
    Uinf = f0s / (sig * Bs**2) + ubar / (1 + cw)
    uy = Uinf * (1 - sp.cosh(Ha * (1 - y / hh)) / sp.cosh(Ha))
    ode_lhs = mu * sp.diff(uy, y, 2) - (mu * Ha**2 / hh**2) * uy
    ode_rhs = -f0s - (mu * Ha**2 / hh**2) * (ubar / (1 + cw))
    rep = {sig: mu * Ha**2 / (Bs**2 * hh**2)}
    assert sp.simplify((ode_lhs - ode_rhs).subs(rep)) == 0
    assert sp.simplify(uy.subs(y, 0)) == 0
    assert sp.simplify(sp.diff(uy, y).subs(y, hh)) == 0
    u_mean_int = sp.simplify(sp.integrate(uy, (y, 0, hh)) / hh)
    assert sp.simplify((u_mean_int - ubar).subs(rep)) == 0
    I_tot = sp.simplify(sig * hh * (Ez + u_mean_int * Bs) + cw * sig * hh * Ez)
    assert sp.simplify(I_tot.subs(rep)) == 0

    f_ratio = 3 * (1 + cw) * (1 - G) / (Ha**2 * (cw + G))
    ser = sp.series(f_ratio, Ha, 0, 5).removeO().simplify()
    c2 = sp.factor(sp.expand(ser).coeff(Ha, 2))
    assert sp.simplify(c2 - (-(6 * cw + 1) / (15 * (cw + 1)))) == 0
    # Verify exact identity f_ratio(cw=0) / f_ratio(cw=inf) == 1/G(Ha) == Ha/tanh(Ha)
    assert sp.simplify(f_ratio.subs(cw, 0) / (3 * (1 - G) / Ha**2) - 1 / G) == 0

    # Verify exact h -> 0 behavior when Ha = kap * h is proportional to h (ANY finite B > 0, ANY cw >= 0 incl. oo):
    kap = sp.symbols("kappa", positive=True)
    f_cond_h = (f0s / (sig * Bs**2)) * hh * (1 - sp.tanh(kap * hh) / (kap * hh))
    assert sp.simplify(sp.diff(f_cond_h, hh) - (f0s / (sig * Bs**2)) * sp.tanh(kap * hh) ** 2) == 0
    assert sp.simplify(sp.limit(f_cond_h / hh**3, hh, 0) - f0s * kap**2 / (3 * sig * Bs**2)) == 0
    assert sp.simplify((f0s * kap**2 / (3 * sig * Bs**2)).subs(kap, Bs * sp.sqrt(sig / mu)) - f0s / (3 * mu)) == 0
    f_ins_h = (f0s / (sig * Bs**2)) * hh * (kap * hh / sp.tanh(kap * hh) - 1)
    assert sp.simplify(sp.limit(f_ins_h / hh**3, hh, 0) - f0s * kap**2 / (3 * sig * Bs**2)) == 0

    # Exact finite dry-out distances for conducting (cw=oo) and insulating (cw=0) Hartmann films with Ha(h) = Ha0 * (h/h0):
    # Normalized by L_cond = f0 / (alpha * sigma * B^2):
    #   x_dry_cond / L_cond = int_0^{Ha0} tanh(u)^2 / u du  (finite for ALL finite Ha0 > 0; ~ ln(Ha0) + C as Ha0 -> oo)
    #   x_dry_ins  / L_cond = int_0^{Ha0} [2*u*coth(u) - u^2/sinh(u)^2 - 1] / u du  (~ 2*Ha0 - ln(Ha0) as Ha0 -> oo)
    # Sanity-check insulating derivative symbolically:
    d_ins = sp.simplify(sp.diff(hh * (kap * hh / sp.tanh(kap * hh) - 1), hh))
    u_sym = sp.symbols("u", positive=True)
    assert sp.simplify(d_ins.subs(kap * hh, u_sym) - (2 * u_sym / sp.tanh(u_sym) - u_sym**2 / sp.sinh(u_sym) ** 2 - 1)) == 0

    def _ins_integrand(u):
        if u < mp.mpf("1e-5"):
            return u - (2 / mp.mpf(15)) * u**3
        return (2 * u / mp.tanh(u) - (u / mp.sinh(u)) ** 2 - 1) / u

    def _cond_integrand(u):
        if u < mp.mpf("1e-5"):
            return u - (2 / mp.mpf(3)) * u**3
        return (mp.tanh(u) ** 2) / u

    xdry_hartmann_table = []
    for ha0_v in [1, 5, 10, 40, 100]:
        ha0_m = mp.mpf(ha0_v)
        xc = mp.quad(_cond_integrand, [0, min(ha0_m, mp.mpf(2)), ha0_m]) if ha0_m > 2 else mp.quad(_cond_integrand, [0, ha0_m])
        xi = mp.quad(_ins_integrand, [0, min(ha0_m, mp.mpf(2)), ha0_m]) if ha0_m > 2 else mp.quad(_ins_integrand, [0, ha0_m])
        assert mp.isfinite(xc) and mp.isfinite(xi) and xi > xc > 0
        xdry_hartmann_table.append({
            "Ha0": ha0_v,
            "xdry_cond_over_Lcond": mp.nstr(xc, 12),
            "xdry_insul_over_Lcond": mp.nstr(xi, 12),
            "xdry_cond_over_Lpois": mp.nstr(xc / (ha0_m**2 / 2), 12),
        })

    def arb_f_ratio(Hav, cwv):
        if Hav == 0:
            return arb(1)
        Gv = Hav.tanh() / Hav
        return 3 * (1 + cwv) * (1 - Gv) / (Hav * Hav * (cwv + Gv))

    hartmann_table = []
    for hv in [0.1, 1.0, 5.0, 10.0, 40.0, 100.0, 130.0]:
        Hav = arb(str(hv))
        r0 = arb_f_ratio(Hav, arb(0))
        r1 = arb_f_ratio(Hav, arb(1))
        rinf = 3 * (1 - Hav.tanh() / Hav) / (Hav * Hav)
        coth_id = Hav / Hav.tanh()
        assert abs(r0 / rinf - coth_id) < arb("1e-70")
        hartmann_table.append({
            "Ha": hv,
            "f_ratio_cw0": r0.str(14),
            "f_ratio_cw1": r1.str(14),
            "f_ratio_cwinf": rinf.str(14),
            "ratio_cw0_over_cwinf": (r0 / rinf).str(14),
            "Ha_coth_Ha": coth_id.str(14),
        })

    rho_g = mp.mpf("6360")
    gamma_g = mp.mpf("0.533")
    nu_g = mp.mpf("2.98e-7")
    mu_g = rho_g * nu_g
    sigma_g = mp.mpf("3.1e6")
    l_in = mp.mpf("0.002")
    Ha_at_0p5 = mp.mpf("0.5") * l_in * mp.sqrt(sigma_g / mu_g)
    Ha_at_1p61 = mp.mpf("1.61") * l_in * mp.sqrt(sigma_g / mu_g)
    N_zero_mifilm = (mp.mpf("0.101") / mp.mpf("0.203")) ** 4
    N_zero_cond = mp.mpf("0.0109") / mp.mpf("0.0386")

    out["theorem3"] = {
        "ode_bc_mean_circuit_sympy": "EXACT",
        "ha_to_0_ha2_coeff": str(c2),
        "ha_table": hartmann_table,
        "gainsn_mu_Pa_s": mp.nstr(mu_g, 10),
        "gainsn_Ha_per_T_2mm": mp.nstr(l_in * mp.sqrt(sigma_g / mu_g), 10),
        "gainsn_Ha_at_0p5T_2mm": mp.nstr(Ha_at_0p5, 10),
        "gainsn_Ha_at_1p61T_2mm": mp.nstr(Ha_at_1p61, 10),
        "mifilm_delta_rel_zero_N": mp.nstr(N_zero_mifilm, 10),
        "cond_flat_delta_rel_zero_N": mp.nstr(N_zero_cond, 10),
        "dryout_finite_dist": {
            "poiseuille_h3": True,
            "insulating_hartmann_exact_Ha_prop_h": True,
            "conducting_hartmann_exact_Ha_prop_h": True,
            "solve_cpp_h2_over_h_plus_B2": True,
            "fixed_large_Ha_approx_h_over_B2_only": False,
        },
        "exact_small_h_asymptotic_all_cw": "f0 * h^3 / (3 * mu)",
        "exact_xdry_hartmann_table": xdry_hartmann_table,
    }

    # --- THEOREM 4: Rayleigh-Taylor, Kelvin-Helmholtz, Marangoni & Cassie-Baxter ---
    j01 = mp.besseljzero(0, 1)
    j11 = mp.besseljzero(1, 1)
    g_std = mp.mpf("9.80665")

    def geff_crit(Rp, rho=rho_g, gam=gamma_g, root=j11):
        k1 = root / Rp
        return gam * k1**2 / rho

    geff_olmat_30um_j01 = geff_crit(mp.mpf("15e-6"), root=j01)
    geff_olmat_30um_j11 = geff_crit(mp.mpf("15e-6"), root=j11)
    geff_mifilm_500um = geff_crit(mp.mpf("250e-6"), root=j11)
    geff_slot_10mm = gamma_g * (mp.pi / mp.mpf("0.01")) ** 2 / rho_g

    h0, gamT, rhog, gacc = sp.symbols("h0 gamma_T rho g", positive=True)
    T0 = sp.symbols("T0")
    Tx = sp.Function("T")(x)
    h_ma = sp.sqrt(h0**2 - 3 * gamT / (rhog * gacc) * (Tx - T0))
    ma_res = sp.simplify(-(h_ma**2 / 2) * gamT * sp.diff(Tx, x) - (h_ma**3 / 3) * rhog * gacc * sp.diff(h_ma, x))
    assert ma_res == 0

    th1 = mp.radians(mp.mpf("141.5"))
    cb_low = mp.degrees(mp.acos(mp.mpf("0.08") * mp.cos(th1) + mp.mpf("0.92")))
    cb_high = mp.degrees(mp.acos(mp.mpf("0.34") * mp.cos(th1) + mp.mpf("0.66")))
    Pc_written = gamma_g * mp.mpf("0.2") * mp.cos(th1) / (mp.mpf("0.8") * mp.mpf("75e-6"))
    l_cap_g = mp.sqrt(gamma_g / (rho_g * g_std))

    bvp_results = []
    for Bo_eff in [0.0, 1.0, 10.0]:
        sol_prev = None
        last_good = None
        xs = np.linspace(0, 5.0, 201)
        for Ma_s in [0.1, 0.3, 0.6, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 8.0, 10.0]:
            def ode_fn(xv, yv):
                hv = np.maximum(yv[0], 1e-4)
                Tp = -2.0 * xv * np.exp(-xv * xv)
                return np.vstack([yv[1], yv[2], Bo_eff * yv[1] + Ma_s * Tp / hv])

            def bc_fn(ya, yb):
                return np.array([ya[1], yb[0] - 1.0, yb[1]])

            y0 = np.vstack([np.ones_like(xs), np.zeros_like(xs), np.zeros_like(xs)]) if sol_prev is None else sol_prev.sol(xs)
            sol = solve_bvp(ode_fn, bc_fn, xs, y0, tol=1e-7, max_nodes=5000)
            if sol.success and np.min(sol.y[0]) > 0.05:
                sol_prev = sol
                last_good = (Ma_s, float(sol.y[0, 0]), float(np.min(sol.y[0])))
            else:
                break
        if last_good is not None:
            bvp_results.append({"Bo_eff": Bo_eff, "max_Ma_star_solved": last_good[0], "h_at_0": last_good[1], "h_min": last_good[2]})

    xs = np.linspace(0, 6.0, 241)
    y0 = np.vstack([np.ones_like(xs), np.zeros_like(xs), np.zeros_like(xs)])

    def ode_chk(xv, yv):
        hv = np.maximum(yv[0], 1e-4)
        return np.vstack([yv[1], yv[2], 100.0 * yv[1] + 30.0 * (-2.0 * xv * np.exp(-xv * xv)) / hv])

    def bc_chk(ya, yb):
        return np.array([ya[1], yb[0] - 1.0, yb[1]])

    sol_hyd = solve_bvp(ode_chk, bc_chk, xs, y0, tol=1e-8, max_nodes=8000)
    assert sol_hyd.success
    h0_bvp_bo100 = float(sol_hyd.y[0, 0])
    h0_hyd_exact = math.sqrt(1.0 - 2.0 * 30.0 / 100.0)

    out["theorem4"] = {
        "bessel_j01": mp.nstr(j01, 25),
        "bessel_j11": mp.nstr(j11, 25),
        "gainsn_capillary_length_mm": mp.nstr(l_cap_g * 1000, 12),
        "gainsn_geff_crit_olmat_Rp15um_j01_ms2": mp.nstr(geff_olmat_30um_j01, 10),
        "gainsn_geff_crit_olmat_Rp15um_j11_ms2": mp.nstr(geff_olmat_30um_j11, 10),
        "gainsn_geff_crit_mifilm_R250um_j11_ms2": mp.nstr(geff_mifilm_500um, 10),
        "gainsn_geff_crit_slot_10mm_ms2": mp.nstr(geff_slot_10mm, 10),
        "marangoni_hydrostatic_ode_sympy": "EXACT",
        "marangoni_bvp_bo100_ma30_h0": h0_bvp_bo100,
        "marangoni_hydrostatic_exact_h0": h0_hyd_exact,
        "marangoni_bvp_vs_hydrostatic_diff": abs(h0_bvp_bo100 - h0_hyd_exact),
        "marangoni_bvp_scan": bvp_results,
        "mifilm_cassie_baxter_fs0p08_deg": mp.nstr(cb_low, 10),
        "mifilm_cassie_baxter_fs0p34_deg": mp.nstr(cb_high, 10),
        "mifilm_eq1_written_Pc_Pa_sign_bug": mp.nstr(Pc_written, 10),
    }
    return out


if __name__ == "__main__":
    res = certify()
    if len(sys.argv) > 1:
        pathlib.Path(sys.argv[1]).write_text(json.dumps(res, indent=2) + "\n")
    else:
        print(json.dumps(res, indent=2))
