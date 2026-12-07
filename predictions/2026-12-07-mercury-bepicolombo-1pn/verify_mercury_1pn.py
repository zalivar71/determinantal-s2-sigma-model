#!/usr/bin/env python3
"""
Standalone zero-assert verification & 4th-order Yoshida symplectic geodesic suite
for the effective unimodular metric Mercury 1PN test (Park et al. 2017 Table 3),
separate 1.5PN solar Lense-Thirring estimate (BepiColombo MORE context, Schettino et al. 2018),
numerical unit-determinant checks at selected sample points, and exported 2D FEM
external-field quadrupole Q_2 = (3/2)(a_Milne / r_M) q_2 benchmarks against Cassini
(Hees et al. 2014; Park et al. 2026).

Scope & Explicit Coverage Boundaries:
  - What this pure-stdlib script DOES verify directly:
      1. Numerical evaluation of V''_stat(v) > 0 vs central finite differences at selected
         sample points (including alpha = 0.003095, v = 1).
      2. Numerical 4x4 unit-determinant checks det(g) = -1 at selected sample points for
         Cartesian Kerr-Schild metrics and for the exterior rotating chart
         (t, xi = r^3/3 + a_*^2 r u^2, u = -cos theta, phi) on r > r_+, u in (-1, 1).
      3. Fourth-order Yoshida symplectic geodesic integration of gravitoelectric (1PN) perihelion
         advances at prescribed PPN parameters (gamma_PPN = beta_PPN = 1 vs beta_PPN in {0, 2}
         test metrics at fixed gamma_PPN = 1, plus Nordstrom) on two prescribed Mercury (a, e)
         reference pairs, alongside analytic 1PN evaluations for Mercury, Venus, Earth, and
         1566 Icarus, and separate analytic 1.5PN solar Lense-Thirring and solar J_2 evaluations
         matching the row separation of Park et al. (2017, Table 3).
      4. Suppression ratio q_2(mu_2)/q_2(mu_inf) = 20.8438 and physical conversion
         Q_2 = (3/2)(a_Milne / r_M) q_2 of exported 2D axisymmetric FEM (256x96, 384x128) and
         Green-integral quadrupole values across six tested functions mu(s) against Hees et al.
         (2014) and Park et al. (2026).
      5. Zero-assert AST audit, zero at-sign & internal-nickname hygiene, SHA-256 manifest,
         and 6 active tamper-detection probes invoking validate_directory on mutated copies.
  - What this script does NOT verify:
      * It does NOT symbolically prove determinant or curvature identities across all parameters,
        nor derive the effective Einstein-Hilbert term kappa_R R(g_tilde) or PPN/spin couplings
        from a microscopic S^2 path integral.
      * It does NOT test vector-ghost sectors, fit galaxy rotation curves, or re-run the 2D
        nonlinear finite-element PDE solver and N-body ephemeris covariance fits.

Runs identically under:
    PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_mercury_1pn.py --self-test-tamper
Pure Python stdlib only. Zero `assert` statements (`0` ast.Assert).
"""
import ast
import hashlib
import json
import math
import os
import shutil
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
CAPSULE_MD = "FROZEN_PREDICTION_MERCURY_1PN_BEPICOLOMBO_2026_12_07.md"
CERT_JSON = "mercury_prediction_certificate.json"
FIG_PNG = "MERCURY_1PN_BEPICOLOMBO_CASSINI_Q2_FIG1.png"
SHA_FILE = "SHA256SUMS_MERCURY.txt"

# Fundamental & astronomical constants
C_LIGHT = 299792458.0                  # m / s (exact)
GM_SUN_TDB = 1.32712440042e20          # m^3 / s^2 (TDB solar mass parameter, JPL DE430/DE440)
AU_M = 149597870700.0                  # m (exact IAU 2012)
R_SUN_M = 6.957e8                      # m
S_SUN_ANG_MOM = 1.92e41                # kg m^2 / s (helioseismic solar spin angular momentum)
G_NEWTON = 6.67430e-11                 # m^3 kg^-1 s^-2
J2_SUN = 2.25e-7                       # dimensionless solar quadrupole moment
INCL_MERC_SOLAR_EQ_DEG = 3.38          # deg (Mercury orbit inclination to solar equator)
JULIAN_CENTURY_S = 36525.0 * 86400.0   # s
RAD_TO_ARCSEC = (180.0 / math.pi) * 3600.0

# Exact quadrupole normalization matching Hees et al. (2014) & Park et al. (2026) Eq. (6):
# The dimensionless inner potential expansion uses u = -(1/2) q_2 r^2 P_2(cos theta) in units of (a_Milne / r_M),
# whereas Cassini literature defines delta_Phi = -(1/2) Q_2 (z^2 - r^2/3) = -(1/3) Q_2 r^2 P_2.
# Equating coefficients of r^2 P_2 gives Q_2 = (3/2) * (a_Milne / r_M) * q_2.
A_MILNE_M_S2 = 1.0966475984338551e-10
R_MON_M = math.sqrt(GM_SUN_TDB / A_MILNE_M_S2)
Q2_SCALE_S_M2 = 1.5 * (A_MILNE_M_S2 / R_MON_M)  # 1.4953267e-25 s^-2


def fail(msg: str) -> None:
    raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def det4x4(m: list) -> float:
    """Exact 4x4 determinant via Laplace expansion (pure stdlib)."""
    def det3(a):
        return (
            a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
        )
    total = 0.0
    for c in range(4):
        minor = [[m[r][cc] for cc in range(4) if cc != c] for r in range(1, 4)]
        sign = 1.0 if (c % 2 == 0) else -1.0
        total += sign * m[0][c] * det3(minor)
    return total


def verify_kerr_unimodular_sample_points() -> dict:
    """
    Numerically verify 4x4 determinant det(g) = -1 at selected sample points for:
      (a) Cartesian Kerr-Schild metric g_ab = eta_ab + 2 H k_a k_b with eta^{ab} k_a k_b = 0;
      (b) Exterior rotating chart (t, xi = r^3/3 + a_*^2 r u^2, u = -cos theta, phi) for r > r_+.
    """
    eta = [[-1.0, 0.0, 0.0, 0.0],
           [0.0, 1.0, 0.0, 0.0],
           [0.0, 0.0, 1.0, 0.0],
           [0.0, 0.0, 0.0, 1.0]]
    max_ks_err = 0.0
    n_ks_pts = 0
    for H_val in (0.15, 0.85, 2.40):
        for nx, ny, nz in ((0.6, 0.8, 0.0), (1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0), (0.28, -0.96, 0.0)):
            k = [1.0, nx, ny, nz]
            g_ks = [[eta[i][j] + 2.0 * H_val * k[i] * k[j] for j in range(4)] for i in range(4)]
            err = abs(det4x4(g_ks) + 1.0)
            if err > max_ks_err:
                max_ks_err = err
            n_ks_pts += 1

    max_ext_err = 0.0
    n_ext_pts = 0
    M = 1.0
    for a_star in (0.0, 0.3, 0.7, 0.95):
        r_plus = M + math.sqrt(M * M - a_star * a_star)
        for r in (r_plus + 0.5, 4.0, 15.0):
            for u in (-0.75, -0.25, 0.40, 0.85):
                C = r * r + (a_star * a_star) * (u * u)
                d = r * r - 2.0 * M * r + a_star * a_star
                h = 1.0 - u * u
                g_tt = 2.0 * M * r / C - 1.0
                g_tp = -2.0 * M * r * a_star * h / C
                g_pp = h * (r * r + a_star * a_star + 2.0 * M * r * (a_star * a_star) * h / C)
                g_rr = C / d
                g_uu = C / h
                alpha_u = -2.0 * (a_star * a_star) * r * u
                g_xixi = g_rr / (C * C)
                g_xiu = g_rr * alpha_u / (C * C)
                g_uu_new = g_uu + g_rr * (alpha_u * alpha_u) / (C * C)
                g_uni = [
                    [g_tt,   0.0,    0.0,      g_tp],
                    [0.0,    g_xixi, g_xiu,    0.0],
                    [0.0,    g_xiu,  g_uu_new, 0.0],
                    [g_tp,   0.0,    0.0,      g_pp],
                ]
                err = abs(det4x4(g_uni) + 1.0)
                if err > max_ext_err:
                    max_ext_err = err
                n_ext_pts += 1

    if max_ks_err > 1e-14 or max_ext_err > 1e-13:
        fail(f"Sample-point unimodular determinant check failed: KS={max_ks_err}, ext={max_ext_err}")
    return {
        "kerr_schild_sample_points": n_ks_pts,
        "max_abs_det_KS_plus_1": max_ks_err,
        "exterior_chart_sample_points": n_ext_pts,
        "max_abs_det_exterior_chart_plus_1": max_ext_err,
    }


def v_of_y(y: float, alpha: float) -> float:
    fac = (1.0 + 2.0 * alpha * y) / (1.0 + 2.0 * alpha)
    return (fac * fac) * y


def y_of_v(v: float, alpha: float) -> float:
    lo, hi = 0.0, max(2.0, v * (1.0 + 2.0 * alpha) ** 2 + 2.0)
    while v_of_y(hi, alpha) < v:
        hi *= 2.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if v_of_y(mid, alpha) < v:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def V_prime_stat(v: float, alpha: float) -> float:
    y = y_of_v(v, alpha)
    return -(1.0 + 2.0 * alpha) / (1.0 + 2.0 * alpha * y)


def V_double_prime_stat(v: float, alpha: float) -> float:
    y = y_of_v(v, alpha)
    num = 2.0 * alpha * ((1.0 + 2.0 * alpha) ** 3)
    den = ((1.0 + 2.0 * alpha * y) ** 3) * (1.0 + 6.0 * alpha * y)
    return num / den


def symplectic_yoshida4_apsidal_shift(e: float, eps_gm_over_a_c2: float,
                                      gamma_ppn: float, beta_ppn: float,
                                      n_steps_per_rev: int = 5000) -> dict:
    """
    4th-order Yoshida composition of implicit-midpoint symplectic integrator
    on the isotropic 1PN test-particle Hamiltonian H(q, p) for given (gamma_PPN, beta_PPN).
    """
    eps = eps_gm_over_a_c2

    def grad_q(qx: float, qy: float, px: float, py: float):
        r2 = qx * qx + qy * qy
        r = math.sqrt(r2)
        p2 = px * px + py * py
        dH_dr = (1.0 / r2) + eps * ((0.5 + gamma_ppn) * p2 / r2 - 2.0 * (beta_ppn - 0.5) / (r2 * r))
        return dH_dr * (qx / r), dH_dr * (qy / r)

    def grad_p(qx: float, qy: float, px: float, py: float):
        r = math.hypot(qx, qy)
        p2 = px * px + py * py
        fac = 1.0 + eps * (-0.5 * p2 - 2.0 * (0.5 + gamma_ppn) / r)
        return fac * px, fac * py

    def H_val(qx: float, qy: float, px: float, py: float) -> float:
        r = math.hypot(qx, qy)
        p2 = px * px + py * py
        return 0.5 * p2 - 1.0 / r + eps * (-0.125 * p2 * p2 - (0.5 + gamma_ppn) * p2 / r + (beta_ppn - 0.5) / (r * r))

    def implicit_midpoint_step(qx, qy, px, py, dt):
        nqx, nqy, npx, npy = qx, qy, px, py
        for _ in range(7):
            mqx, mqy = 0.5 * (qx + nqx), 0.5 * (qy + nqy)
            mpx, mpy = 0.5 * (px + npx), 0.5 * (py + npy)
            dqx, dqy = grad_p(mqx, mqy, mpx, mpy)
            dpx, dpy = grad_q(mqx, mqy, mpx, mpy)
            nqx, nqy = qx + dt * dqx, qy + dt * dqy
            npx, npy = px - dt * dpx, py - dt * dpy
        return nqx, nqy, npx, npy

    cbrt2 = 2.0 ** (1.0 / 3.0)
    w1 = 1.0 / (2.0 - cbrt2)
    w0 = -cbrt2 / (2.0 - cbrt2)

    def yoshida4_step(qx, qy, px, py, dt):
        qx, qy, px, py = implicit_midpoint_step(qx, qy, px, py, w1 * dt)
        qx, qy, px, py = implicit_midpoint_step(qx, qy, px, py, w0 * dt)
        qx, qy, px, py = implicit_midpoint_step(qx, qy, px, py, w1 * dt)
        return qx, qy, px, py

    r_p = 1.0 - e
    v_p = math.sqrt((1.0 + e) / (1.0 - e))
    qx, qy, px, py = r_p, 0.0, 0.0, v_p
    H0 = H_val(qx, qy, px, py)
    max_dH = 0.0
    dt = (2.0 * math.pi) / n_steps_per_rev

    prev_vr = 0.0
    prev_state = (qx, qy, px, py)
    peri_angle = None
    for step in range(1, int(n_steps_per_rev * 1.12)):
        qx, qy, px, py = yoshida4_step(qx, qy, px, py, dt)
        dH = abs(H_val(qx, qy, px, py) - H0)
        if dH > max_dH:
            max_dH = dH
        dqx, dqy = grad_p(qx, qy, px, py)
        vr = (qx * dqx + qy * dqy) / math.hypot(qx, qy)
        if step > int(n_steps_per_rev * 0.85) and prev_vr < 0.0 and vr >= 0.0:
            lo_t, hi_t = 0.0, dt
            for _ in range(42):
                mid = 0.5 * (lo_t + hi_t)
                sqx, sqy, spx, spy = yoshida4_step(*prev_state, mid)
                sdqx, sdqy = grad_p(sqx, sqy, spx, spy)
                if (sqx * sdqx + sqy * sdqy) < 0.0:
                    lo_t = mid
                else:
                    hi_t = mid
            sqx, sqy, _, _ = yoshida4_step(*prev_state, 0.5 * (lo_t + hi_t))
            peri_angle = math.atan2(sqy, sqx)
            break
        prev_vr = vr
        prev_state = (qx, qy, px, py)

    if peri_angle is None:
        fail("Failed to bracket perihelion turning point in Yoshida-4 integrator")
    return {"dphi_per_rev_rad": peri_angle, "max_dH": max_dH}


def run_yoshida4_for_pair(a_au: float, ecc: float, gam: float, bet: float) -> dict:
    a_m = a_au * AU_M
    T_kep = 2.0 * math.pi * math.sqrt((a_m ** 3) / GM_SUN_TDB)
    eps_phys = GM_SUN_TDB / (a_m * C_LIGHT * C_LIGHT)
    revs_cy = JULIAN_CENTURY_S / T_kep
    r1 = symplectic_yoshida4_apsidal_shift(ecc, 1.0e-4, gam, bet)
    r2 = symplectic_yoshida4_apsidal_shift(ecc, 2.5e-5, gam, bet)
    slope_symp = (4.0 * (r2["dphi_per_rev_rad"] / 2.5e-5) - (r1["dphi_per_rev_rad"] / 1.0e-4)) / 3.0
    arcsec_symp = slope_symp * eps_phys * revs_cy * RAD_TO_ARCSEC
    upsilon = (2.0 + 2.0 * gam - bet) / 3.0
    arcsec_ana = (6.0 * math.pi * eps_phys / (1.0 - ecc * ecc)) * upsilon * revs_cy * RAD_TO_ARCSEC
    if abs(arcsec_symp - arcsec_ana) > 0.002:
        fail(f"Yoshida-4 vs analytic mismatch: {arcsec_symp} vs {arcsec_ana}")
    return {
        "a_AU": a_au,
        "e": ecc,
        "gamma_PPN": gam,
        "beta_PPN": bet,
        "yoshida4_symplectic_arcsec_per_cy": arcsec_symp,
        "analytic_1PN_arcsec_per_cy": arcsec_ana,
        "max_dH_symplectic": max(r1["max_dH"], r2["max_dH"]),
    }


def compute_all_benchmarks() -> dict:
    # 1. Stationary volume potential V''_stat(v) > 0 vs central finite differences at sample points
    dv = 1e-6
    vpp_samples = []
    for alpha_s, v_s in ((0.003095, 1.0), (0.003095, 0.6), (0.003095, 1.8), (0.01, 1.0)):
        vpp_ex = V_double_prime_stat(v_s, alpha_s)
        vpp_fd = (V_prime_stat(v_s + dv, alpha_s) - V_prime_stat(v_s - dv, alpha_s)) / (2.0 * dv)
        rel_err = abs(vpp_ex - vpp_fd) / abs(vpp_ex)
        if not (vpp_ex > 0.0 and rel_err < 1e-7):
            fail("V''_stat sample-point convexity check failed")
        vpp_samples.append({"alpha": alpha_s, "v": v_s, "V_double_prime": vpp_ex, "fd_rel_err": rel_err})

    # 2. Sample-point 4x4 unit-determinant checks
    det_checks = verify_kerr_unimodular_sample_points()

    # 3. Yoshida-4 symplectic 1PN orbital tests on BOTH prescribed J2000 (a, e) pairs + test metrics
    # Pair 1: NASA Mercury Fact Sheet (J2000) reference pair (a = 0.38709893 AU, e = 0.20563069)
    # Pair 2: JPL/Standish J2000 Table 1 (1800 AD-2050 AD fit: a = 0.38709927 AU, e = 0.20563593)
    branch_results = {
        "Pair1_NASA_FactSheet_J2000_gamma1_beta1": run_yoshida4_for_pair(0.38709893, 0.20563069, 1.0, 1.0),
        "Pair2_JPL_Table1_1800_2050_gamma1_beta1": run_yoshida4_for_pair(0.38709927, 0.20563593, 1.0, 1.0),
        "Test_Metric_Pair1_gamma1_beta2":          run_yoshida4_for_pair(0.38709893, 0.20563069, 1.0, 2.0),
        "Test_Metric_Pair1_gamma1_beta0":          run_yoshida4_for_pair(0.38709893, 0.20563069, 1.0, 0.0),
        "Nordstrom_Pair1_gammam1_betahalf":        run_yoshida4_for_pair(0.38709893, 0.20563069, -1.0, 0.5),
    }

    # Separate Park et al. (2017, AJ 153, 121) Table 3 terms
    a_j2000 = 0.38709893 * AU_M
    e_j2000 = 0.20563069
    T_j2000 = 2.0 * math.pi * math.sqrt((a_j2000 ** 3) / GM_SUN_TDB)
    revs_j2000 = JULIAN_CENTURY_S / T_j2000
    inc_m = math.radians(INCL_MERC_SOLAR_EQ_DEG)
    omega_dot_lt = -6.0 * G_NEWTON * S_SUN_ANG_MOM * math.cos(inc_m) / (
        (C_LIGHT ** 2) * (a_j2000 ** 3) * ((1.0 - e_j2000 * e_j2000) ** 1.5)
    ) * JULIAN_CENTURY_S * RAD_TO_ARCSEC
    Omega_dot_lt = +2.0 * G_NEWTON * S_SUN_ANG_MOM / (
        (C_LIGHT ** 2) * (a_j2000 ** 3) * ((1.0 - e_j2000 * e_j2000) ** 1.5)
    ) * JULIAN_CENTURY_S * RAD_TO_ARCSEC
    varpi_dot_lt = omega_dot_lt + Omega_dot_lt * math.cos(inc_m)

    p_j2000 = a_j2000 * (1.0 - e_j2000 * e_j2000)
    varpi_dot_j2 = 3.0 * math.pi * J2_SUN * ((R_SUN_M / p_j2000) ** 2) * (
        1.0 - 1.5 * (math.sin(inc_m) ** 2)
    ) * revs_j2000 * RAD_TO_ARCSEC

    other_bodies = {}
    for name, a_au, ecc, T_d, obs, sig in [
        ("Venus",  0.72333199, 0.00677323, 224.7008,  8.62, 0.05),
        ("Earth",  1.00000011, 0.01671022, 365.25636, 3.84, 0.05),
        ("Icarus", 1.07794000, 0.82685000, 408.7700, 10.05, 0.08),
    ]:
        a_m = a_au * AU_M
        eps_p = GM_SUN_TDB / (a_m * C_LIGHT * C_LIGHT)
        revs = JULIAN_CENTURY_S / (T_d * 86400.0)
        other_bodies[name] = {
            "analytic_1PN_arcsec_per_cy": (6.0 * math.pi * eps_p / (1.0 - ecc * ecc)) * revs * RAD_TO_ARCSEC,
            "observed_arcsec_per_cy": obs,
            "obs_sigma": sig,
        }

    # 4. Exported 2D FEM (256x96 & 384x128) + Green-integral quadrupole benchmarks at eta = 1.75
    # converted via EXACT Q_2 = (3/2) * (a_Milne / r_M) * q_2 against Hees et al. (2014) & Park et al. (2026)
    q2_exported_eta1p75 = {
        "mu_1_x_over_1px_256x96":       0.2431124,
        "mu_2_x_over_sqrt1px2_256x96":  0.1306384,
        "mu_3_x_over_1px3_13_256x96":   0.0772492,
        "mu_exp_sqrt_1_m_emx2_256x96":  0.0620840,
        "mu_8_x_over_1px8_18_256x96":   0.0151950,
        "mu_inf_min_x_1_256x96":        0.0062675,
        "mu_inf_min_x_1_384x128":       0.0062730,
        "mu_inf_Green_384x128":         0.0062812,
    }
    Q2_physical_1e27_s_m2 = {k: (v * Q2_SCALE_S_M2) * 1e27 for k, v in q2_exported_eta1p75.items()}
    suppression_ratio_256 = (
        q2_exported_eta1p75["mu_2_x_over_sqrt1px2_256x96"]
        / q2_exported_eta1p75["mu_inf_min_x_1_256x96"]
    )

    return {
        "V_double_prime_stat_at_v1": vpp_samples[0]["V_double_prime"],
        "V_double_prime_sample_checks": vpp_samples,
        "unimodular_determinant_sample_checks": det_checks,
        "mercury_yoshida4_branches": branch_results,
        "park2017_table3_separate_terms": {
            "gravitoelectric_1PN_obs_arcsec_per_cy": [42.9799, 0.0009],
            "lense_thirring_1p5PN_analytic_arcsec_per_cy": varpi_dot_lt,
            "lense_thirring_1p5PN_park_table3_arcsec_per_cy": [-0.0020, 0.0002],
            "solar_oblateness_J2_analytic_arcsec_per_cy": varpi_dot_j2,
            "solar_oblateness_J2_park_table3_arcsec_per_cy": [0.0286, 0.0011],
            "schettino2018_MORE_unconstrained_J2_GS_correlation": 0.9928,
        },
        "other_inner_bodies_analytic_1PN": other_bodies,
        "exported_2D_FEM_quadrupole_eta1p75": {
            "normalization_formula": "Q_2 = (3/2) * (a_Milne / r_M) * q_2",
            "a_Milne_m_s2": A_MILNE_M_S2,
            "r_M_AU": R_MON_M / AU_M,
            "Q2_scale_factor_1e_27_s_m2_per_q2": Q2_SCALE_S_M2 * 1e27,
            "q2_dimensionless": q2_exported_eta1p75,
            "Q2_in_1e_27_s_m2": Q2_physical_1e27_s_m2,
            "suppression_ratio_mu2_over_mu_inf_256x96": suppression_ratio_256,
            "hees2014_cassini_Q2_1e_27_s_m2": {"mean": 3.0, "sigma_1": 3.0, "upper_2sigma": 9.0},
            "park2026_cassini_DE440_Q2_1e_27_s_m2": {"mean": 1.6, "sigma_1": 1.8, "upper_2sigma": 5.2},
        },
    }


def validate_directory(base_dir: str) -> None:
    script_path = os.path.join(base_dir, "verify_mercury_1pn.py")
    md_path = os.path.join(base_dir, CAPSULE_MD)
    cert_path = os.path.join(base_dir, CERT_JSON)
    sha_path = os.path.join(base_dir, SHA_FILE)

    src = open(script_path, encoding="utf-8").read()
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assert):
            fail("ast.Assert detected in verifier script (forbidden under python3 -O)")

    at_char = chr(64)
    banned_hex = (
        "d180d0b0d0b7d0b2d0b5d0b4d187d0b8d0ba",
        "73636f7574",
        "d0b0d181d0bfd0b8d180d0b0d0bdd182",
        "d181d182d183d0b4d0b5d0bdd182",
        "d182d180d0b5d182d0b8d0b9",
        "6578706572696d656e7465722033",
    )
    for rel in (CAPSULE_MD, CERT_JSON, "verify_mercury_1pn.py"):
        p = os.path.join(base_dir, rel)
        if not os.path.exists(p):
            fail(f"Missing required capsule file: {rel}")
        txt = open(p, encoding="utf-8").read()
        if at_char in txt:
            fail(f"Forbidden at-sign character found in {rel}")
        low = txt.lower()
        for hx in banned_hex:
            nick = bytes.fromhex(hx).decode("utf-8")
            if nick in low:
                fail(f"Forbidden internal token found in {rel}")

    if not os.path.exists(sha_path):
        fail("Missing SHA256SUMS_MERCURY.txt")
    lines = [ln.strip() for ln in open(sha_path, encoding="utf-8") if ln.strip()]
    if len(lines) != 4:
        fail(f"SHA256SUMS_MERCURY.txt must list 4 files, got {len(lines)}")
    for ln in lines:
        parts = ln.split()
        if len(parts) != 2:
            fail(f"Malformed SHA256 line: {ln}")
        expected, rel = parts[0], parts[1].lstrip("*")
        p = os.path.join(base_dir, rel)
        if not os.path.exists(p):
            fail(f"Hashed file missing: {rel}")
        actual = hashlib.sha256(open(p, "rb").read()).hexdigest()
        if actual != expected:
            fail(f"SHA256 mismatch on {rel}")

    cert = json.load(open(cert_path, encoding="utf-8"))
    md_text = open(md_path, encoding="utf-8").read()

    b1 = cert["mercury_yoshida4_branches"]["Pair1_NASA_FactSheet_J2000_gamma1_beta1"]
    b2 = cert["mercury_yoshida4_branches"]["Pair2_JPL_Table1_1800_2050_gamma1_beta1"]
    if not (42.9804 <= b1["yoshida4_symplectic_arcsec_per_cy"] <= 42.9806):
        fail("Pair 1 Yoshida-4 1PN value out of expected bounds")
    if not (42.9804 <= b2["yoshida4_symplectic_arcsec_per_cy"] <= 42.9806):
        fail("Pair 2 Yoshida-4 1PN value out of expected bounds")

    q2_block = cert["exported_2D_FEM_quadrupole_eta1p75"]
    expected_scale = 1.5 * (A_MILNE_M_S2 / R_MON_M) * 1e27
    if abs(q2_block["Q2_scale_factor_1e_27_s_m2_per_q2"] - expected_scale) > 1e-9:
        fail("Q_2 scale factor missing exact 3/2 normalization")
    if not (q2_block["Q2_in_1e_27_s_m2"]["mu_inf_min_x_1_256x96"] < q2_block["park2026_cassini_DE440_Q2_1e_27_s_m2"]["upper_2sigma"]):
        fail("mu_inf Q_2 exceeded Park et al. 2026 2-sigma bound")
    if not (q2_block["Q2_in_1e_27_s_m2"]["mu_exp_sqrt_1_m_emx2_256x96"] > q2_block["hees2014_cassini_Q2_1e_27_s_m2"]["upper_2sigma"]):
        fail("mu_exp Q_2 unexpectedly fell below Hees et al. 2014 2-sigma bound under 3/2 normalization")

    for forbidden_overclaim in (
        "40.7", "-1.32", "15,900", "0.0140 dex", "-0.00203", "0.38709831",
        "+42.98072", "+42.98074", "IAU 2015", "DE430 mean", "Table 2", "3000 BC", "3000BC",
    ):
        if forbidden_overclaim in md_text:
            fail(f"Removed overclaim token '{forbidden_overclaim}' reappeared in {CAPSULE_MD}")

    required_tokens = [
        "+42.98045",
        "+42.98047",
        "+42.98048",
        "+28.6536",
        "+57.3073",
        "-0.00204",
        "0.38709893",
        "0.38709927",
        "0.9928",
        "20.84",
        "36.35",
        "19.53",
        "11.55",
        "9.28",
        "2.27",
        "0.94",
        "0009-0006-5973-0085",
    ]
    for tok in required_tokens:
        if tok not in md_text:
            fail(f"Required numeric/provenance token '{tok}' missing from {CAPSULE_MD}")


def refresh_manifest_in_replica(rep: str) -> None:
    files = [CAPSULE_MD, CERT_JSON, "verify_mercury_1pn.py", FIG_PNG]
    lines = []
    for rel in files:
        h = hashlib.sha256(open(os.path.join(rep, rel), "rb").read()).hexdigest()
        lines.append(f"{h}  {rel}")
    with open(os.path.join(rep, SHA_FILE), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")


def run_self_test_tamper() -> int:
    all_files = [CAPSULE_MD, CERT_JSON, "verify_mercury_1pn.py", FIG_PNG, SHA_FILE]
    at_char = chr(64)

    def mut_1_mercury_token(rep):
        p = os.path.join(rep, CAPSULE_MD)
        txt = open(p, encoding="utf-8").read().replace("+42.98045", "+29.98045")
        open(p, "w", encoding="utf-8").write(txt)
        refresh_manifest_in_replica(rep)

    def mut_2_q2_factor_drop(rep):
        p = os.path.join(rep, CERT_JSON)
        d = json.load(open(p, encoding="utf-8"))
        d["exported_2D_FEM_quadrupole_eta1p75"]["Q2_scale_factor_1e_27_s_m2_per_q2"] *= (2.0 / 3.0)
        open(p, "w", encoding="utf-8").write(json.dumps(d, indent=2) + "\n")
        refresh_manifest_in_replica(rep)

    def mut_3_q2_cert(rep):
        p = os.path.join(rep, CERT_JSON)
        d = json.load(open(p, encoding="utf-8"))
        d["exported_2D_FEM_quadrupole_eta1p75"]["Q2_in_1e_27_s_m2"]["mu_inf_min_x_1_256x96"] = 19.5
        open(p, "w", encoding="utf-8").write(json.dumps(d, indent=2) + "\n")
        refresh_manifest_in_replica(rep)

    def mut_4_email_injection(rep):
        p = os.path.join(rep, CAPSULE_MD)
        txt = open(p, encoding="utf-8").read() + "\nContact: test" + at_char + "example.org\n"
        open(p, "w", encoding="utf-8").write(txt)
        refresh_manifest_in_replica(rep)

    def mut_5_sha256_corruption(rep):
        p = os.path.join(rep, CAPSULE_MD)
        open(p, "a", encoding="utf-8").write("\n")

    def mut_6_overclaim_reintroduction(rep):
        p = os.path.join(rep, CAPSULE_MD)
        open(p, "a", encoding="utf-8").write("\n40.7 sigma\n")
        refresh_manifest_in_replica(rep)

    probes = [
        ("mercury_1pn_token", "missing from", mut_1_mercury_token),
        ("q2_three_halves_factor", "3/2 normalization", mut_2_q2_factor_drop),
        ("cassini_q2_bound", "exceeded Park", mut_3_q2_cert),
        ("email_at_sign_gate", "Forbidden at-sign", mut_4_email_injection),
        ("sha256_manifest_gate", "SHA256 mismatch", mut_5_sha256_corruption),
        ("overclaim_guard_gate", "Removed overclaim", mut_6_overclaim_reintroduction),
    ]

    for name, expected_sub, fn in probes:
        with tempfile.TemporaryDirectory(prefix="merc_tamper_") as tmp:
            for rel in all_files:
                shutil.copyfile(os.path.join(HERE, rel), os.path.join(tmp, rel))
            fn(tmp)
            caught = False
            try:
                validate_directory(tmp)
            except RuntimeError as exc:
                if expected_sub not in str(exc):
                    fail(f"Probe {name} raised unexpected message: {exc}")
                caught = True
            if not caught:
                fail(f"Tamper probe {name} was NOT caught by validate_directory!")
    return len(probes)


def main() -> None:
    if "--generate" in sys.argv:
        bench = compute_all_benchmarks()
        cert = {
            "timestamp_utc": "2026-12-07T17:35Z",
            "version": "1.1",
            "author": "Zuikov, Vladimir",
            "orcid": "0009-0006-5973-0085",
            **bench,
        }
        out_p = os.path.join(HERE, CERT_JSON)
        with open(out_p, "w", encoding="utf-8") as f:
            json.dump(cert, f, indent=2)
            f.write("\n")
        print("Generated:", out_p)
        return

    validate_directory(HERE)
    cert_disk = json.load(open(os.path.join(HERE, CERT_JSON), encoding="utf-8"))
    live = compute_all_benchmarks()
    if abs(live["V_double_prime_stat_at_v1"] - cert_disk["V_double_prime_stat_at_v1"]) > 1e-12:
        fail("Live V''_stat mismatch vs certificate")
    for bname, bval in live["mercury_yoshida4_branches"].items():
        stored = cert_disk["mercury_yoshida4_branches"][bname]["yoshida4_symplectic_arcsec_per_cy"]
        if abs(bval["yoshida4_symplectic_arcsec_per_cy"] - stored) > 1e-6:
            fail(f"Live Yoshida-4 symplectic mismatch on {bname}")

    if "--self-test-tamper" in sys.argv:
        n_p = run_self_test_tamper()
        p1 = live["mercury_yoshida4_branches"]["Pair1_NASA_FactSheet_J2000_gamma1_beta1"]["yoshida4_symplectic_arcsec_per_cy"]
        p2 = live["mercury_yoshida4_branches"]["Pair2_JPL_Table1_1800_2050_gamma1_beta1"]["yoshida4_symplectic_arcsec_per_cy"]
        q_inf = live["exported_2D_FEM_quadrupole_eta1p75"]["Q2_in_1e_27_s_m2"]["mu_inf_min_x_1_256x96"]
        print(
            f"ALL CHECKS & {n_p}/{n_p} TAMPER PROBES PASSED "
            f"(Yoshida-4 Pair1={p1:.5f}''/cy, Pair2={p2:.5f}''/cy, Q2(mu_inf)={q_inf:.2f}e-27 s^-2)"
        )
    else:
        print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
