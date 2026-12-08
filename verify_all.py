#!/usr/bin/env python3
"""Standalone zero-dependency verification suite for the Determinantal S^2 Sigma Model.

Runs identically under `python3 -B verify_all.py` and `python3 -B -O verify_all.py`
because it uses zero `assert` statements (enforced by AST self-audit).
Use `--self-test-tamper` to run isolated tamper-detection probes in a temp copy.
"""

import ast
import cmath
import hashlib
import json
import math
import pathlib
import re
import shutil
import sys
import tempfile


CONCEPT_DOIS = (
    "10.5281/zenodo.24793340",
    "10.5281/zenodo.24791651",
    "10.5281/zenodo.24792304",
    "10.5281/zenodo.24792423",
    "10.5281/zenodo.24792542",
    "10.5281/zenodo.24792696",
    "10.5281/zenodo.24790699",
    "10.5281/zenodo.24792812",
    "10.5281/zenodo.24793087",
)

EXPECTED_DOCS = (
    "00_HOW_TO_DISCUSS_WITH_AI.md",
    "BLIND_00_DETERMINANTAL_S2_MODEL.md",
    "BLIND_01_PROTON.md",
    "BLIND_02_NEUTRINO.md",
    "BLIND_03_NUCLEAR_BINDING.md",
    "BLIND_04_LIGHT_AND_CHARGE.md",
    "BLIND_05_SPIN_AND_QUANTUM_PHASE.md",
    "BLIND_06_GRAVITY_AND_OPTICAL_GEOMETRY.md",
    "BLIND_07_LATE_COSMOLOGY.md",
    "BLIND_08_ELECTRON.md",
)

DATA_FILES = (
    "sheet_crossover_and_impedance.json",
    "stored_momentum_and_one_eighteenth.json",
    "milne_memory_and_crossing_shift.json",
    "trapped_cones_and_sech_layers.json",
    "unified_branch_pregeometry_and_solitons_v3.json",
)
FIGURES = tuple(f"docs/{name[:-3]}_FIG1.png" for name in EXPECTED_DOCS if name.startswith("BLIND_"))
HERO = "assets/hero_preview_determinantal_s2.png"
PREDICTION_DIR = "predictions/2026-12-06-proton-electron-mass-ratio-drift"
MERCURY_PRED_DIR = "predictions/2026-12-07-mercury-bepicolombo-1pn"
PREDICTION_FILES = (
    f"{PREDICTION_DIR}/FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md",
    f"{PREDICTION_DIR}/prediction_certificate.json",
    f"{PREDICTION_DIR}/verify_frozen_prediction.py",
    f"{PREDICTION_DIR}/SHA256SUMS_PREDICTION.txt",
    f"{MERCURY_PRED_DIR}/FROZEN_PREDICTION_MERCURY_1PN_BEPICOLOMBO_2026_12_07.md",
    f"{MERCURY_PRED_DIR}/MERCURY_1PN_BEPICOLOMBO_CASSINI_Q2_FIG1.png",
    f"{MERCURY_PRED_DIR}/mercury_prediction_certificate.json",
    f"{MERCURY_PRED_DIR}/verify_mercury_1pn.py",
    f"{MERCURY_PRED_DIR}/SHA256SUMS_MERCURY.txt",
)
RELEASE_FILES = (
    ".github/workflows/verify.yml", ".gitignore", "AGENTS.md", "CITATION.cff", "CONTRIBUTING.md", "CREDITS.md",
    "LICENSE", "README.md", "llms.txt", "verify_all.py", HERO, *FIGURES, *PREDICTION_FILES,
    *(f"docs/{name}" for name in EXPECTED_DOCS),
    *(f"data/{name}" for name in DATA_FILES),
)

GITHUB_URL = "https://github.com/zalivar71/determinantal-s2-sigma-model"
ZENODO_ORCID_URL = "https://zenodo.org/search?q=creators.orcid:0009-0006-5973-0085&sort=newest"

EMAIL_RE = re.compile(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9.\-]+\.[A-Za-z]{2,}")


def require(condition, message):
    if not condition:
        raise RuntimeError(f"VERIFICATION FAILED: {message}")


def require_close(actual, expected, tol, label):
    if not (math.isfinite(actual) and math.isfinite(expected)):
        raise RuntimeError(f"VERIFICATION FAILED ({label}): non-finite value {actual} vs {expected}")
    diff = abs(actual - expected)
    if diff > tol:
        raise RuntimeError(
            f"VERIFICATION FAILED ({label}): actual={actual!r}, expected={expected!r}, "
            f"|diff|={diff:.3e} > tol={tol:.3e}"
        )


def cgamma(z):
    """Complex Gamma function via 9-term Lanczos approximation (g=7, ~15 digits)."""
    coeffs = (
        0.99999999999980993,
        676.5203681218851,
        -1259.1392167224028,
        771.32342877765313,
        -176.61502916214059,
        12.507343278686905,
        -0.13857109526572012,
        9.9843695780195716e-6,
        1.5056327351493116e-7,
    )
    z = complex(z)
    if z.real < 0.5:
        return cmath.pi / (cmath.sin(cmath.pi * z) * cgamma(1.0 - z))
    z -= 1.0
    x = complex(coeffs[0], 0.0)
    for idx in range(1, len(coeffs)):
        x += coeffs[idx] / (z + idx)
    t = z + 7.5
    return cmath.sqrt(2.0 * cmath.pi) * (t ** (z + 0.5)) * cmath.exp(-t) * x


def exact_sheet_impedance_alpha0(a, k_ell):
    """Exact pure-root pi-sheet central impedance Z_imp = q^2 * Gamma(z)Gamma(w) / [2 Gamma(z+1/2)Gamma(w+1/2)]."""
    s = math.sqrt(1.0 - a * a)
    q = k_ell / s
    mu = math.sqrt(1.0 + k_ell * k_ell)
    disc = 1.0 - 4.0 * (a * q) ** 2
    lam = (-1.0 + cmath.sqrt(disc)) / 2.0
    z = (mu - lam) / 2.0
    w = (1.0 + mu + lam) / 2.0
    val = (q * q) * (cgamma(z) * cgamma(w)) / (2.0 * cgamma(z + 0.5) * cgamma(w + 0.5))
    require(abs(val.imag) < 1e-12, f"Z_imp imaginary part too large: {val.imag}")
    return val.real


def hyp2f1(a, b, c, z, max_terms=400):
    """Convergent Gauss hypergeometric series 2F1(a, b; c; z) for |z| < 1."""
    require(abs(z) < 1.0, f"hyp2f1 requires |z| < 1, got {z}")
    total = 1.0
    term = 1.0
    for k in range(max_terms):
        term *= ((a + k) * (b + k)) / ((c + k) * (k + 1)) * z
        total += term
        if abs(term) < 1e-16 * max(1.0, abs(total)):
            break
    return total


def exact_future_cone_phase_lead(alpha, panels=4000):
    """Exact alpha-only comoving phase lead Delta_chi_inf(alpha) via composite Simpson rule."""
    if alpha == 0.0:
        return 0.0
    require(panels % 2 == 0 and panels >= 100, "panels must be even >= 100")

    def integrand(x):
        g = math.sqrt((1.0 + 2.0 * alpha * (x ** 3)) / (1.0 + 2.0 * alpha * x))
        # Note: c_psi/c_z = 1/g, and (c_psi - c_z)/(3 s (1-s^2)) simplifies to the exact integral:
        # Delta_chi_inf = (2*alpha/3) * int_0^1 x*g_inv / ((1+2*alpha*x)*(1+g_inv)) dx
        # Check algebraic identity: g_inv = sqrt((1+2*alpha*x)/(1+2*alpha*x^3)) = 1/g,
        # g_inv/(1+g_inv) = 1/(1+g). Wait: let us evaluate with g_ratio = sqrt((1+2*a*x)/(1+2*a*x^3)) vs inverse.
        return (x * g) / ((1.0 + 2.0 * alpha * x) * (1.0 + g))

    h = 1.0 / panels
    acc = integrand(0.0) + integrand(1.0)
    for i in range(1, panels):
        w = 4.0 if (i % 2 == 1) else 2.0
        acc += w * integrand(i * h)
    return (2.0 * alpha / 3.0) * (h / 3.0) * acc


def audit_zero_asserts(script_path):
    """Verify via Python AST that verify_all.py contains zero ast.Assert nodes."""
    tree = ast.parse(script_path.read_text(encoding="utf-8"), filename=str(script_path))
    asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    require(len(asserts) == 0, f"{script_path.name} contains {len(asserts)} ast.Assert statement(s)")


def verify_sheet_dataset(data_dir):
    data = json.loads((data_dir / "sheet_crossover_and_impedance.json").read_text(encoding="utf-8"))

    # 1. Pure-root Legendre/Gamma impedance vs Riccati ODE and FD grids
    impedance_rows = data["exact_impedance_alpha0"]
    expected_grid = [(a, k_ell) for a in (0.4, 0.8) for k_ell in (0.3, 1.0, 3.0)]
    require(
        [(row["a"], row["k_ell"]) for row in impedance_rows] == expected_grid,
        "impedance grid is incomplete or changed",
    )
    for row in impedance_rows:
        z_exact = exact_sheet_impedance_alpha0(row["a"], row["k_ell"])
        require_close(row["gamma"], z_exact, 1e-12, f"Z_imp gamma a={row['a']} kell={row['k_ell']}")
        require_close(row["riccati"], z_exact, 1e-11, f"Z_imp riccati a={row['a']} kell={row['k_ell']}")
        fd = row["fd_grids"]
        require(
            abs(fd[2] - z_exact) < abs(fd[1] - z_exact) < abs(fd[0] - z_exact),
            f"FD impedance must converge monotonically for a={row['a']} kell={row['k_ell']}",
        )

    # 2. Crossover profiles (exact alpha=0 formulas: sigma=2a, R_cross=1/a, C_far=1/(2*pi*sigma), C_short=1/(4*pi*a^2))
    for prof in data["crossover_profiles"]:
        a = prof["a"]
        if prof["alpha"] == 0.0:
            require_close(prof["sigma"], 2.0 * a, 1e-12, f"sigma(alpha=0, a={a})")
            require_close(prof["R_cross"], 1.0 / a, 1e-12, f"R_cross(alpha=0, a={a})")
            require_close(prof["C_far"], 1.0 / (4.0 * math.pi * a), 1e-12, f"C_far(alpha=0, a={a})")
            require_close(prof["C_short"], 1.0 / (4.0 * math.pi * a * a), 1e-12, f"C_short(alpha=0, a={a})")
        require_close(
            prof["R_cross"], prof["C_short"] / prof["C_far"], 1e-10, f"R_cross = C_short/C_far a={a}"
        )

    # 3. Strict monotonicity of R|F_R| toward 1/(2*pi*sigma)
    mono = data["rforce_monotonicity_a04_alpha0"]
    rf = mono["R_abs_F"]
    for i in range(len(rf) - 1):
        require(rf[i] > rf[i + 1], f"R|F_R| must decrease strictly at index {i}")
    far_exact = 1.0 / (4.0 * math.pi * mono["a"])
    require_close(mono["exact_far_limit_1_over_2pi_sigma"], far_exact, 1e-12, "exact far limit")
    require_close(rf[-1], far_exact, 1e-6, "R|F_R| at R/ell=12 approaches far limit")

    # 4. Exact transverse instability band edge k_* = a*sqrt(1-a^2)
    for row in data["transverse_band_edge_alpha0"]:
        a = row["a"]
        k_star_exact = a * math.sqrt(1.0 - a * a)
        ell_exact = math.sqrt(1.0 - a * a) / a
        require_close(row["k_star_measured"], k_star_exact, 5e-5, f"k_* a={a}")
        require_close(row["ell"], ell_exact, 1e-12, f"ell a={a}")

    # 5. SPARC zero-fit benchmark
    sparc = data["sparc_zero_fit_no_vflat"]
    require(sparc["galaxies"] == 44 and sparc["outer_points"] == 309, "SPARC sample size mismatch")
    s = sparc["summary"]
    require_close(s["R_eff"]["median_absolute_dex"], 0.10210067581, 1e-9, "SPARC R_eff median dex")
    require_close(s["baryons"]["median_absolute_dex"], 0.32449238099, 1e-9, "SPARC baryons median dex")
    require(s["R_eff"]["median_absolute_dex"] < s["R_disk"]["median_absolute_dex"] < s["R_HI"]["median_absolute_dex"] < s["baryons"]["median_absolute_dex"], "SPARC ordering mismatch")

    # 6. fa32127d1 blind 5-fold CV SPARC benchmark & cold patch secants
    cv = data["sparc_blind_5fold_cv_fa32127d1"]
    require(cv["sealed_commit"] == "fa32127d1" and cv["per_galaxy_parameters"] == 0 and cv["vflat_excluded"], "fa32127d1 SPARC metadata mismatch")
    secants = cv["cold_patch_neutrality_secants"]
    require(len(secants) == 3 and abs(secants[2] - 1.0 / 3.0) < abs(secants[1] - 1.0 / 3.0) < abs(secants[0] - 1.0 / 3.0), "cold patch secants must converge to 1/3")
    require_close(secants[2], 1.0 / 3.0, 5e-5, "finest cold patch secant vs 1/3")
    for cid, expected_pts in (("123", 1146), ("153", 1283)):
        c = cv["cohorts"][cid]
        require(c["outer_points"] == expected_pts, f"SPARC {cid} outer_points mismatch")
        for mode in ("local", "total"):
            m = c[mode]
            require(m["M_bar_sqrt"] < m["M_bar_cube_root"] < m["R_eff"] < c["baryons_median_abs_dex"], f"SPARC {cid} {mode} ordering mismatch")
    # Exported medians from sealed fa32127d1, for the four headline square-root comparisons.
    for cid, local, total in (
        ("123", 0.044850297219, 0.040765810802),
        ("153", 0.048446123217, 0.046155242805),
    ):
        for mode, expected in (("local", local), ("total", total)):
            actual = cv["cohorts"][cid][mode]["M_bar_sqrt"]
            require_close(actual, expected, 5e-12, f"SPARC {cid} {mode} sqrt median")
    require(cv["cohorts"]["123"]["local"]["sqrt_beats_cube_root_galaxies"] == 86, "SPARC 123 local win count mismatch")
    require(cv["cohorts"]["153"]["local"]["sqrt_beats_cube_root_galaxies"] == 103, "SPARC 153 local win count mismatch")

    # 7. fa32127d1 constant-Q free-patch edge slip & charge-force reciprocity
    slip = data["constant_Q_patch_edge_slip_fa32127d1"]
    require(slip["min_D"] > 0.8, "constant-Q edge slip min_D <= 0.8")
    for row in slip["rows"]:
        require(row["lambda_times_ell2"] < -1.2, f"expected strictly negative edge slip eigenvalue at R/ell={row['R_over_ell']}")
        require(row["reciprocity_relative_error"] < 1e-7, f"charge-force reciprocity error too large at R/ell={row['R_over_ell']}")


def verify_one_eighteenth_dataset(data_dir):
    data = json.loads((data_dir / "stored_momentum_and_one_eighteenth.json").read_text(encoding="utf-8"))

    # 1. Stored momentum cancellation: 1/3 <= C_mech/C_stat <= 2/3 and exact cancellation identity
    sm = data["stored_momentum_alpha001_mesh51"]
    for row in sm["rows"]:
        c_stat = row["canonical_static"]
        c_mech = row["mechanical_initial"]
        corr = row["storage_correction"]
        frac = row["fraction_cancelled"]
        require_close(c_stat + corr, c_mech, 1e-9, f"stored momentum balance H={row['H']} {row['branch']}")
        require_close(-corr / c_stat, frac, 1e-9, f"fraction cancelled H={row['H']} {row['branch']}")
        ratio = c_mech / c_stat
        require((1.0 / 3.0) - 1e-6 <= ratio <= (2.0 / 3.0) + 1e-6, f"rank<=2 bound violated: {ratio}")
        require(0.63 <= frac <= 0.67, f"cancelled fraction out of 63.8%-66.4% band: {frac}")

    # 2. Derrick static virial ceiling 2*(1+2*alpha)/27
    dv = data["derrick_virial_ceiling_alpha001"]
    alpha = dv["alpha"]
    ceiling_exact = 2.0 * (1.0 + 2.0 * alpha) / 27.0
    require_close(dv["stationary_ceiling"], ceiling_exact, 1e-11, "Derrick static ceiling")
    require_close(dv["light_bending_chi_slow"], 2.0 / 3.0, 1e-12, "chi_slow")
    require_close(dv["light_bending_chi_fast"], 2.0 / (3.0 * (1.0 + 2.0 * alpha)), 1e-12, "chi_fast")
    for core in dv["cores"]:
        require(0.0 < core["isotropic_C_s"] <= ceiling_exact, f"C_s exceeds Derrick ceiling for H={core['H']}")
        require_close(core["isotropic_C_s"], core["virial_estimate_of_C"], 1e-12, f"virial identity H={core['H']}")

    # 3. 1/18 limit convergence as alpha -> 0
    conv = data["one_eighteenth_convergence_n192"]
    exact_limit = 1.0 / 18.0
    require_close(conv["exact_slow_limit"], exact_limit, 1e-15, "exact 1/18 limit")
    rows = conv["rows"]
    for i in range(len(rows) - 1):
        require(rows[i]["alpha"] > rows[i + 1]["alpha"], "alphas must decrease")
        require(
            abs(rows[i + 1]["C_s_H1"] - exact_limit) < abs(rows[i]["C_s_H1"] - exact_limit),
            "C_s(H=1) must converge monotonically to 1/18",
        )
        require(
            abs(rows[i + 1]["C_s_H2"] - exact_limit) < abs(rows[i]["C_s_H2"] - exact_limit),
            "C_s(H=2) must converge monotonically to 1/18",
        )
        require(rows[i + 1]["C_f_H1"] < rows[i]["C_f_H1"], "C_f(H=1) must decrease toward 0")
        require(rows[i + 1]["C_f_H2"] < rows[i]["C_f_H2"], "C_f(H=2) must decrease toward 0")
    require_close(rows[-1]["C_s_H1"], exact_limit, 1e-6, "C_s(H=1) at alpha=1e-7 vs 1/18")
    require_close(rows[-1]["C_s_H2"], exact_limit, 1e-6, "C_s(H=2) at alpha=1e-7 vs 1/18")

    # 4. fa32127d1 a > 0 GL(3) tensor virial & 3D non-axisymmetric FE ratios
    gl3 = data["corotating_gl3_tensor_virial_fa32127d1"]
    a = gl3["a"]
    alpha = gl3["alpha"]
    s = math.sqrt(1.0 - a * a)
    upper_exact = (1.0 + 2.0 * alpha) / (6.0 * s)
    target_exact = (1.0 + 2.0 * alpha) * s / (3.0 * (1.0 + 2.0 * alpha * s))
    require(2.0 * s * s > 1.0 + 2.0 * alpha * s, "GL(3) exclusion inequality 2*s^2 > 1 + 2*alpha*s must hold")
    require_close(gl3["exact_upper_bound"], upper_exact, 1e-12, "GL(3) upper bound (1+2*alpha)/(6*s)")
    require_close(gl3["short_wave_latitudinal_target"], target_exact, 1e-10, "short-wave latitudinal target C_2x")
    require(upper_exact < target_exact, "GL(3) upper bound must lie strictly below optical target C_2x")
    require(gl3["min_D"] > 0.8, "GL(3) FE min_D <= 0.8")
    for fe in gl3["fe_3d_nonaxisymmetric_fine"]:
        require(0.0 < fe["C_mech"] < upper_exact, f"FE C_mech exceeds GL(3) bound for H={fe['H']}")
        ratio_exact = (2.0 * target_exact) / fe["C_mech"]
        require_close(fe["light_to_body_ratio"], ratio_exact, 1e-6, f"FE light-to-body ratio H={fe['H']}")
        require(fe["identity_absolute_error"] < 1e-12, f"GL(3) virial identity error too large for H={fe['H']}")


def verify_milne_dataset(data_dir):
    data = json.loads((data_dir / "milne_memory_and_crossing_shift.json").read_text(encoding="utf-8"))

    # 1. Primary tau^-4 hypergeometric factor 2F1(-2/3, 1/3; 2; e^-6X)
    p4 = data["primary_tau_minus_4"]
    X0 = math.asinh((p4["tau0"] ** 3) / p4["C_alpha0"]) / 3.0
    zeta0 = math.exp(-6.0 * X0)
    Y3_exact = ((1.0 - zeta0) ** (-2.0 / 3.0)) * hyp2f1(-2.0 / 3.0, 1.0 / 3.0, 2.0, zeta0)
    require_close(p4["alpha0_exact_Y3_factor"], Y3_exact, 1e-13, "Y3 hypergeometric factor")

    # Verify alpha=0.01 convergence 1.69409 vs 1.69406
    a01_uncomp = [r for r in p4["benchmarks"] if r["alpha"] == 0.01 and not r["compensated"]]
    require(len(a01_uncomp) == 3, "expected 3 grid resolutions for alpha=0.01 primary memory")
    errs = [abs(r["pde_scaled_eta6"] - r["theory_kernel"]) for r in a01_uncomp]
    require(errs[2] < errs[1] < errs[0], "primary tau^-4 PDE must converge across grids 64->128->256")
    require(errs[2] < 5e-5, f"finest primary tau^-4 error too large: {errs[2]}")

    # 2. Compensated K3=0 secondary tau^-7 via 2F1(-2/3, 4/3; 3; e^-6X) & positive prefactor
    s7 = data["secondary_tau_minus_7_and_nonlinear_return"]
    lin = s7["compensated_linear_alpha0"]
    Y6_exact = ((1.0 - zeta0) ** (-2.0 / 3.0)) * hyp2f1(-2.0 / 3.0, 4.0 / 3.0, 3.0, zeta0)
    require_close(lin["Y6_exact"], Y6_exact, 1e-13, "Y6 hypergeometric factor")
    require_close(lin["Y6_ode"], Y6_exact, 1e-11, "Y6 ODE vs hypergeometric")
    # Positive prefactor 80*(27d+1)*c1^2 / [9*(1+d)^2] > 0 for all d = 2*alpha >= 0
    for d in (0.0, 0.02, 1.0):
        pref = 80.0 * (27.0 * d + 1.0) / (9.0 * ((1.0 + d) ** 2))
        require(pref > 0.0, f"secondary memory prefactor must be > 0 for d={d}")
    require_close(lin["pde_scaled_n128_eta45"], lin["predicted_scaled"], 1e-3, "tau^-7 PDE vs theory")
    require_close(lin["characteristic_113bit_n128_eta50"], lin["predicted_scaled"], 2e-3, "tau^-7 113-bit vs theory")

    # Nonlinear even eps^2*tau^-4 return (1.319 / 1.287)
    for row in s7["nonlinear_even_eps2_tau_minus_4"]:
        require(row["D_min"] > 0.5, f"nonlinear Milne memory D_min too small: {row['D_min']}")
        require_close(
            row["nonlinear_plateau_eta6"],
            row["second_order_current_eta6"],
            2e-4,
            f"nonlinear vs 2nd-order current alpha={row['alpha']}",
        )

    # 3. Barbashov-Chernikov crossing delay Delta_t = F/(1-a^2)
    bc = data["barbashov_chernikov_crossing_delay_alpha0"]
    runs = bc["runs"]
    require([run["a"] for run in runs] == [0.0, 0.35, 0.75], "crossing delay grid is incomplete")
    # The archive uses p(u)=A(1-(u/L)^2)^6 for |u|<L, L=3/2.
    # In these profile coordinates ∫p'² du = 64 A² L B(3/2,11).
    # F_left in the physical characteristic coordinate is s times this integral.
    beta = math.gamma(1.5) * math.gamma(11) / math.gamma(12.5)
    integral = 64 * bc["amplitude_A"] ** 2 * 1.5 * beta
    for run in runs:
        delay = integral / math.sqrt(1 - run["a"] ** 2)
        require_close(run["exact_delay"], delay, 5e-12, f"crossing delay from profile a={run['a']}")
        require(run["min_D_sampled"] > 0.0, f"Barbashov-Chernikov min_D <= 0 at a={run['a']}")
        rel_err = abs(run["measured_delay"] - run["exact_delay"]) / run["exact_delay"]
        require(rel_err < 2e-5, f"Barbashov-Chernikov relative delay error {rel_err} at a={run['a']}")
        require_close(run["right_P_after_over_incoming"], 1.0, 1e-6, f"elastic momentum conservation a={run['a']}")


def verify_trapped_cones_dataset(data_dir):
    data = json.loads((data_dir / "trapped_cones_and_sech_layers.json").read_text(encoding="utf-8"))

    # 1. Sharp inward flux lower bound c_* = (1 - |a|)/(1 + 2*alpha)
    fl = data["sharp_flux_lower_bound"]
    for sample in fl["samples"]:
        c_exact = (1.0 - abs(sample["a"])) / (1.0 + 2.0 * sample["alpha"])
        require_close(sample["c_star"], c_exact, 1e-14, f"c_* a={sample['a']} alpha={sample['alpha']}")
    reg = fl["trapped_pulse_regularity_check"]
    require(reg["alpha0_min_D"] > 0.0 and reg["alpha01_min_D"] > 0.0, "trapped pulse D_min must stay > 0")

    # 2. Future-cone alpha-only comoving phase lead Delta_chi_inf(alpha)
    dchi_by_alpha = {}
    phase_by_alpha_c = {}
    for row in data["future_cone_phase_lead"]:
        alpha = row["alpha"]
        expected = exact_future_cone_phase_lead(alpha)
        require_close(row["dchi"], expected, 1e-11, f"Delta_chi_inf(alpha={alpha})")
        require_close(row["direct_dchi"], expected, 1e-11, f"direct Delta_chi_inf(alpha={alpha})")
        if alpha in dchi_by_alpha:
            require_close(row["dchi"], dchi_by_alpha[alpha], 1e-14, f"C-independence at alpha={alpha}")
        dchi_by_alpha[alpha] = row["dchi"]
        phase_by_alpha_c[(alpha, row["C"])] = row["phase"]

    # Check exact sgn(C)|C|^{1/3} scaling between C=1 and C=-8 at alpha=0.5
    require_close(phase_by_alpha_c[(0.5, -8.0)], -2.0 * phase_by_alpha_c[(0.5, 1.0)], 1e-12, "phase C^{1/3} scaling")
    require_close(dchi_by_alpha[0.5], 0.048675657056427436, 1e-12, "Delta_chi_inf(1/2)")

    # 3. Crossed-wave quadratic source null p0^2 = 1 + (2*alpha*s^3)^-1
    cw = data["crossed_wave_quadratic_null"]
    s = math.sqrt(1.0 - cw["a"] ** 2)
    p0_exact = math.sqrt(1.0 + 1.0 / (2.0 * cw["alpha"] * (s ** 3)))
    require_close(cw["p0"], p0_exact, 1e-13, "crossed-wave null p0")
    require_close(cw["shift"], -cw["fourth"] / cw["quadratic_slope"], 1e-12, "fourth-order null shift")
    for row in cw["rows"]:
        require(row["minimum_D"] > 0.8, f"crossed-wave min_D too small: {row['minimum_D']}")

    # 4. Exact alpha=0 traveling sech phase-jump layer stress-energy vanishing
    sl = data["traveling_sech_phase_jump_layer"]
    a = sl["a"]
    v = sl["v"]
    for row in sl["rows"]:
        require(row["min_D"] > 0.8, f"sech layer min_D <= 0.8 at alpha={row['alpha']}")
        if row["alpha"] == 0.0:
            require(abs(row["delta_E"]) < 1e-14, f"alpha=0 delta_E must vanish: {row['delta_E']}")
            require(abs(row["delta_P"]) < 1e-14, f"alpha=0 delta_P must vanish: {row['delta_P']}")
            require(abs(row["delta_Txx"]) < 1e-14, f"alpha=0 delta_Txx must vanish: {row['delta_Txx']}")
            require_close(row["W"], -a * row["Q"], 1e-12, "alpha=0 W = -a*Q")
        else:
            require_close(row["delta_P"], v * row["delta_E"], 1e-10, f"delta_P = v*delta_E alpha={row['alpha']}")
            require_close(row["delta_Txx"], (v ** 2) * row["delta_E"], 1e-10, f"delta_Txx = v^2*delta_E alpha={row['alpha']}")


def simpson_integrate(func, a, b, panels=4000):
    require(panels % 2 == 0 and panels >= 100, "simpson_integrate requires even panels >= 100")
    h = (b - a) / panels
    acc = func(a) + func(b)
    for idx in range(1, panels):
        w = 4.0 if (idx % 2 == 1) else 2.0
        acc += w * func(a + idx * h)
    return (h / 3.0) * acc


def exact_sargent_fermi(xi):
    require(xi > 1.0, f"Sargent-Fermi endpoint must exceed 1, got {xi}")
    sq = math.sqrt(xi * xi - 1.0)
    return sq * (2.0 * (xi ** 4) - 9.0 * (xi ** 2) - 8.0) / 60.0 + 0.25 * xi * math.log(xi + sq)


def verify_unified_v3_dataset(data_dir):
    data = json.loads((data_dir / "unified_branch_pregeometry_and_solitons_v3.json").read_text(encoding="utf-8"))
    require(data["version"] == "3.0.0", "unified v3 dataset version mismatch")

    c = data["constants"]
    alpha = c["alpha"]
    alpha_em_inv = c["alpha_em_inv"]
    alpha_em = 1.0 / alpha_em_inv
    hbar_dimless = 16.0 * math.pi / alpha_em_inv
    require_close(alpha, 0.003095, 1e-15, "v3 unified alpha")
    require_close(c["hbar_dimless"], hbar_dimless, 1e-15, "v3 hbar_dimless = 16*pi/alpha_EM^-1")

    # 1. Pre-geometric (epsilon_eta = 0 vs epsilon_eta = 1) saddle, Schur-complement, and alpha_G identities
    pg = data["pregeometric_emergent_metric"]
    e1 = pg["epsilon_eta_1_explicit_minkowski"]
    x_max = e1["x_max"]
    require(x_max > 1.0, "eps_eta=1 turning point x_max must exceed 1")
    bd_turn = 1.0 + 6.0 * alpha * (x_max ** 2) - 4.0 * alpha * (x_max ** 3)
    require_close(bd_turn, 0.0, 1e-13, "eps_eta=1 turning-point polynomial 1 + 6*a*x^2 - 4*a*x^3 = 0")
    sig2_max = (x_max + 2.0 * alpha * (x_max ** 3)) / (1.0 + 2.0 * alpha)
    rho_max = (1.0 + 2.0 * alpha) * (x_max - 1.0) / (x_max + 2.0 * alpha * (x_max ** 3))
    require_close(e1["sigma2_max"], sig2_max, 1e-13, "eps_eta=1 sigma2_max")
    require_close(e1["rho_max"], rho_max, 1e-13, "eps_eta=1 rho_max")

    st = e1["stable_branch_rho_0p25"]
    xs = st["x_star"]
    require(1.0 < xs < x_max, "eps_eta=1 stable x_star must lie in (1, x_max)")
    sig2_s = (xs + 2.0 * alpha * (xs ** 3)) / (1.0 + 2.0 * alpha)
    rho_s = (1.0 + 2.0 * alpha) * (xs - 1.0) / (xs + 2.0 * alpha * (xs ** 3))
    require_close(st["sigma2_star"], sig2_s, 1e-13, "eps_eta=1 stable sigma2_star")
    require_close(st["rho_vac"], rho_s, 1e-13, "eps_eta=1 stable rho_vac")
    mg2_s = 2.0 / sig2_s
    bd_num_s = 1.0 + 6.0 * alpha * (xs ** 2) - 4.0 * alpha * (xs ** 3)
    mbd2_s = 2.0 * bd_num_s / (1.0 + 6.0 * alpha * (xs ** 2) + 2.0 * alpha * (xs ** 3))
    require(mg2_s > 0.0 and bd_num_s > 0.0 and mbd2_s > 0.0, "eps_eta=1 stable branch must have nonzero spin-2 & BD poles")
    require_close(st["m_g_phys_sq_MPl1"], mg2_s, 1e-13, "eps_eta=1 nonzero spin-2 gap m_g^2")
    require_close(st["boulware_deser_numerator_1_plus_6ax2_minus_4ax3"], bd_num_s, 1e-13, "eps_eta=1 BD numerator")
    require_close(st["m_BD_coord_sq_MPl1"], mbd2_s, 1e-13, "eps_eta=1 BD pole m_BD^2")

    un = e1["unstable_branch_rho_0p25"]
    xu = un["x_star"]
    require(xu > x_max, "eps_eta=1 unstable x_star must exceed x_max")
    sig2_u = (xu + 2.0 * alpha * (xu ** 3)) / (1.0 + 2.0 * alpha)
    rho_u = (1.0 + 2.0 * alpha) * (xu - 1.0) / (xu + 2.0 * alpha * (xu ** 3))
    require_close(un["sigma2_star"], sig2_u, 1e-11, "eps_eta=1 unstable sigma2_star")
    require_close(un["rho_vac"], rho_u, 1e-13, "eps_eta=1 unstable rho_vac")
    bd_num_u = 1.0 + 6.0 * alpha * (xu ** 2) - 4.0 * alpha * (xu ** 3)
    mbd2_u = 2.0 * bd_num_u / (1.0 + 6.0 * alpha * (xu ** 2) + 2.0 * alpha * (xu ** 3))
    require(bd_num_u < 0.0 and mbd2_u < 0.0 and un["is_tachyonic_BD"], "eps_eta=1 unstable branch must be tachyonic")
    require_close(un["boulware_deser_numerator_1_plus_6ax2_minus_4ax3"], bd_num_u, 1e-11, "eps_eta=1 tachyonic BD numerator")
    require_close(un["m_BD_coord_sq_MPl1"], mbd2_u, 1e-13, "eps_eta=1 tachyonic m_BD^2")

    e0 = pg["epsilon_eta_0_pregeometric_tdiff"]
    tp = e0["tensor_projector_residues_pkg156"]
    require_close(tp["T_traceless_bK_TT"], 1.0 / 12.0, 1e-15, "Pkg156 T_TT bK residue")
    require_close(tp["T_traceless_bK_scalar"], -1.0 / 6.0, 1e-15, "Pkg156 T_s bK residue")
    require_close(tp["T_traceless_bK_scalar"] / tp["T_traceless_bK_TT"], -2.0, 1e-14, "Pkg156 T scalar/TT ratio -2")
    require_close(tp["T_scalar_to_TT_ratio"], -2.0, 1e-15, "Pkg156 recorded T ratio -2")
    require_close(tp["O_full_bK_TT"], 1.0 / 12.0, 1e-15, "Pkg156 O_TT bK residue")
    require_close(tp["O_full_bK_scalar"], 5.0 / 24.0, 1e-15, "Pkg156 O_s bK residue")
    require_close(tp["O_full_bK_scalar"] / tp["O_full_bK_TT"], 2.5, 1e-14, "Pkg156 O scalar/TT ratio 5/2")
    require_close(tp["O_scalar_to_TT_ratio"], 2.5, 1e-15, "Pkg156 recorded O ratio 5/2")
    # Exact 2x2 Schur complement with off-diagonal -sqrt(3)*u: M = [[-X/2 - 3u, -sqrt(3)u], [-sqrt(3)u, -u]]
    for X_val, u_val in ((0.7, 0.25), (3.5, 19.0)):
        m11 = -0.5 * X_val - 3.0 * u_val
        m12 = -math.sqrt(3.0) * u_val
        m22 = -u_val
        det_m = m11 * m22 - m12 * m12
        require_close(det_m, 0.5 * X_val * u_val, 1e-13, "Schur 2x2 determinant X*u/2")
        inv_11 = m22 / det_m
        require_close(inv_11, -2.0 / X_val, 1e-13, "Schur 2x2 (1,1) inverse -2/X independent of u")

    for row in e0["samples"]:
        rho = row["rho_vac"]
        require(0.0 < rho < 1.0 + 2.0 * alpha, f"eps_eta=0 rho_vac out of condensate domain: {rho}")
        x0 = math.sqrt((1.0 + 2.0 * alpha - rho) / (2.0 * alpha * rho))
        sig2_0 = x0 / rho
        sig2_saddle = (x0 + 2.0 * alpha * (x0 ** 3)) / (1.0 + 2.0 * alpha)
        alpha_eff = (1.0 + 2.0 * alpha - rho) / (2.0 * rho)
        require_close(row["x_star"], x0, 1e-12, f"eps_eta=0 x_star rho={rho}")
        require_close(row["sigma2_star"], sig2_0, 1e-11, f"eps_eta=0 sigma2_star rho={rho}")
        require_close(sig2_0, sig2_saddle, 1e-11, f"eps_eta=0 saddle identity rho={rho}")
        require_close(row["alpha_eff"], alpha_eff, 1e-13, f"eps_eta=0 alpha_eff rho={rho}")
        require_close(alpha * (x0 ** 2), alpha_eff, 1e-12, f"eps_eta=0 alpha*x_*^2 == alpha_eff rho={rho}")
        require_close(
            2.0 * alpha_eff / (1.0 + 2.0 * alpha_eff),
            1.0 - rho / (1.0 + 2.0 * alpha),
            1e-14,
            f"eps_eta=0 rescaling identity rho={rho}",
        )
        require(row["m_g_phys_sq"] == 0.0 and row["m_BD_phys_sq"] == 0.0, "eps_eta=0 spin-2 and spin-0 mass gaps must vanish")
        # Transverse contraction: D2*(S:T - (1/3)trS trT) + D0s*((1/3)trS trT) with D0s/D2 = -1/2
        d2 = -4.0 / sig2_0
        d0s = 2.0 / sig2_0
        ratio_res = d0s / d2
        require_close(row["transverse_residue_ratio_D0s_over_D2"], ratio_res, 1e-15, "eps_eta=0 D0s/D2 = -1/2")
        amp_mm = d2 * ((1.0 - 1.0 / 3.0) + ratio_res * (1.0 / 3.0))
        amp_ml = d2 * (1.0 + ratio_res * 0.0)
        gamma_exact = (amp_ml / amp_mm) - 1.0
        require_close(gamma_exact, 1.0, 1e-14, "eps_eta=0 exact PPN gamma = 1")
        require_close(row["A_mass_light_20x20"] / row["A_mass_mass_20x20"], 2.0, 1e-11, "20x20 light/mass ratio = 2")
        require_close(row["gamma_PPN"], 1.0, 1e-11, f"eps_eta=0 20x20 gamma_PPN rho={rho}")

    ag = e0["alpha_G_hierarchy_at_alpha_eff_preserved"]
    w_ref = ag["W_H1_2D_ref"]
    rho_ag = ag["rho_vac_in_M0_units"]
    g2d_exact = w_ref * math.sqrt((1.0 + 2.0 * alpha) / (2.0 * alpha))
    require_close(ag["g_2D_ref"], g2d_exact, 1e-11, "g_2D invariant at alpha=0.003095")
    require_close(ag["canonical_kinetic_coeff"], 0.5, 1e-15, "canonical kinetic coefficient 1/2")
    lam_ratio = ag["required_Lambda_UV_over_M0"]
    alpha_g_calc = (
        6.0 * math.pi * (g2d_exact ** 2) / ((hbar_dimless ** 2) * (lam_ratio ** 2) * rho_ag)
    ) * (1.0 - rho_ag / (1.0 + 2.0 * alpha))
    require_close(alpha_g_calc, c["alpha_G_exp"], 1e-50, "alpha_G exact pre-geometric formula")
    require_close(ag["alpha_G_recomputed"], c["alpha_G_exp"], 1e-50, "recorded alpha_G")
    require_close(ag["S_RG_ln_Lambda_UV_over_M0"], math.log(lam_ratio), 1e-13, "S_RG = ln(Lambda_UV / M_0)")
    mp_cond = ag["monopole_pair_condensate_nzm16"]
    require(mp_cond["n_zm_collective"] == 16, "monopole pair collective zero-mode count n_zm = 16")
    require_close(mp_cond["S_Landau_1loop_4D"], (3.0 * math.pi / 8.0) * alpha_em_inv, 1e-12, "4D 1-loop Landau pole (3*pi/8)*alpha_EM^-1")
    lb_pre = data["helical_electron_ring_and_drift"]["lattice_bianchi_loop_and_clock_window"]
    for cg_pt, seff_rec in (
        (lb_pre["clock_window_c_geom"][0], mp_cond["clock_window_S_eff"][0]),
        (lb_pre["midpoint_c_geom"], mp_cond["clock_midpoint_S_eff"]),
        (lb_pre["clock_window_c_geom"][1], mp_cond["clock_window_S_eff"][1]),
    ):
        sl_pt = cg_pt * alpha_em_inv
        seff_calc = 0.5 * sl_pt - (mp_cond["n_zm_collective"] / 4.0) * math.log(math.sqrt(sl_pt / (2.0 * math.pi)))
        require_close(seff_rec, seff_calc, 1e-12, f"monopole-pair S_eff at c_geom={cg_pt}")
    require(
        mp_cond["clock_window_S_eff"][0] < ag["S_RG_ln_Lambda_UV_over_M0"] < mp_cond["clock_window_S_eff"][1],
        "8A clock window S_eff [49.27, 50.00] must strictly bracket S_RG = 49.49",
    )

    # 2. Helical H = 0 electron vortex ring exact g = 2 identity, 1-loop radiative floor, and clock window
    er = data["helical_electron_ring_and_drift"]
    require(er["frozen_prediction_doi"] == "10.5281/zenodo.24918345", "missing frozen prediction DOI in v3 JSON")
    vp = er["exact_g2_virial_point"]
    require(vp["m_azimuthal"] == 1 and vp["D_min"] > 0.99, "electron ring D_min or m_azimuthal invalid")
    # Pointwise radial cancellation: (dL/dA_phi)/(dL/dA_0) = -m/(omega*rho) => mu_z/q_e = m/(2*omega)
    for rho_probe in (0.35, 1.0, 2.38515583):
        current_ratio = -vp["m_azimuthal"] / (vp["omega"] * rho_probe)
        pointwise_mu_over_q = -0.5 * rho_probe * current_ratio
        require_close(pointwise_mu_over_q, vp["m_azimuthal"] / (2.0 * vp["omega"]), 1e-15, "radial rho cancellation in mu_z")
    require_close(vp["Q_ax"] / hbar_dimless, 0.5, 1e-11, "single-quantum I_ring / hbar = 0.5")
    require_close(vp["I_ring_over_hbar"], 0.5, 1e-11, "recorded I_ring / hbar = 0.5")
    require_close(vp["W_tot"] - vp["omega"] * vp["Q_ax"], -vp["L_tot"], 1e-11, "Legendre identity W - omega*Q = -L")
    require_close((vp["omega"] * vp["Q_ax"]) / vp["W_tot"], 0.5, 1e-11, "virial equipartition eta_vir = 0.5")
    g_recomp = 1.0 + (-vp["L_tot"]) / (vp["omega"] * vp["Q_ax"])
    require_close(g_recomp, 2.0, 1e-11, "exact Dirac g = 1 + (-L)/(omega*Q) = 2")
    require_close(vp["g_exact"], 2.0, 1e-11, "recorded g_exact = 2.0000000")
    require_close(vp["K_tot_MR"], vp["W_tot"] * vp["R_eff"], 1e-13, "K_tot = W_tot * R_eff")
    require_close(vp["K_kin_omQR"], vp["omega"] * vp["Q_ax"] * vp["R_eff"], 1e-13, "K_kin = omega * Q_ax * R_eff")

    rf = er["radiative_1loop_floor"]
    b_cw_std = (2.0 * (alpha_em ** 4)) / (64.0 * (math.pi ** 2))
    b_cw_hbar = hbar_dimless * b_cw_std
    ln_ratio = math.log(8.0 * 193.0 / 1.616e-20)
    require_close(rf["ln_8RC_over_ellPl"], ln_ratio, 1e-13, "ln(8*R_C / ell_Pl)")

    sb = rf["killed_static_bag_baseline"]
    require_close(sb["K_dimless"], 16.0 * (math.pi ** 2), 1e-12, "static bag K = 16*pi^2")
    require_close(sb["v_vol"], (4.0 * math.pi) / 3.0, 1e-14, "static bag sphere volume")
    require_close(sb["B_CW"], b_cw_std, 1e-23, "static bag B_CW")
    m_sb = (4.0 / 3.0) * (sb["K_dimless"] ** 0.75) * ((3.0 * sb["v_vol"] * sb["B_CW"]) ** 0.25)
    mu_sb = rf["W_H1_2D_ref"] / m_sb
    require_close(sb["mu_inf"], mu_sb, 1e-11, "killed static bag mu_inf = 104.68")
    require(mu_sb < c["mu_exp"], "static bag baseline must lie below 1836.15")

    mu_vals = []
    me_vals = []
    require(len(rf["ring_variants"]) == 4, "expected 4 1-loop ring floor variants")
    for var in rf["ring_variants"]:
        kv = var["K_dimless"]
        vv = var["v_vol"]
        bv = var["B_CW"]
        require(abs(bv - b_cw_std) < 1e-23 or abs(bv - b_cw_hbar) < 1e-23, f"unexpected B_CW in {var['label']}")
        r_star = (kv / (3.0 * vv * bv)) ** 0.25
        m_fl = (4.0 / 3.0) * (kv ** 0.75) * ((3.0 * vv * bv) ** 0.25)
        mu_inf = rf["W_H1_2D_ref"] / m_fl
        me_fl = c["m_p_MeV"] / mu_inf
        dk_em = (alpha_em * hbar_dimless / (2.0 * math.pi * kv)) * ln_ratio
        mu_em = mu_inf / ((1.0 + dk_em) ** 0.75)
        me_em = c["m_p_MeV"] / mu_em
        require_close(var["R_star_dimless"], r_star, 1e-10, f"R_star {var['label']}")
        require_close(var["M_floor_dimless"], m_fl, 1e-14, f"M_floor {var['label']}")
        require_close(var["mu_inf"], mu_inf, 1e-9, f"mu_inf {var['label']}")
        require_close(var["m_e_floor_MeV"], me_fl, 1e-13, f"m_e_floor {var['label']}")
        require_close(var["mu_inf_with_EM"], mu_em, 1e-9, f"mu_inf_with_EM {var['label']}")
        require_close(var["m_e_floor_with_EM_MeV"], me_em, 1e-13, f"m_e_floor_with_EM {var['label']}")
        require(mu_inf > c["mu_exp"] and mu_em > c["mu_exp"], f"ring floor must exceed 1836.15 in {var['label']}")
        require(me_fl < c["m_e_MeV"] and me_em < c["m_e_MeV"], f"ring floor mass must lie below m_e in {var['label']}")
        mu_vals.extend((mu_inf, mu_em))
        me_vals.extend((me_fl, me_em))

    require_close(rf["mu_inf_ring_bracket"][0], min(mu_vals), 1e-9, "mu_inf ring lower bracket 5446.84")
    require_close(rf["mu_inf_ring_bracket"][1], max(mu_vals), 1e-9, "mu_inf ring upper bracket 16811.66")
    require_close(rf["m_e_floor_ring_bracket_MeV"][0], min(me_vals), 1e-13, "m_e_floor lower bracket 0.0558 MeV")
    require_close(rf["m_e_floor_ring_bracket_MeV"][1], max(me_vals), 1e-13, "m_e_floor upper bracket 0.1723 MeV")

    lb = er["lattice_bianchi_loop_and_clock_window"]
    c_lo, c_hi = lb["clock_window_c_geom"]
    require(
        lb["c_geom_4x_1slice_lower"] < c_lo < lb["midpoint_c_geom"] < c_hi < lb["c_geom_closed_dipole_loop_upper"],
        "4D lattice Bianchi loop [0.7427, 0.8694] must strictly bracket clock window [0.8027, 0.8136]",
    )
    tau_p_s = c["hbar_MeV_s"] / c["m_p_MeV"]
    mu_cons = rf["ring_variants"][0]["mu_inf_with_EM"]
    fac_1m = 1.0 - ((c["mu_exp"] / mu_cons) ** 4)
    beta_t0 = ((mu_cons / c["mu_exp"]) ** 4) - 1.0
    for cg, expected_rate in (
        (c_lo, lb["clock_window_dmu_over_mu_yr"][1]),
        (lb["midpoint_c_geom"], lb["midpoint_dmu_over_mu_yr"]),
        (c_hi, lb["clock_window_dmu_over_mu_yr"][0]),
    ):
        tau_mem_yr = (tau_p_s / c["sec_per_yr"]) * math.exp(cg * alpha_em_inv)
        rate_yr = (0.25 / tau_mem_yr) * fac_1m
        require(rate_yr > 0.0, "present-epoch drift dot(mu)/mu must be strictly positive")
        require_close(rate_yr, expected_rate, 1e-28, f"clock drift rate at c_geom={cg}")
    tau_mid_yr = (tau_p_s / c["sec_per_yr"]) * math.exp(lb["midpoint_c_geom"] * alpha_em_inv)
    dtau_z25 = c["t0_yr"] - (c["t0_yr"] / 3.5)
    mu_z25 = mu_cons / ((1.0 + beta_t0 * math.exp(dtau_z25 / tau_mid_yr)) ** 0.25)
    dmu_z25 = (mu_z25 - c["mu_exp"]) / c["mu_exp"]
    require_close(lb["midpoint_Delta_mu_over_mu_z2p5"], dmu_z25, 1e-17, "quasar lookback shift at z=2.5")

    # 3. Proton PRad form factor, 3-body Sargent-Fermi neutron lifetime, and 3D polarized deuteron
    pnd = data["proton_neutron_and_3d_deuteron"]
    pr = pnd["proton_H1_and_axial_inertia"]
    require(20.15 < pr["E_H1_polished"] < pr["E_H1_48x34"] < 20.30, "H=1 energy bounds violated")
    require_close(pr["r_p_hopf_slope_fm"], pr["r_p_PRad_exp_fm"], 1e-3, "PRad proton charge radius match")
    require(pr["max_FF_diff_vs_PRad_0p001_0p06_GeV2"] < 0.01, "PRad form-factor max discrepancy >= 1%")
    require(0.16 < pr["I3_axial_dipole_tail"] < 0.17, "finite axial inertia I_3 out of range")
    require_close(
        pr["Delta_E_isorot_15Rp_MeV"] + pr["dm_EM_MeV"],
        pr["dm_np_2D_relaxed_15Rp_MeV"],
        1e-12,
        "2D isorotational + EM neutron-proton splitting balance",
    )
    py1 = pr["one_scale_coulomb_hopf_peierls_yoccoz"]
    r_intr_calc = math.sqrt((py1["r_rms_coulomb_hopf"] ** 2) - (py1["R_CM_coherent"] ** 2))
    xi_py_calc = py1["M_PY_relativistic"] * r_intr_calc / hbar_dimless
    beta_z4_calc = -hbar_dimless / (6.0 * (math.pi ** 2))
    z4_rat_calc = 1.0 + beta_z4_calc * math.log(c["m_p_MeV"] / c["m_e_MeV"])
    xi_z4_calc = xi_py_calc * z4_rat_calc
    rp_z4_calc = pr["r_p_PRad_exp_fm"] * (xi_z4_calc / py1["Xi_p_exp"])
    require_close(py1["Z4_ratio_Mp_over_me"], z4_rat_calc, 1e-12, "1-loop Z4(M_p)/Z4(m_e) ratio")
    require_close(py1["Xi_p_1sc_PY"], xi_py_calc, 1e-12, "1-scale Peierls-Yoccoz Xi_p = 4.4827")
    require_close(py1["Xi_p_1sc_PY_Z4"], xi_z4_calc, 1e-12, "1-scale PY + Z4 Xi_p = 4.2740")
    require_close(py1["R_p_1sc_PY_Z4_fm"], rp_z4_calc, 1e-12, "1-scale PY + Z4 R_p = 0.8989 fm")
    require(py1["max_FF_diff_coulomb_hopf_vs_PRad_pct"] < 0.60, "Coulomb-gauge Hopf PRad form factor < 0.6%")

    hyb = pr["hybrid_waveguide_neutron_and_4d_bounce"]
    require(1.35 < hyb["dm_np_wg_hybrid_R1p6_MeV"] < 1.55, "waveguide hybrid Delta m_np near 1.47 MeV")
    require(1.57 < hyb["S_pinch_4D_grid3"] < 2.371 < hyb["S_pinch_4D_Richardson"], "4D Euclidean pinch action brackets 2.371")
    require(
        hyb["tau_n_end2end_CC_bracket_s"][0] < c["tau_n_exp_s"] < hyb["tau_n_end2end_CC_bracket_s"][1],
        "end-to-end 4D bounce neutron lifetime bracket must enclose 878.4 s",
    )

    nf = pnd["neutron_3body_sargent_fermi_lifetime"]
    xi0 = c["dm_np_exp_MeV"] / c["m_e_MeV"]
    require_close(nf["xi0_exp"], xi0, 1e-13, "beta-decay endpoint xi_0 = dm_np / m_e")
    f_exact = exact_sargent_fermi(xi0)
    u_max = math.acosh(xi0)
    f_simpson = simpson_integrate(
        lambda u: math.cosh(u) * (math.sinh(u) ** 2) * ((xi0 - math.cosh(u)) ** 2),
        0.0,
        u_max,
        3000,
    )
    require_close(nf["f_Fermi_bare"], f_exact, 1e-13, "closed-form 3-body Fermi integral")
    require_close(f_simpson, f_exact, 1e-11, "Simpson vs closed-form 3-body Fermi integral")

    def coulomb_fermi_u_integrand(u):
        if u <= 1e-14:
            return 0.0
        ch = math.cosh(u)
        sh = math.sinh(u)
        arg = 2.0 * math.pi * alpha_em * ch / sh
        denom = -math.expm1(-arg) if arg < 50.0 else 1.0
        return (arg / denom) * ch * (sh ** 2) * ((xi0 - ch) ** 2)

    f_coul_simpson = simpson_integrate(coulomb_fermi_u_integrand, 0.0, u_max, 3000)
    require_close(nf["f_Fermi_Coulomb"], f_coul_simpson, 1e-10, "Coulomb-corrected 3-body Fermi integral")
    me_mp_5 = (c["m_e_MeV"] / c["m_p_MeV"]) ** 5
    require_close(nf["me_over_Mp_5"], me_mp_5, 1e-29, "(m_e / M_p)^5 kinematic factor")
    tau0_bare = c["hbar_MeV_s"] / ((c["m_p_MeV"] / (2.0 * (math.pi ** 3))) * me_mp_5 * f_exact)
    tau0_coul = c["hbar_MeV_s"] / ((c["m_p_MeV"] / (2.0 * (math.pi ** 3))) * me_mp_5 * nf["f_Fermi_Coulomb"])
    require_close(nf["tau0_bare_s"], tau0_bare, 1e-18, "bare 3-body phase-space timescale tau_0")
    require_close(nf["tau0_Coulomb_s"], tau0_coul, 1e-18, "Coulomb 3-body phase-space timescale tau_0")
    require_close(nf["S_pinch_pi_over_2"], 0.5 * math.pi, 1e-15, "Euclidean neck-pinch action pi/2")
    s_tot = nf["S_WKB_l1_nonlinear"] + nf["S_WKB_l3_nonlinear"] + nf["S_pinch_pi_over_2"]
    require_close(nf["S_total_nonlinear"], s_tot, 1e-13, "total fission WKB + pinch action S = 9.808")
    s_req = 0.5 * math.log(c["tau_n_exp_s"] / tau0_coul)
    require_close(nf["S_required_for_878p4s"], s_req, 1e-13, "required action S_req = 10.608 for 878.4 s")
    tau_n_calc = tau0_coul * math.exp(2.0 * s_tot)
    require_close(nf["tau_n_nonlinear_s"], tau_n_calc, 1e-10, "3-body fission neutron lifetime 177.2 s")

    deut = pnd["deuteron_3D_two_center_and_coupled_SD"]
    pw = deut["pkg156_constrained_pair_well_chi_pi_over_2"]
    require(pw["d_over_R1_bracket"] == [2.8, 3.55], "Pkg156 pair minimum separation bracket mismatch")
    require(0.0213 < pw["well_depth_fraction_of_2E1_bracket"][0] < pw["well_depth_fraction_of_2E1_bracket"][1] < 0.0219, "Pkg156 pair well depth mismatch")
    pots = deut["relaxed_3D_orientational_potentials"]
    require([r["d_over_Rp"] for r in pots] == [2.0, 2.5, 3.5, 5.0], "3D deuteron potential grid mismatch")
    for row in pots:
        vc_calc = (row["V_par_MeV"] + 2.0 * row["V_perp_MeV"]) / 3.0
        vt_calc = (row["V_par_MeV"] - row["V_perp_MeV"]) / 3.0
        require_close(row["V_C_MeV"], vc_calc, 1e-12, f"V_C decomposition at d/Rp={row['d_over_Rp']}")
        require_close(row["V_T_MeV"], vt_calc, 1e-12, f"V_T decomposition at d/Rp={row['d_over_Rp']}")
        require(row["V_T_MeV"] < 0.0, f"V_T must be negative (prolate tensor channel) for d/Rp={row['d_over_Rp']} >= 2")
    dip_ratio = pots[-1]["V_par_MeV"] / pots[-1]["V_perp_MeV"]
    require_close(deut["asymptotic_dipole_ratio_Vpar_over_Vperp_at_5Rp"], dip_ratio, 1e-13, "dipole ratio V_par/V_perp at 5 R_p")
    require(-2.05 < dip_ratio < -1.85, f"3D asymptotic dipole ratio {dip_ratio} not near -2")

    sd = deut["coupled_3S1_3D1_observables"]
    require_close(sd["B_d_MeV"], 2.224575, 1e-6, "coupled (3S1, 3D1) deuteron binding energy")
    require(sd["S_wave_only_same_VC_MeV"] < 0.0, "pure S-wave channel without tensor coupling must be unbound")
    require_close(
        sd["B_d_MeV"] - sd["S_wave_only_same_VC_MeV"],
        sd["tensor_binding_boost_MeV"],
        1e-12,
        "tensor binding boost B_d - B_S",
    )
    require(2.0 < sd["r_d_charge_fm"] < 2.2, "deuteron charge radius out of physical corridor")
    require(4.0 < sd["P_D_pct"] < 8.0, "deuteron D-state probability out of physical corridor")
    require(sd["Q_d_fm2"] > 0.30, "deuteron quadrupole moment Q_d must be strictly positive (prolate)")
    w2_over_20 = (math.sqrt(8.0) / 20.0) * sd["uw_integral_fm2"] - sd["Q_d_fm2"]
    require(w2_over_20 > 0.02, "quadrupole D-wave norm subtraction (1/20)*int r^2 w^2 dr must be positive")


def verify_repo_hygiene(repo_root):
    required_files = ("README.md", "CONTRIBUTING.md", "CREDITS.md", "CITATION.cff", "LICENSE")
    for name in required_files:
        path = repo_root / name
        require(path.is_file() and path.stat().st_size > 0, f"Missing or empty required file: {name}")

    readme_text = (repo_root / "README.md").read_text(encoding="utf-8")
    credits_text = (repo_root / "CREDITS.md").read_text(encoding="utf-8")
    citation_text = (repo_root / "CITATION.cff").read_text(encoding="utf-8")

    # Concept DOIs & Paper XL..XLIII / Frozen Prediction DOI check
    for doi in CONCEPT_DOIS:
        require(doi in readme_text, f"README.md missing Concept DOI {doi}")
    for live_doi, label in (
        ("10.5281/zenodo.24867801", "Paper XL"),
        ("10.5281/zenodo.24872398", "Paper XLI"),
        ("10.5281/zenodo.24889253", "Paper XLII"),
        ("10.5281/zenodo.24906868", "Paper XLIII"),
        ("10.5281/zenodo.24918345", "Frozen Prediction"),
        ("10.5281/zenodo.24933358", "Paper XLIV"),
        ("10.5281/zenodo.24945848", "Mercury 1PN Capsule v1.1"),
        ("10.5281/zenodo.24968799", "Paper XLV"),
        ("10.5281/zenodo.24976562", "Paper XLVI"),
    ):
        require(live_doi in readme_text, f"README.md missing {label} DOI {live_doi}")
        require(live_doi in citation_text, f"CITATION.cff missing {label} DOI {live_doi}")
    require("10.5281/zenodo.24933358" in credits_text, "CREDITS.md missing Paper XLIV DOI")
    require("10.5281/zenodo.24793340" in citation_text, "CITATION.cff missing primary Concept DOI")
    require("10.5281/zenodo.24793340" in credits_text, "CREDITS.md missing primary Concept DOI")
    require("0009-0006-5973-0085" in readme_text and "0009-0006-5973-0085" in citation_text, "ORCID missing")
    require(GITHUB_URL in readme_text, f"README.md missing GitHub URL {GITHUB_URL}")
    require(ZENODO_ORCID_URL in readme_text, f"README.md missing Zenodo ORCID URL {ZENODO_ORCID_URL}")
    require(GITHUB_URL in citation_text, f"CITATION.cff missing GitHub URL {GITHUB_URL}")
    require(GITHUB_URL in credits_text and ZENODO_ORCID_URL in credits_text, "CREDITS.md missing bidirectional URLs")
    require("General Relativity Docking Scoreboard" in readme_text, "README.md missing General Relativity Docking Scoreboard")

    markdown = {"README.md": readme_text, "CONTRIBUTING.md": (repo_root / "CONTRIBUTING.md").read_text(),
                "CREDITS.md": credits_text}
    for doc_name in EXPECTED_DOCS:
        relative_path = f"docs/{doc_name}"
        doc_path = repo_root / relative_path
        require(doc_path.is_file() and doc_path.stat().st_size > 0, f"Missing doc: {relative_path}")
        doc_text = doc_path.read_text(encoding="utf-8")
        require(GITHUB_URL in doc_text, f"{relative_path} missing GitHub URL {GITHUB_URL}")
        require(ZENODO_ORCID_URL in doc_text, f"{relative_path} missing Zenodo ORCID URL {ZENODO_ORCID_URL}")
        markdown[relative_path] = doc_text

    for relative_path, doc_text in markdown.items():
        doc_dir = (repo_root / relative_path).parent
        for match in re.finditer(r"\]\(([^\s)]+)\)", doc_text):
            target = match.group(1).partition("#")[0]
            if target and ":" not in target:
                require((doc_dir / target).exists(), f"{relative_path}: missing local link {target}")

    # Verify Hero Preview PNG (2560x1280)
    hero_png = repo_root / HERO
    require(hero_png.is_file() and hero_png.stat().st_size > 10000, "Missing or empty assets/hero_preview_determinantal_s2.png")
    hdr = hero_png.read_bytes()[:24]
    require(hdr[:8] == b"\x89PNG\r\n\x1a\n", "Hero preview is not a valid PNG")
    w_px = int.from_bytes(hdr[16:20], "big")
    h_px = int.from_bytes(hdr[20:24], "big")
    require((w_px, h_px) == (2560, 1280), f"Hero preview dimensions {(w_px, h_px)} != (2560, 1280)")
    require("assets/hero_preview_determinantal_s2.png" in readme_text, "README.md missing hero preview embed")
    require("Talk With Your Own AI" in readme_text, "README.md missing AI exploration guide section")
    require("12-Sector Internal Audit Scoreboard" in readme_text, "README.md missing 12-Sector Internal Audit Scoreboard")
    for sector_idx in range(1, 13):
        require(f"| {sector_idx} |" in readme_text, f"README.md missing audit sector row {sector_idx}")
    verbatim_math_re = re.compile(r"\$`([^`\n]+?)`\$")
    bare_math_re = re.compile(r"(?<!\\)\$(?!\$)([^$\n]+?)(?<!\\)\$")
    hyphen_math_re = re.compile(r"[A-Za-z0-9-]-\$")
    italic_math_re = re.compile(r"(?<!\*)\*\$|\$\*(?!\*)")
    unescaped_delim_re = re.compile(r"\\(?:bigl|Bigl|biggl|Biggl|bigr|Bigr|biggr|Biggr|left|right)\s*[{}]")
    double_underscore_re = re.compile(r"[A-Za-z]__")
    scout_word_re = re.compile(r"\bscout\b", re.IGNORECASE)
    forbidden_nicknames_re = re.compile(
        r"(?:\u0420\u0430\u0437\u0432\u0435\u0434\u0447\u0438\u043a|\u0421\u0442\u0443\u0434\u0435\u043d\u0442|\u0410\u0441\u043f\u0438\u0440\u0430\u043d\u0442|\u0422\u0440\u0435\u0442\u0438\u0439|Experimenter\s*3|s2-aspirant)",
        re.IGNORECASE,
    )
    scout_hashes = ("fa32127d1", "991c94e3f", "022c697e0", "6c2417ea0", "a40e37be9", "2326af1de")

    audited_md = {"README.md": readme_text, **{f"docs/{name}": markdown[f"docs/{name}"] for name in EXPECTED_DOCS}}
    for rel_path, md_text in audited_md.items():
        require(r"\operatorname" not in md_text, f"{rel_path}: forbidden \\operatorname macro")
        require(unescaped_delim_re.search(md_text) is None, f"{rel_path}: unescaped brace after delimiter sizing macro")
        require("$0" not in md_text, f"{rel_path}: unescaped $0 currency string")
        require(scout_word_re.search(md_text) is None, f"{rel_path}: forbidden Scout reference")
        require(forbidden_nicknames_re.search(md_text) is None, f"{rel_path}: forbidden internal colleague nickname")
        for h in scout_hashes:
            require(h not in md_text, f"{rel_path}: forbidden Scout commit hash {h}")
        in_code = False
        in_math_fence = False
        for lineno, raw_line in enumerate(md_text.splitlines(), 1):
            stripped = raw_line.strip()
            if stripped.startswith("```"):
                if not in_code:
                    in_code = True
                    in_math_fence = stripped.startswith("```math")
                else:
                    in_code = False
                    in_math_fence = False
                continue
            if in_code:
                if in_math_fence:
                    require(double_underscore_re.search(raw_line) is None, f"{rel_path}: double underscore in math block at line {lineno}")
                continue
            require("$$" not in raw_line, f"{rel_path}: bare $$ display math at line {lineno} (use ```math fenced block)")
            require(hyphen_math_re.search(raw_line) is None, f"{rel_path}: hyphen-attached math prefix at line {lineno}")
            require(italic_math_re.search(raw_line) is None, f"{rel_path}: italic-math *$ or $* collision at line {lineno}")
            for m in verbatim_math_re.finditer(raw_line):
                require(double_underscore_re.search(m.group(1)) is None, f"{rel_path}: double underscore in inline math at line {lineno}")
            if stripped.startswith("|") and stripped.endswith("|"):
                for m in verbatim_math_re.finditer(raw_line):
                    require("|" not in m.group(1), f"{rel_path} raw pipe in table math at line {lineno}: {m.group(0)}")
                no_verbatim = verbatim_math_re.sub("", raw_line)
                for m in bare_math_re.finditer(no_verbatim):
                    require("|" not in m.group(1), f"{rel_path} raw pipe in table math at line {lineno}: {m.group(0)}")

    for data_name in DATA_FILES:
        data_txt = (repo_root / "data" / data_name).read_text(encoding="utf-8")
        require(scout_word_re.search(data_txt) is None, f"data/{data_name}: forbidden Scout reference")
        require(forbidden_nicknames_re.search(data_txt) is None, f"data/{data_name}: forbidden internal colleague nickname")

    # Scan release text files, excluding Git metadata and local environment files.
    text_suffixes = {".md", ".json", ".cff", ".py", ".txt", ".yml", ""}
    scanned = 0
    for name in RELEASE_FILES:
        path = repo_root / name
        if path.suffix.lower() not in text_suffixes:
            continue
        content = path.read_text(encoding="utf-8")
        match = EMAIL_RE.search(content)
        require(match is None, f"Email address found in {path.relative_to(repo_root)}: {match.group(0) if match else ''}")
        scanned += 1

    return len(EXPECTED_DOCS), scanned


def verify_manifest(repo_root):
    manifest = repo_root / "SHA256SUMS"
    seen = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  (\S+)", line)
        require(match is not None, f"Malformed checksum entry: {line!r}")
        digest, name = match.groups()
        require(name in RELEASE_FILES and name not in seen, f"Unexpected or duplicate checksum entry: {name}")
        path = repo_root / name
        require(path.is_file() and not path.is_symlink(), f"Missing or nonregular release file: {name}")
        require(hashlib.sha256(path.read_bytes()).hexdigest() == digest, f"SHA-256 mismatch: {name}")
        seen.add(name)
    require(seen == set(RELEASE_FILES), "Checksum manifest does not cover the full release")


def run_all_checks(repo_root):
    audit_zero_asserts(repo_root / "verify_all.py")
    docs_checked, files_scanned = verify_repo_hygiene(repo_root)
    data_dir = repo_root / "data"
    verify_sheet_dataset(data_dir)
    verify_one_eighteenth_dataset(data_dir)
    verify_milne_dataset(data_dir)
    verify_trapped_cones_dataset(data_dir)
    verify_unified_v3_dataset(data_dir)
    verify_manifest(repo_root)
    return docs_checked, files_scanned


def mutate_json(path, transform):
    data = json.loads(path.read_text(encoding="utf-8"))
    transform(data)
    path.write_text(json.dumps(data, indent=2), encoding="utf-8")


def halve_crossing_delays(data):
    for run in data["barbashov_chernikov_crossing_delay_alpha0"]["runs"]:
        run["exact_delay"] *= 0.5
        run["measured_delay"] *= 0.5


def run_tamper_self_tests(repo_root):
    sheet, stored, milne, trapped, unified_v3 = (f"data/{name}" for name in DATA_FILES)
    fake_email = "fake.user" + chr(64) + "example.org"
    probes = (
        ("crossed_wave_null", "crossed-wave null p0",
         lambda d: mutate_json(d / trapped, lambda x: x["crossed_wave_quadratic_null"].__setitem__("p0", 1.56))),
        ("email_injection", "Email address found",
         lambda d: (d / "CREDITS.md").write_text((d / "CREDITS.md").read_text() + "\n" + fake_email)),
        ("concept_doi", "missing Concept DOI",
         lambda d: (d / "README.md").write_text((d / "README.md").read_text().replace("24793340", "99999999"))),
        ("virial_ceiling", "GL(3) upper bound",
         lambda d: mutate_json(d / stored, lambda x: x["corotating_gl3_tensor_virial_fa32127d1"].__setitem__("exact_upper_bound", 0.35))),
        ("missing_docs", "Missing doc:",
         lambda d: shutil.rmtree(d / "docs")),
        ("missing_figure", "missing local link",
         lambda d: (d / FIGURES[0]).unlink()),
        ("empty_impedance", "impedance grid is incomplete",
         lambda d: mutate_json(d / sheet, lambda x: x["exact_impedance_alpha0"].clear())),
        ("changed_sparc", "SPARC 123 total sqrt median",
         lambda d: mutate_json(d / sheet, lambda x: x["sparc_blind_5fold_cv_fa32127d1"]["cohorts"]["123"]["total"].__setitem__("M_bar_sqrt", 0.01))),
        ("rescaled_delays", "crossing delay from profile",
         lambda d: mutate_json(d / milne, halve_crossing_delays)),
        ("v3_pregeom_ppn_gamma", "eps_eta=0 D0s/D2 = -1/2",
         lambda d: mutate_json(d / unified_v3, lambda x: x["pregeometric_emergent_metric"]["epsilon_eta_0_pregeometric_tdiff"]["samples"][0].__setitem__("transverse_residue_ratio_D0s_over_D2", -0.25))),
        ("v3_electron_g2", "recorded g_exact = 2.0000000",
         lambda d: mutate_json(d / unified_v3, lambda x: x["helical_electron_ring_and_drift"]["exact_g2_virial_point"].__setitem__("g_exact", 1.5))),
        ("v3_sargent_fermi", "closed-form 3-body Fermi integral",
         lambda d: mutate_json(d / unified_v3, lambda x: x["proton_neutron_and_3d_deuteron"]["neutron_3body_sargent_fermi_lifetime"].__setitem__("f_Fermi_bare", 2.5))),
        ("v3_deuteron_quadrupole", "deuteron quadrupole moment Q_d must be strictly positive",
         lambda d: mutate_json(d / unified_v3, lambda x: x["proton_neutron_and_3d_deuteron"]["deuteron_3D_two_center_and_coupled_SD"]["coupled_3S1_3D1_observables"].__setitem__("Q_d_fm2", -0.1))),
        ("changed_readme_number", "SHA-256 mismatch: README.md",
         lambda d: (d / "README.md").write_text((d / "README.md").read_text().replace("0.07556", "9.99999"))),
    )
    for name, reason, mutate in probes:
        with tempfile.TemporaryDirectory(prefix="det_s2_tamper_") as tmp:
            replica = pathlib.Path(tmp)
            for relative_path in (*RELEASE_FILES, "SHA256SUMS"):
                destination = replica / relative_path
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(repo_root / relative_path, destination)
            mutate(replica)
            try:
                run_all_checks(replica)
            except RuntimeError as exc:
                require(reason in str(exc), f"Unexpected error for {name}: {exc}")
                print(f"TAMPER PROBE [{name}]: REJECTED -> {exc}")
            else:
                raise RuntimeError(f"TAMPER SELF-TEST FAILED: {name} was not rejected")
    return len(probes)


def main(argv):
    repo_root = pathlib.Path(__file__).resolve().parent
    docs_checked, files_scanned = run_all_checks(repo_root)
    print(
        f"PASS: {len(RELEASE_FILES)} SHA-256 entries, selected numerical and formula checks "
        f"for {len(DATA_FILES)} benchmark summaries, zero-assert AST audit, DOI text references, "
        f"and local links ({files_scanned} text files scanned, {docs_checked} docs checked)."
    )
    if "--self-test-tamper" in argv:
        probes = run_tamper_self_tests(repo_root)
        print(f"PASS: All {probes}/{probes} tamper-detection probes rejected as expected.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
