#!/usr/bin/env python3
"""Zero-assert standalone verifier for the Frozen Proton-to-Electron Mass-Ratio Drift Prediction.

Runs identically under `PYTHONDONTWRITEBYTECODE=1 python3 -B -O` with ZERO `ast.Assert`
statements and Python standard library only.
"""

from __future__ import annotations

import ast
import hashlib
import json
import math
import pathlib
import re
import sys

DOSSIER_NAME = "FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md"
CERT_NAME = "prediction_certificate.json"
SHA_NAME = "SHA256SUMS_PREDICTION.txt"
SCRIPT_NAME = "verify_frozen_prediction.py"
EMAIL_RE = re.compile(rf"[A-Za-z0-9._%+\-]+{chr(64)}[A-Za-z0-9.\-]+\.[A-Za-z]{{2,}}")


class PredictionError(RuntimeError):
    """Raised when a verification check fails."""


def check_true(cond: bool, msg: str) -> None:
    if not cond:
        raise PredictionError(msg)


def check_close(actual: float, expected: float, tol: float, label: str) -> None:
    if not (math.isfinite(actual) and math.isfinite(expected)):
        raise PredictionError(f"{label}: non-finite")
    if abs(actual - expected) > tol:
        raise PredictionError(f"{label}: actual={actual} expected={expected} tol={tol}")


def compute_prediction() -> dict[str, object]:
    alpha_inv = 137.035999177
    mp_GeV = 0.938272088
    me_GeV = 0.00051099895000
    delta_mnp_MeV = 1.29333236
    hbar_GeV_s = 6.582119569e-25
    sec_per_yr = 365.25 * 86400.0
    t0_yr = 13.8e9
    t0_s = t0_yr * sec_per_yr
    lookback_z2p5_yr = 11.0e9
    W4_0 = 0.15493339023105757

    tau_p_s = hbar_GeV_s / mp_GeV
    mu_exp = mp_GeV / me_GeV
    mu_H_threshold = (mp_GeV * 1000.0) / delta_mnp_MeV

    E_cl_3d = 272.4
    g_lo, g_hi = 294.90148324840703, 297.1326110026065

    def mp_over_lambda(g_val: float) -> float:
        return (g_val / (4.0 * math.sqrt(math.pi))) * math.sqrt(W4_0 * alpha_inv)

    Mp_Lam_3d = mp_over_lambda(E_cl_3d)
    Mp_Lam_lo = mp_over_lambda(g_lo)
    Mp_Lam_hi = mp_over_lambda(g_hi)

    mu_1loop_3d = (E_cl_3d / (8.0 * math.pi * math.sqrt(3.0))) * alpha_inv
    mu_CW_3d = Mp_Lam_3d / math.sqrt(3.0 / (2.0 * math.pi * alpha_inv))

    S_mon = (math.pi / 4.0) * alpha_inv
    exp_S = math.exp(S_mon)
    K_det_zero_mode = math.sqrt(S_mon / (2.0 * math.pi))

    def rate_yr_inv(mp_lam: float, k_det: float) -> float:
        tau_uv = mp_lam * tau_p_s
        tau_mem = tau_uv * exp_S
        return k_det * sec_per_yr / tau_mem

    rate_bare_hi = rate_yr_inv(Mp_Lam_3d, 1.0)
    rate_bare_lo = rate_yr_inv(Mp_Lam_hi, 1.0)
    rate_zm_hi = rate_yr_inv(Mp_Lam_3d, K_det_zero_mode)
    rate_zm_lo = rate_yr_inv(Mp_Lam_hi, K_det_zero_mode)

    shift_z2p5_lo = -rate_bare_lo * lookback_z2p5_yr
    shift_z2p5_hi = -rate_zm_hi * lookback_z2p5_yr

    a_today = 1.0e-5
    drift_rotor_yr = 2.0 * (1.0 / 12.0) * (a_today ** 2) / t0_yr

    return {
        "timestamp_utc": "2026-12-06T20:31Z",
        "author": "Zuikov, Vladimir",
        "orcid": "0009-0006-5973-0085",
        "codata_inputs": {
            "alpha_EM_inv": alpha_inv,
            "m_p_GeV": mp_GeV,
            "tau_p_s": tau_p_s,
            "mu_lab": mu_exp,
            "mu_hydrogen_threshold": mu_H_threshold,
            "W4_0": W4_0,
        },
        "scales": {
            "M_p_over_Lambda_UV_3d_relaxed": Mp_Lam_3d,
            "M_p_over_Lambda_UV_variational_range": [Mp_Lam_lo, Mp_Lam_hi],
            "mu_radiative_corridor": [mu_1loop_3d, mu_CW_3d],
            "S_mon_1x1": S_mon,
            "K_det_1_zero_mode": K_det_zero_mode,
        },
        "channel_A_space_memory_instanton": {
            "sign_today": "+1 (electron loses residual mass, mu = m_p/m_e increases)",
            "sign_past_z_gt_0": "-1 (Delta mu / mu < 0 at z > 0)",
            "bare_rate_yr_inv_range": [rate_bare_lo, rate_bare_hi],
            "zero_mode_rate_yr_inv_range": [rate_zm_lo, rate_zm_hi],
            "combined_falsifiable_band_yr_inv": [rate_bare_lo, rate_zm_hi],
            "molecular_vib_over_el_drift_yr_inv": [-0.5 * rate_zm_hi, -0.5 * rate_bare_lo],
            "quasar_z2p5_delta_mu_over_mu_range": [shift_z2p5_hi, shift_z2p5_lo],
        },
        "channel_B_classical_milne_rotor_floor": {
            "a_today_upper": a_today,
            "max_drift_yr_inv": drift_rotor_yr,
        },
    }


def main() -> int:
    script_path = pathlib.Path(__file__).resolve()
    base = script_path.parent

    tree = ast.parse(script_path.read_text(encoding="utf-8"), filename=str(script_path))
    asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
    check_true(len(asserts) == 0, f"Forbidden ast.Assert at lines {asserts}")

    cert = compute_prediction()
    check_close(cert["codata_inputs"]["mu_hydrogen_threshold"], 725.47, 0.1, "mu_hydrogen_threshold")
    check_close(cert["scales"]["M_p_over_Lambda_UV_3d_relaxed"], 177.036, 1e-3, "Mp_Lam_3d")
    check_close(cert["scales"]["mu_radiative_corridor"][0], 857.514, 1e-2, "mu_1loop_3d")
    check_close(cert["scales"]["mu_radiative_corridor"][1], 2999.2, 1.0, "mu_CW_3d")
    check_close(cert["scales"]["S_mon_1x1"], 107.627822, 1e-5, "S_mon_1x1")
    check_close(cert["channel_A_space_memory_instanton"]["bare_rate_yr_inv_range"][0], 4.218e-18, 2e-20, "bare_lo")
    check_close(cert["channel_A_space_memory_instanton"]["bare_rate_yr_inv_range"][1], 4.601e-18, 2e-20, "bare_hi")
    check_close(cert["channel_A_space_memory_instanton"]["zero_mode_rate_yr_inv_range"][0], 1.746e-17, 2e-19, "zm_lo")
    check_close(cert["channel_A_space_memory_instanton"]["zero_mode_rate_yr_inv_range"][1], 1.904e-17, 2e-19, "zm_hi")
    check_close(cert["channel_B_classical_milne_rotor_floor"]["max_drift_yr_inv"], 1.2077e-21, 1e-23, "rotor_floor")

    cert_path = base / CERT_NAME
    cert_bytes = (json.dumps(cert, indent=2) + "\n").encode("utf-8")
    if not cert_path.exists():
        cert_path.write_bytes(cert_bytes)
    else:
        check_true(cert_path.read_bytes() == cert_bytes, f"{CERT_NAME} differs from deterministic recomputation")

    for fn in (DOSSIER_NAME, CERT_NAME, SCRIPT_NAME):
        p = base / fn
        check_true(p.is_file(), f"Missing {fn}")
        txt = p.read_text(encoding="utf-8")
        check_true(len(EMAIL_RE.findall(txt)) == 0 and chr(64) not in txt, f"Forbidden email/at-sign in {fn}")

    sha_path = base / SHA_NAME
    if sha_path.is_file():
        for ln in sha_path.read_text(encoding="utf-8").splitlines():
            ln = ln.strip()
            if not ln:
                continue
            digest, fn = ln.split(None, 1)
            actual = hashlib.sha256((base / fn.strip()).read_bytes()).hexdigest()
            check_true(actual == digest, f"SHA-256 mismatch for {fn}")
        manifest_sha = hashlib.sha256(sha_path.read_bytes()).hexdigest()
    else:
        manifest_sha = "unsealed"

    print(
        f"PASS verify_frozen_prediction: ast_assert=0, "
        f"band_yr_inv=[{cert['channel_A_space_memory_instanton']['combined_falsifiable_band_yr_inv'][0]:.3e}, "
        f"{cert['channel_A_space_memory_instanton']['combined_falsifiable_band_yr_inv'][1]:.3e}], "
        f"z2p5=[{cert['channel_A_space_memory_instanton']['quasar_z2p5_delta_mu_over_mu_range'][0]:.3e}, "
        f"{cert['channel_A_space_memory_instanton']['quasar_z2p5_delta_mu_over_mu_range'][1]:.3e}], "
        f"manifest_sha256={manifest_sha}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
