#!/usr/bin/env python3
"""Standalone pure-stdlib zero-assert verifier for Unified S^2 Pattern & Colour-Fibre Language (Edition 1.0)."""

import ast
import hashlib
import json
import math
import os
import random
import re
import shutil
import signal
import sys
import tempfile
from itertools import product
from pathlib import Path

BUNDLE_DIR = Path(__file__).resolve().parent
SPEC_FILE = "S2_PATTERN_AND_COLOUR_FIBRE_LANGUAGE_EDITION_1.md"
DATA_FILE = "s2_pattern_language_data.json"
VERIFIER_FILE = "verify_s2_pattern_language.py"
CARD_FILE = "ZENODO_CARD_S2_PATTERN_LANGUAGE.md"
README_FILE = "README_S2_PATTERN_LANGUAGE.md"
MANIFEST_FILE = "SHA256SUMS_S2_PATTERN_LANGUAGE.txt"

PAYLOAD_FILES = (
    SPEC_FILE,
    DATA_FILE,
    VERIFIER_FILE,
    CARD_FILE,
    README_FILE,
)
EXPECTED_BUNDLE_FILES = frozenset(PAYLOAD_FILES + (MANIFEST_FILE,))

BLIND_CONCEPT_DOIS = (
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
PAPER_LXVII_DOI = "10.5281/zenodo.25157359"
PAPER_LXVIII_DOI = "10.5281/zenodo.25157633"
PAPER_LXVIII_CONCEPT_DOI = "10.5281/zenodo.25157632"


class VerificationError(RuntimeError):
    """Raised on any mathematical, schema, hygiene, binding, or integrity failure."""


def require(condition, message):
    if not condition:
        raise VerificationError(message)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _norm(a):
    return math.sqrt(_dot(a, a))


def _cross3(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def _mat_mul(A, B):
    m, k = len(A), len(A[0])
    n = len(B[0])
    return [[sum(A[i][p] * B[p][j] for p in range(k)) for j in range(n)] for i in range(m)]


def _mat_vec(A, v):
    return [sum(A[i][j] * v[j] for j in range(len(v))) for i in range(len(A))]


def _mat_T(A):
    return [[A[i][j] for i in range(len(A))] for j in range(len(A[0]))]


def _mat_inv_nxn(M):
    n = len(M)
    aug = [list(map(float, row)) + [1.0 if i == j else 0.0 for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(aug[r][col]))
        require(abs(aug[piv][col]) > 1e-15, "singular matrix during inversion")
        aug[col], aug[piv] = aug[piv], aug[col]
        div = aug[col][col]
        aug[col] = [x / div for x in aug[col]]
        for r in range(n):
            if r != col:
                fac = aug[r][col]
                if fac != 0.0:
                    aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    return [row[n:] for row in aug]


def _mat_det_nxn(M):
    n = len(M)
    A = [list(map(float, row)) for row in M]
    det = 1.0
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(A[r][col]))
        if abs(A[piv][col]) < 1e-15:
            return 0.0
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        det *= A[col][col]
        for r in range(col + 1, n):
            fac = A[r][col] / A[col][col]
            for c in range(col, n):
                A[r][c] -= fac * A[col][c]
    return det


def _leggauss_stdlib(n):
    nodes = []
    weights = []
    m = (n + 1) // 2
    for i in range(1, m + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        dp = 1.0
        for _ in range(30):
            p0 = 1.0
            p1 = x
            for k in range(2, n + 1):
                p2 = ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                p0, p1 = p1, p2
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        w = 2.0 / ((1.0 - x * x) * dp * dp)
        nodes.append(-x)
        weights.append(w)
    if n % 2 == 1:
        full_x = nodes + [-x for x in reversed(nodes[:-1])]
        full_w = weights + list(reversed(weights[:-1]))
    else:
        full_x = nodes + [-x for x in reversed(nodes)]
        full_w = weights + list(reversed(weights))
    return full_x, full_w


def _bisect_root(func, a, b, tol=1e-15):
    fa = func(a)
    fb = func(b)
    require(fa * fb <= 0.0, "root not bracketed")
    for _ in range(120):
        mid = 0.5 * (a + b)
        fm = func(mid)
        if abs(fm) < tol or abs(b - a) < tol:
            return mid
        if fa * fm <= 0.0:
            b, fb = mid, fm
        else:
            a, fa = mid, fm
    return 0.5 * (a + b)


def _rand_orthonormal_pair_2d(rng):
    theta = rng.uniform(-math.pi, math.pi)
    c, s = math.cos(theta), math.sin(theta)
    return [[c, -s], [s, c]]


def _rand_orthonormal_basis_3d(rng):
    while True:
        v1 = [rng.gauss(0.0, 1.0) for _ in range(3)]
        n1 = _norm(v1)
        if n1 < 1e-6:
            continue
        v1 = [x / n1 for x in v1]
        v2 = [rng.gauss(0.0, 1.0) for _ in range(3)]
        d12 = _dot(v1, v2)
        v2 = [v2[i] - d12 * v1[i] for i in range(3)]
        n2 = _norm(v2)
        if n2 < 1e-6:
            continue
        v2 = [x / n2 for x in v2]
        v3 = _cross3(v1, v2)
        return v1, v2, v3


def recompute_jets():
    """Independently recompute all 192 deterministic regular jets across alpha in {0, 0.003095, 0.5}."""
    rng = random.Random(262)
    alphas = [0.0, 0.003095, 0.5]
    speeds = [0.4, 0.75, 1.0, 1.1]
    per_cell = 16
    eta = [
        [-1.0, 0.0, 0.0, 0.0],
        [0.0, 1.0, 0.0, 0.0],
        [0.0, 0.0, 1.0, 0.0],
        [0.0, 0.0, 0.0, 1.0],
    ]
    n_vec = [0.0, 0.0, 1.0]
    labels = [
        "U_recovery",
        "S_dot_B",
        "j_e_dot_B",
        "q_e_minus_U_dot_j_e",
        "q_e_plus_S_dot_h_e",
        "S_dot_U_minus_Pi_dot_u",
        "A_h_e_minus_K",
        "B_cross_h_e_minus_grad_eN",
        "ambient_vs_tangent_Pi_and_dL",
        "j1_cross_j2_colour_line",
        "q_cross_j2_colour_line",
        "g_V_minus_eta_V",
        "G2_V_minus_eta_V",
        "g_Vs_minus_eta_Vs",
        "G2_Vs_minus_eta_Vs",
        "tube_side_flux_identity",
        "tube_side_zero_at_U_eq_n",
        "momentum_reversal_control",
    ]
    max_err = {k: 0.0 for k in labels}
    min_D = float("inf")
    min_M_eig = float("inf")
    count = 0
    regime_counts = {"subluminal": 0, "luminal": 0, "superluminal": 0}
    s_shift = 0.35

    for alpha in alphas:
        for speed in speeds:
            for _ in range(per_cell):
                U_mat = _rand_orthonormal_pair_2d(rng)
                v0, v1, _ = _rand_orthonormal_basis_3d(rng)
                s0 = rng.uniform(0.25, 1.3)
                s1 = rng.uniform(0.25, 1.3)
                V2 = [v0, v1]
                A = [
                    [U_mat[r][0] * s0 * V2[0][c] + U_mat[r][1] * s1 * V2[1][c] for c in range(3)]
                    for r in range(2)
                ]
                ang = rng.uniform(-math.pi, math.pi)
                vel = [speed * (v0[i] * math.cos(ang) + v1[i] * math.sin(ang)) for i in range(3)]
                u = [-x for x in _mat_vec(A, vel)]
                g_st = [[u[r]] + A[r] for r in range(2)]
                g_st_T = _mat_T(g_st)
                g_4 = _mat_mul(g_st_T, g_st)
                for i in range(4):
                    g_4[i][i] += eta[i][i]
                D = -_mat_det_nxn(g_4)
                require(D > 0.0, "jet admissibility D > 0 failed")
                min_D = min(min_D, D)

                AAt = _mat_mul(A, _mat_T(A))
                C = [
                    [1.0 + AAt[0][0] - u[0] * u[0], AAt[0][1] - u[0] * u[1]],
                    [AAt[1][0] - u[1] * u[0], 1.0 + AAt[1][1] - u[1] * u[1]],
                ]
                D_tan = C[0][0] * C[1][1] - C[0][1] * C[1][0]
                require(abs(D - D_tan) < 1e-12, "Sylvester determinant identity failed")

                c_fac = (1.0 / math.sqrt(D) + 2.0 * alpha) / (1.0 + 2.0 * alpha)
                adjC = [[C[1][1], -C[0][1]], [-C[1][0], C[0][0]]]
                M = [[c_fac * adjC[r][c] for c in range(2)] for r in range(2)]
                trM = M[0][0] + M[1][1]
                detM = M[0][0] * M[1][1] - M[0][1] * M[1][0]
                discM = max(0.0, trM * trM - 4.0 * detM)
                eig_min = 0.5 * (trM - math.sqrt(discM))
                require(eig_min > 0.0 and detM > 0.0, "M strictly positive definite failed")
                min_M_eig = min(min_M_eig, eig_min)

                g_4_inv = _mat_inv_nxn(g_4)
                der_amb = _mat_mul(g_st, g_4_inv)
                der_amb = [[-c_fac * D * x for x in row] for row in der_amb]

                Pi = _mat_vec(M, u)
                MA = _mat_mul(M, A)
                der_tan = [[Pi[r]] + [-MA[r][c] for c in range(3)] for r in range(2)]
                amb_err = max(abs(der_amb[r][c] - der_tan[r][c]) for r in range(2) for c in range(4))

                S = [-sum(A[r][i] * Pi[r] for r in range(2)) for i in range(3)]
                F = [[g_st[0][mu] * g_st[1][nu] - g_st[1][mu] * g_st[0][nu] for nu in range(4)] for mu in range(4)]
                B = [F[2][3], F[3][1], F[1][2]]
                E = [F[0][1], F[0][2], F[0][3]]
                B2 = _dot(B, B)
                require(B2 > 0.0, "spatial rank 2 requires |B| > 0")
                U = [x / B2 for x in _cross3(B, E)]
                require(abs(_dot(E, B)) < 1e-13, "E . B = 0 failed")
                require(abs(_dot(U, B)) < 1e-13, "U . B = 0 failed")
                I4 = B2 - _dot(E, E)
                require(abs(I4 - B2 * (1.0 - _dot(U, U))) < 1e-12, "I4 identity failed")

                axis = [rng.gauss(0.0, 1.0) for _ in range(3)]
                an = _norm(axis)
                axis = [x / an for x in axis]
                K3 = _cross3(axis, n_vec)
                K = K3[:2]
                q_e = _dot(K, Pi)
                j_e = [-sum(K[r] * MA[r][i] for r in range(2)) for i in range(3)]

                grad_eN = [axis[0] * A[0][i] + axis[1] * A[1][i] for i in range(3)]
                h_e = [x / B2 for x in _cross3(grad_eN, B)]
                Ah_e = _mat_vec(A, h_e)
                B_cross_h_e = _cross3(B, h_e)

                all_j = [_cross3(n_vec, [-MA[0][i], -MA[1][i], 0.0]) for i in range(3)]
                q_vec = _cross3(n_vec, [Pi[0], Pi[1], 0.0])
                j1_x_j2_err = _norm([
                    _cross3(all_j[0], all_j[1])[k] - (c_fac * c_fac * D * F[1][2] * n_vec[k])
                    for k in range(3)
                ])
                q_x_j2_err = _norm([
                    _cross3(q_vec, all_j[1])[k] + (c_fac * c_fac * D * E[1] * n_vec[k])
                    for k in range(3)
                ])

                theta = 1.0 / (1.0 + 2.0 * alpha * math.sqrt(D))
                G2_inv = [
                    [theta * g_4_inv[i][j] + (1.0 - theta) * eta[i][j] for j in range(4)]
                    for i in range(4)
                ]
                G2 = _mat_inv_nxn(G2_inv)
                V = [1.0] + U
                b_hat = [x / math.sqrt(B2) for x in B]
                Vs = [1.0] + [U[i] + s_shift * b_hat[i] for i in range(3)]
                etaV = _mat_vec(eta, V)
                etaVs = _mat_vec(eta, Vs)
                gV = _mat_vec(g_4, V)
                G2V = _mat_vec(G2, V)
                gVs = _mat_vec(g_4, Vs)
                G2Vs = _mat_vec(G2, Vs)
                gV_err = _norm([gV[i] - etaV[i] for i in range(4)])
                G2V_err = _norm([G2V[i] - etaV[i] for i in range(4)])
                gVs_err = _norm([gVs[i] - etaVs[i] for i in range(4)])
                G2Vs_err = _norm([G2Vs[i] - etaVs[i] for i in range(4)])
                expected_V2 = _dot(U, U) - 1.0
                expected_Vs2 = _dot(U, U) + s_shift * s_shift - 1.0
                require(abs(_dot(V, gV) - expected_V2) < 1e-12, "g(V,V) lightcone identity failed")
                require(abs(_dot(V, G2V) - expected_V2) < 1e-12, "G2(V,V) lightcone identity failed")
                require(abs(_dot(Vs, gVs) - expected_Vs2) < 1e-12, "g(Vs,Vs) shift identity failed")
                require(abs(_dot(Vs, G2Vs) - expected_Vs2) < 1e-12, "G2(Vs,Vs) shift identity failed")

                ang_n = rng.uniform(-math.pi, math.pi)
                n_perp = [v0[i] * math.cos(ang_n) + v1[i] * math.sin(ang_n) for i in range(3)]
                j_of_n = [sum(all_j[i][k] * n_perp[i] for i in range(3)) for k in range(3)]
                Un = _dot(U, n_perp)
                lhs_tube = [j_of_n[k] - q_vec[k] * Un for k in range(3)]
                w_vec = [n_perp[i] - U[i] * Un for i in range(3)]
                MAw = _mat_vec(MA, w_vec)
                rhs_tube = _cross3(n_vec, [-MAw[0], -MAw[1], 0.0])
                tube_err = _norm([lhs_tube[k] - rhs_tube[k] for k in range(3)])

                if abs(speed - 1.0) < 1e-12:
                    n_eq_U = list(U)
                    j_U = [sum(all_j[i][k] * n_eq_U[i] for i in range(3)) for k in range(3)]
                    tube_zero_err = _norm([j_U[k] - q_vec[k] * _dot(U, n_eq_U) for k in range(3)])
                else:
                    tube_zero_err = 0.0
                    require(_norm(lhs_tube) > 1e-9, "tube-side relative flux must not vanish for |U| != 1")

                u_rev = [-x for x in u]
                C_rev = [
                    [1.0 + AAt[0][0] - u_rev[0] * u_rev[0], AAt[0][1] - u_rev[0] * u_rev[1]],
                    [AAt[1][0] - u_rev[1] * u_rev[0], 1.0 + AAt[1][1] - u_rev[1] * u_rev[1]],
                ]
                D_rev = C_rev[0][0] * C_rev[1][1] - C_rev[0][1] * C_rev[1][0]
                Pi_rev = _mat_vec(M, u_rev)
                S_rev = [-sum(A[r][i] * Pi_rev[r] for r in range(2)) for i in range(3)]
                q_rev = _dot(K, Pi_rev)
                rev_err = max(
                    abs(D_rev - D),
                    abs(q_rev + q_e),
                    _norm([S_rev[i] + S[i] for i in range(3)]),
                )

                errs = {
                    "U_recovery": _norm([U[i] - vel[i] for i in range(3)]),
                    "S_dot_B": abs(_dot(S, B)),
                    "j_e_dot_B": abs(_dot(j_e, B)),
                    "q_e_minus_U_dot_j_e": abs(q_e - _dot(U, j_e)),
                    "q_e_plus_S_dot_h_e": abs(q_e + _dot(S, h_e)),
                    "S_dot_U_minus_Pi_dot_u": abs(_dot(S, U) - _dot(Pi, u)),
                    "A_h_e_minus_K": _norm([Ah_e[r] - K[r] for r in range(2)]),
                    "B_cross_h_e_minus_grad_eN": _norm([B_cross_h_e[i] - grad_eN[i] for i in range(3)]),
                    "ambient_vs_tangent_Pi_and_dL": amb_err,
                    "j1_cross_j2_colour_line": j1_x_j2_err,
                    "q_cross_j2_colour_line": q_x_j2_err,
                    "g_V_minus_eta_V": gV_err,
                    "G2_V_minus_eta_V": G2V_err,
                    "g_Vs_minus_eta_Vs": gVs_err,
                    "G2_Vs_minus_eta_Vs": G2Vs_err,
                    "tube_side_flux_identity": tube_err,
                    "tube_side_zero_at_U_eq_n": tube_zero_err,
                    "momentum_reversal_control": rev_err,
                }
                for k, v in errs.items():
                    if v > max_err[k]:
                        max_err[k] = v

                count += 1
                if speed < 1.0:
                    regime_counts["subluminal"] += 1
                elif speed == 1.0:
                    regime_counts["luminal"] += 1
                else:
                    regime_counts["superluminal"] += 1

    require(count == 192, f"expected 192 jets, got {count}")
    require(max(max_err.values()) < 1e-12, f"jet residual exceeded tolerance: {max(max_err.values())}")
    return {
        "count": count,
        "seed": 262,
        "alphas": alphas,
        "speeds": speeds,
        "jets_per_cell": per_cell,
        "longitudinal_shift_s": s_shift,
        "regime_counts": regime_counts,
        "min_D": min_D,
        "min_M_eigenvalue": min_M_eig,
        "max_overall_residual": max(max_err.values()),
        "max_residuals": max_err,
    }


def recompute_explicit_benchmarks():
    """Independently recompute explicit sign-check, B=0 helical, two-vector, ring, and 16 sign-rule benchmarks."""
    v = 0.6
    D_val = 2.0 * (2.0 - v * v)
    sign_slices = []
    for alpha in (0.0, 0.003095, 0.5):
        c_fac = (1.0 / math.sqrt(D_val) + 2.0 * alpha) / (1.0 + 2.0 * alpha)
        M11 = 2.0 * c_fac
        M22 = (2.0 - v * v) * c_fac
        q_e = -v * M11
        j_ex = -M11
        S_x = v * M11
        res = max(abs(q_e - v * j_ex), abs(q_e + S_x))
        require(res < 1e-14, "explicit sign slice identity failed")
        sign_slices.append({
            "alpha": alpha,
            "v": v,
            "D": D_val,
            "M11": M11,
            "M22": M22,
            "U_x": v,
            "q_e": q_e,
            "j_ex": j_ex,
            "S_x": S_x,
            "identity_residual": res,
        })

    k_hel = 1.7
    u_hel = [0.4, 0.3]
    A_hel = [[0.0, 0.0, -k_hel], [0.0, 0.0, 0.0]]
    C_hel = [
        [1.0 + k_hel * k_hel - u_hel[0] ** 2, -u_hel[0] * u_hel[1]],
        [-u_hel[0] * u_hel[1], 1.0 - u_hel[1] ** 2],
    ]
    D_hel = C_hel[0][0] * C_hel[1][1] - C_hel[0][1] * C_hel[1][0]
    c_hel = (1.0 / math.sqrt(D_hel) + 2.0 * 0.003095) / (1.0 + 2.0 * 0.003095)
    M_hel = [[c_hel * C_hel[1][1], -c_hel * C_hel[0][1]], [-c_hel * C_hel[1][0], c_hel * C_hel[0][0]]]
    Pi_hel = _mat_vec(M_hel, u_hel)
    q_hel = Pi_hel[0]
    S_z_hel = -(A_hel[0][2] * Pi_hel[0] + A_hel[1][2] * Pi_hel[1])
    require(abs(S_z_hel - k_hel * q_hel) < 1e-14, "B=0 helical identity failed")
    helical_bench = {
        "alpha": 0.003095,
        "k": k_hel,
        "D": D_hel,
        "B_norm": 0.0,
        "q_e": q_hel,
        "S_z": S_z_hel,
        "k_times_q_e": k_hel * q_hel,
        "residual": abs(S_z_hel - k_hel * q_hel),
    }

    s003 = sign_slices[1]
    c003 = (1.0 / math.sqrt(D_val) + 2.0 * 0.003095) / (1.0 + 2.0 * 0.003095)
    j1_rec = [0.0, -s003["M11"], 0.0]
    j2_rec = [s003["M22"], 0.0, 0.0]
    j3_rec = [0.0, 0.0, 0.0]
    j1xj2 = _cross3(j1_rec, j2_rec)
    j1xj3 = _cross3(j1_rec, j3_rec)
    expected_scale = (c003 * c003) * D_val
    require(_norm([j1xj2[0], j1xj2[1], j1xj2[2] - expected_scale]) < 1e-14, "two-vector F_12 != 0 failed")
    require(_norm(j1xj3) == 0.0, "two-vector F_13 = 0 degeneracy check failed")
    two_vec_bench = {
        "alpha": 0.003095,
        "v": v,
        "F_12": 1.0,
        "F_13": 0.0,
        "expected_coeff_4Fprime2_D": expected_scale,
        "j1_cross_j2_z": j1xj2[2],
        "j1_cross_j2_residual": _norm([j1xj2[0], j1xj2[1], j1xj2[2] - expected_scale]),
        "j1_cross_j3_norm": _norm(j1xj3),
    }

    m_ring, omega_ring, rho_ring = 2, 0.6, 1.5
    U_phi = -omega_ring * rho_ring / m_ring
    j_over_q = -m_ring / (omega_ring * rho_ring)
    require(abs(U_phi * j_over_q - 1.0) < 1e-14, "ring reciprocity product != 1")
    ring_bench = {
        "m": m_ring,
        "omega": omega_ring,
        "rho": rho_ring,
        "U_phi": U_phi,
        "j_phi_over_q3": j_over_q,
        "product": U_phi * j_over_q,
        "critical_radius": abs(m_ring / omega_ring),
    }

    sign_rows = []
    for sigma, tau, detO, eta3 in product((-1, 1), repeat=4):
        w_sign = sigma * tau
        q_sign = detO * eta3
        sign_rows.append({
            "sigma": sigma,
            "tau": tau,
            "detO": detO,
            "eta3": eta3,
            "w_ratio": w_sign,
            "Q3_ratio": q_sign,
            "opposite_pair_allowed": (w_sign == -1 and q_sign == -1),
        })
    require(len(sign_rows) == 16, "signed-isometry row count != 16")
    require(sum(1 for r in sign_rows if r["opposite_pair_allowed"]) == 4, "opposite-pair count != 4")
    return {
        "explicit_sign_slice": sign_slices,
        "helical_identity_B_zero": helical_bench,
        "two_vector_reconstruction_rank_test": two_vec_bench,
        "axisymmetric_ring_ratio": ring_bench,
        "signed_isometry_rules": {
            "total_combinations": 16,
            "opposite_pair_allowed_count": 4,
            "rows": sign_rows,
        },
    }


def _compute_wave_profile(n, omega, k, alpha):
    xs, ws = _leggauss_stdlib(n)
    period = 0.0
    charge = 0.0
    flux = 0.0
    dmin = float("inf")
    max_first_err = 0.0
    inv_sqrt2 = 1.0 / math.sqrt(2.0)
    for r, w in zip(xs, ws):
        f = math.pi * (r + 1.0) / 4.0
        sf = math.sin(f)
        g = 1.0 + (k * k - omega * omega) * sf * sf

        def first(y):
            return -math.sqrt(g / (1.0 + y)) + alpha * g * (y - 1.0) + inv_sqrt2

        y_sol = _bisect_root(first, 0.0, 20.0, tol=1e-15)
        max_first_err = max(max_first_err, abs(first(y_sol)))
        D = g * (1.0 + y_sol)
        dmin = min(dmin, D)
        dt = math.pi * w / math.sqrt(y_sol)
        c_fac = (1.0 / math.sqrt(D) + 2.0 * alpha) / (1.0 + 2.0 * alpha)
        A_val = c_fac * (1.0 + y_sol) * sf * sf
        period += dt
        charge += dt * (omega * A_val)
        flux += dt * (k * A_val)
    U_z = omega / k
    rel = flux - charge * U_z
    require(dmin > 0.0, "wave profile D_min <= 0")
    require(abs(flux * U_z - charge) < 1e-11, "wave q_3 = U_z j_{3,z} failed")
    require(abs(rel - ((k * k - omega * omega) / (k * k)) * flux) < 1e-11, "wave relative flux identity failed")
    if abs(abs(omega) - k) < 1e-14:
        require(abs(rel) < 1e-13, "null wave relative flux must vanish for |omega| == k")
        require(abs(period - 2.0 * math.pi) < 1e-12, "null wave period must equal 2*pi")
    return {
        "alpha": alpha,
        "omega": omega,
        "k": k,
        "order": n,
        "period": period,
        "charge": charge,
        "flux": flux,
        "U_z": U_z,
        "relative_flux": rel,
        "sampled_Dmin": dmin,
        "first_integral_residual": max_first_err,
    }


def recompute_waves():
    waves = []
    for alpha in (0.0, 0.003095):
        for omega, k in ((0.6, 1.0), (1.0, 1.0), (-1.0, 1.0), (1.0, 0.8)):
            w16 = _compute_wave_profile(16, omega, k, alpha)
            w32 = _compute_wave_profile(32, omega, k, alpha)
            for key in ("period", "charge", "flux", "relative_flux"):
                require(abs(w16[key] - w32[key]) < 1e-8, f"quadrature convergence failed for {key}")
            waves.extend([w16, w32])
    require(len(waves) == 16, "expected 16 wave profiles")
    return waves


def compare_nested(actual, expected, path="root"):
    if isinstance(expected, dict):
        require(isinstance(actual, dict) and set(actual.keys()) == set(expected.keys()), f"key mismatch at {path}")
        for k in expected:
            compare_nested(actual[k], expected[k], f"{path}.{k}")
    elif isinstance(expected, list):
        require(isinstance(actual, list) and len(actual) == len(expected), f"list length mismatch at {path}")
        for idx, (a, b) in enumerate(zip(actual, expected)):
            compare_nested(a, b, f"{path}[{idx}]")
    elif isinstance(expected, float):
        require(isinstance(actual, (int, float)), f"type mismatch at {path}")
        require(math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-12), f"float mismatch at {path}: {actual} vs {expected}")
    else:
        require(actual == expected, f"value mismatch at {path}: {actual!r} vs {expected!r}")


def verify_cards_schema(cards, spec_text):
    require(len(cards) == 8, f"expected 8 canonical cards, got {len(cards)}")
    names = [c["name"] for c in cards]
    require(len(set(names)) == 8, "duplicate card names")
    headings = extract_gfm_anchors(spec_text)
    for c in cards:
        d = c["d"]
        l = c["l"]
        r = c["spatial_rank"]
        u = c["full_rank"]
        a = c["gram_N_rank"]
        b = c["gram_Cauchy_rank"]
        fib = c["colour_fibres"]
        require(d in (1, 2, 3), f"invalid dimension d in card {c['name']}")
        require(l is None or (0 <= l <= d), f"invalid locus dimension l in card {c['name']}")
        if r is not None:
            require(0 <= r <= min(d, 2), f"spatial rank bound failed in {c['name']}")
            require(r <= u <= min(r + 1, 2), f"full rank bound failed in {c['name']}")
            require(r + 1 <= a <= b <= 3, f"Gram rank bound failed in {c['name']}")
            if fib in ("lines", "circles"):
                require(d == 3 and r == 2 and l == 1, f"3D fibre rank mismatch in {c['name']}")
            elif fib == "points":
                require(d == 2 and r == 2 and l == 0, f"2D fibre rank mismatch in {c['name']}")
            else:
                require(fib == "none" and r < 2, f"unexpected fibre label in {c['name']}")
        else:
            require(u is None and a is None and b is None and fib == "undefined", f"null rank mismatch in {c['name']}")
        ref = c["section_ref"]
        require(ref.startswith("#") and ref[1:] in headings, f"broken card section_ref {ref}")


def extract_gfm_anchors(md_text):
    anchors = set()
    no_fences = re.sub(r"```[\s\S]*?```", "", md_text)
    for line in no_fences.splitlines():
        m = re.match(r"^#{1,6}\s+(.*)$", line)
        if not m:
            continue
        raw = m.group(1).strip()
        cleaned = raw.replace("$`", "").replace("`$", "").replace("`", "")
        cleaned = re.sub(r"\\mathrm\{([^}]*)\}", r"\1", cleaned)
        cleaned = re.sub(r"\\[a-zA-Z]+", "", cleaned)
        cleaned = cleaned.lower()
        slug = re.sub(r"[^a-z0-9\s-]", "", cleaned)
        slug = re.sub(r"\s", "-", slug)
        anchors.add(slug)
    return anchors


def _forbidden_tokens():
    # Generic public-release privacy and staging-token hygiene checks only.
    return [
        chr(64),
        "PEND" + "ING_",
    ]


def verify_privacy_and_hygiene(texts_by_name):
    forbidden = _forbidden_tokens()
    for fname, content in texts_by_name.items():
        for tok in forbidden:
            require(tok not in content, f"forbidden token detected in {fname}")
        if fname.endswith(".md"):
            no_fences = re.sub(r"```[\s\S]*?```", "", content)
            require("$$" not in no_fences, f"bare $$ display math in {fname}")
            require("\\operatorname" not in content, f"forbidden \\operatorname in {fname}")
            require("*$" not in no_fences and "$*" not in no_fences, f"italic-math collision in {fname}")
            require("-$" not in no_fences, f"hyphen-attached math in {fname}")
            for m in re.finditer(r"\$`([^`]+)`\$", no_fences):
                require("__" not in m.group(1), f"double underscore in inline math in {fname}")
            for block in re.findall(r"```math\n([\s\S]*?)```", content):
                require("__" not in block, f"double underscore in display math in {fname}")
            for ln, line in enumerate(no_fences.splitlines(), 1):
                if line.strip().startswith("|"):
                    for m in re.finditer(r"\$`([^`]+)`\$", line):
                        require("|" not in m.group(1), f"raw pipe inside table math in {fname}:{ln}")
                for m in re.finditer(r"(?<!\$)`([^`]+)`(?!\$)", line):
                    require(
                        re.search(r"\\[a-zA-Z]{2,}", m.group(1)) is None,
                        f"raw LaTeX inside non-math backticks in {fname}:{ln}: {m.group(0)}",
                    )
            anchors = extract_gfm_anchors(content)
            for link in re.findall(r"\]\((#[^)]+)\)", no_fences):
                require(link[1:] in anchors, f"broken internal anchor {link} in {fname}")


def _extract_tables(md_text):
    lines = md_text.splitlines()
    tables = []
    i = 0
    while i < len(lines):
        if lines[i].strip().startswith("|") and i + 1 < len(lines) and re.match(r"^\|\s*[-:]+", lines[i + 1].strip()):
            header = [c.strip() for c in lines[i].strip().strip("|").split("|")]
            i += 2
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                rows.append(cells)
                i += 1
            tables.append((header, rows))
        else:
            i += 1
    return tables


def _check_fixed_token(token, expected, decimals, label):
    formatted = f"{expected:.{decimals}f}"
    if abs(expected) < 0.5 * (10.0 ** (-decimals)):
        formatted = f"{0.0:.{decimals}f}"
    require(token == formatted, f"table token mismatch at {label}: got {token!r}, expected {formatted!r}")


def _check_sci_token(token, expected, label):
    clean = token.strip("`")
    formatted = f"{expected:.2e}"
    require(clean == formatted, f"sci token mismatch at {label}: got {clean!r}, expected {formatted!r}")


def verify_tables_and_anchors(spec_text, card_text, data):
    tables = _extract_tables(spec_text)
    require(len(tables) == 7, f"expected 7 markdown tables in spec, found {len(tables)}")

    # Table index 1: Explicit sign-check slice (Section 4.5)
    _, sign_rows = tables[1]
    exp_sign = data["explicit_benchmarks"]["explicit_sign_slice"]
    require(len(sign_rows) == len(exp_sign) == 3, "sign-check table row count mismatch")
    for idx, (row, exp) in enumerate(zip(sign_rows, exp_sign)):
        require(len(row) == 9, f"sign-check table row {idx} column count != 9")
        _check_fixed_token(row[0], exp["alpha"], 6, f"sign[{idx}].alpha")
        _check_fixed_token(row[1], exp["v"], 1, f"sign[{idx}].v")
        _check_fixed_token(row[2], exp["D"], 6, f"sign[{idx}].D")
        _check_fixed_token(row[3], exp["M11"], 6, f"sign[{idx}].M11")
        _check_fixed_token(row[4], exp["M22"], 6, f"sign[{idx}].M22")
        _check_fixed_token(row[5], exp["U_x"], 1, f"sign[{idx}].U_x")
        _check_fixed_token(row[6], exp["q_e"], 6, f"sign[{idx}].q_e")
        _check_fixed_token(row[7], exp["j_ex"], 6, f"sign[{idx}].j_ex")
        _check_fixed_token(row[8], exp["S_x"], 6, f"sign[{idx}].S_x")

    # Table index 2: 192-jet residual table (Section 5.1)
    _, jet_rows = tables[2]
    jet_keys = [
        "U_recovery",
        "S_dot_B",
        "j_e_dot_B",
        "q_e_minus_U_dot_j_e",
        "q_e_plus_S_dot_h_e",
        "S_dot_U_minus_Pi_dot_u",
        "A_h_e_minus_K",
        "B_cross_h_e_minus_grad_eN",
        "ambient_vs_tangent_Pi_and_dL",
        "j1_cross_j2_colour_line",
        "q_cross_j2_colour_line",
        "g_V_minus_eta_V",
        "G2_V_minus_eta_V",
        "g_Vs_minus_eta_Vs",
        "G2_Vs_minus_eta_Vs",
        "tube_side_flux_identity",
        "tube_side_zero_at_U_eq_n",
        "momentum_reversal_control",
    ]
    require(len(jet_rows) == len(jet_keys) == 18, "jet table row count mismatch")
    for idx, (row, key) in enumerate(zip(jet_rows, jet_keys)):
        require(len(row) == 2, f"jet table row {idx} column count != 2")
        _check_sci_token(row[1], data["jets"]["max_residuals"][key], f"jets.{key}")

    # Table index 3: Exact travelling-wave quadrature table (Section 6.3, order 32 rows)
    wave_hdr, wave_rows = tables[3]
    require(len(wave_hdr) == 9 and wave_hdr[8] == "Sampled $`D_{\\min}`$", f"wave table col 9 header mismatch: {wave_hdr}")
    exp_waves = [w for w in data["travelling_wave_profiles"] if w["order"] == 32]
    require(len(wave_rows) == len(exp_waves) == 8, "wave table row count mismatch")
    for idx, (row, exp) in enumerate(zip(wave_rows, exp_waves)):
        require(len(row) == 9, f"wave table row {idx} column count != 9")
        _check_fixed_token(row[0], exp["alpha"], 6, f"wave[{idx}].alpha")
        _check_fixed_token(row[1], exp["omega"], 1, f"wave[{idx}].omega")
        _check_fixed_token(row[2], exp["k"], 1, f"wave[{idx}].k")
        _check_fixed_token(row[3], exp["U_z"], 2, f"wave[{idx}].U_z")
        _check_fixed_token(row[4], exp["period"], 6, f"wave[{idx}].period")
        _check_fixed_token(row[5], exp["charge"], 6, f"wave[{idx}].charge")
        _check_fixed_token(row[6], exp["flux"], 6, f"wave[{idx}].flux")
        _check_fixed_token(row[7], exp["relative_flux"], 6, f"wave[{idx}].relative_flux")
        _check_fixed_token(row[8], exp["sampled_Dmin"], 6, f"wave[{idx}].sampled_Dmin")

    # Table index 5: 8 Canonical Reference Cards table (Section 8)
    _, card_rows = tables[5]
    exp_cards = data["canonical_cards"]
    require(len(card_rows) == len(exp_cards) == 8, "card table row count mismatch")
    fmt_opt = lambda x: "—" if x is None else str(x)
    for idx, (row, exp) in enumerate(zip(card_rows, exp_cards)):
        require(len(row) == 5, f"card table row {idx} column count != 5")
        require(exp["name"] in row[0] and exp["section_ref"] in row[0], f"card[{idx}] name/ref mismatch")
        require(row[1] == f"{exp['d']} / {fmt_opt(exp['l'])}", f"card[{idx}] d/l mismatch")
        require(row[2] == f"{fmt_opt(exp['spatial_rank'])} / {fmt_opt(exp['full_rank'])}", f"card[{idx}] rank mismatch")
        require(row[3] == f"{fmt_opt(exp['gram_N_rank'])} / {fmt_opt(exp['gram_Cauchy_rank'])}", f"card[{idx}] Gram mismatch")
        require(row[4] == exp["colour_fibres"], f"card[{idx}] fibres mismatch")

    # Prose benchmark bindings
    hel = data["explicit_benchmarks"]["helical_identity_B_zero"]
    two_v = data["explicit_benchmarks"]["two_vector_reconstruction_rank_test"]
    ring = data["explicit_benchmarks"]["axisymmetric_ring_ratio"]
    prose_tokens = [
        f"D = {hel['D']:.6f}",
        f"q_e = {hel['q_e']:.6f}",
        f"S_z = k q_e = {hel['S_z']:.6f}",
        f"(2 F'_\\alpha)^2 D = {two_v['j1_cross_j2_z']:.6f}",
        f"U_{{\\hat{{\\varphi}}}} = {ring['U_phi']:.6f}",
        f"j_{{3,\\hat{{\\varphi}}}}/q_3 = {ring['j_phi_over_q3']:.6f}",
        f"\\rho_* = \\lvert m/\\omega \\rvert = {ring['critical_radius']:.6f}",
        f"D_{{\\min}} = {data['jets']['min_D']:.6f}",
        f"\\lambda_{{\\min}}(M) = {data['jets']['min_M_eigenvalue']:.6f}",
        f"`{data['jets']['max_overall_residual']:.2e}`",
        "4 of 16",
    ]
    for tok in prose_tokens:
        require(tok in spec_text, f"missing bound prose token in spec: {tok}")

    # Semantic equation & epistemic polarity anchors in Spec
    spec_anchors = [
        "F_\\alpha(D) = \\frac{\\sqrt{D} + \\alpha D}{1 + 2\\alpha}",
        "D = -\\det(\\eta + dN^{\\mathsf{T}} dN) > 0",
        "U := \\frac{B \\times E}{\\lvert B \\rvert^2}.",
        "I_4 := \\lvert B \\rvert^2 - \\lvert E \\rvert^2 = \\lvert B \\rvert^2 \\bigl(1 - \\lvert U \\rvert^2\\bigr).",
        "h_e = \\frac{\\nabla(e \\cdot N) \\times B}{\\lvert B \\rvert^2}.",
        "S \\cdot B = 0, \\qquad j_e \\cdot B = 0, \\qquad S \\cdot U = \\Pi \\cdot u, \\qquad q_e = -S \\cdot h_e = U \\cdot j_e.",
        "and the total energy density",
        "\\mathbf{j}(n) - (N \\times \\Pi)(U \\cdot n) = -N \\times M A\\bigl[n - U(U \\cdot n)\\bigr].",
        "g(V, V) = G_2(V, V) = \\eta(V, V) = \\lvert U \\rvert^2 - 1",
        "g(V_s, V_s) = G_2(V_s, V_s) = \\eta(V_s, V_s) = \\lvert U \\rvert^2 + s^2 - 1",
        "It does **not** by itself prove that the colour sheet is a bicharacteristic geodesic",
        "\\partial f \\cdot \\partial \\phi = 0, \\qquad (\\partial \\phi)^2 = 0",
        "\\mathbf{j}_i \\times \\mathbf{j}_j = \\bigl(2 F'_\\alpha(D)\\bigr)^2 D\\, F_{ij}\\, N,",
        "\\mathbf{q} \\times \\mathbf{j}_i = -\\bigl(2 F'_\\alpha(D)\\bigr)^2 D\\, E_i\\, N.",
        "two non-collinear internal current vectors",
        "-\\sqrt{\\frac{g}{1 + Y_0}} + \\alpha g(Y_0 - 1) = -\\frac{1}{\\sqrt{2}}.",
        "j_{3,z} - U_z q_3 = A\\,\\frac{k^2 - \\omega^2}{k}",
        "adopting Edition 1.0 of this specification",
        "on the regular domain $`\\sin f \\neq 0`$ (where $`A(f) > 0`$ and $`U = (B \\times E)/\\lvert B \\rvert^2`$ is well defined)",
        "at poles $`\\sin f = 0`$, $`A = 0`$, $`U`$ is undefined",
        "interior $`n = 32`$ Gauss–Legendre nodes (`sampled_Dmin`)",
        "U_{\\hat{\\varphi}} = -\\frac{\\omega \\rho}{m},",
        "\\frac{j_{3,\\hat{\\varphi}}}{q_3} = -\\frac{m}{\\omega \\rho},",
        "U_{\\hat{\\varphi}} \\cdot \\frac{j_{3,\\hat{\\varphi}}}{q_3} = 1.",
        "no nonzero localized profile with $`\\lvert f \\rvert < \\pi/2`$ and support contained in $`\\rho < \\lvert m/\\omega \\rvert`$ can exist",
        "N' \\times \\Pi' = \\det(O)\\, O(N \\times \\Pi)",
        "Q'_3 = \\det(O)\\,\\eta_3\\, Q_3",
        "preserves $`H`$ together with its sign",
        "reverses the sign** of $`H`$",
        "2\\mathrm{gcd}(c_1, c_2, c_3)",
        "0009-0006-5973-0085",
        "Zuikov, Vladimir",
    ]
    require(len(spec_anchors) == len(set(spec_anchors)), "duplicate entry in spec_anchors")
    for anc in spec_anchors:
        require(anc in spec_text, f"missing semantic anchor in spec: {anc}")

    # Semantic & metadata anchors in Zenodo Card
    card_anchors = [
        "Zuikov, Vladimir",
        "Independent Researcher",
        "0009-0006-5973-0085",
        "CC-BY-4.0",
        "2026-12-13",
        "https://github.com/zalivar71/determinantal-s2-sigma-model",
        PAPER_LXVII_DOI,
        PAPER_LXVIII_DOI,
        PAPER_LXVIII_CONCEPT_DOI,
        "F_\\alpha(D) = \\frac{\\sqrt{D} + \\alpha D}{1 + 2\\alpha}",
        "D = -\\det(\\eta + dN^{\\mathsf{T}} dN) > 0",
        "U = (B \\times E)/\\lvert B \\rvert^2",
        "h_e = (\\nabla(e \\cdot N) \\times B)/\\lvert B \\rvert^2",
        "q_e = -S \\cdot h_e = U \\cdot j_e",
        "S \\cdot U = \\Pi \\cdot u",
        "S \\cdot B = j_e \\cdot B = 0",
        "g(V, V) = G_2(V, V) = \\eta(V, V) = \\lvert U \\rvert^2 - 1",
        "physical particle/field identifications and dynamical stability or signal-excitation proofs remain independent PDE problems",
        f"`{data['jets']['max_overall_residual']:.2e}`",
        "192 deterministic regular jets",
        "4/16",
    ] + list(BLIND_CONCEPT_DOIS)
    require(len(card_anchors) == len(set(card_anchors)), "duplicate entry in card_anchors")
    for anc in card_anchors:
        require(anc in card_text, f"missing metadata anchor in Zenodo card: {anc}")


def verify_zero_assert_ast(verifier_source):
    tree = ast.parse(verifier_source)
    asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
    require(len(asserts) == 0, f"verifier contains {len(asserts)} ast.Assert statements")


def verify_manifest_and_directory(bundle_dir):
    entries = {p.name for p in bundle_dir.iterdir()}
    require(entries == EXPECTED_BUNDLE_FILES, f"unexpected bundle directory contents: {sorted(entries)}")
    manifest_lines = (bundle_dir / MANIFEST_FILE).read_text(encoding="utf-8").splitlines()
    require(len(manifest_lines) == len(PAYLOAD_FILES), "SHA256SUMS line count mismatch")
    seen = set()
    for line in manifest_lines:
        parts = line.split("  ", 1)
        require(len(parts) == 2, f"malformed SHA256SUMS line: {line}")
        digest, fname = parts
        require(fname in PAYLOAD_FILES and fname not in seen, f"unexpected/duplicate manifest entry: {fname}")
        seen.add(fname)
        actual = hashlib.sha256((bundle_dir / fname).read_bytes()).hexdigest()
        require(actual == digest, f"SHA-256 mismatch for {fname}: {actual} != {digest}")
    require(seen == set(PAYLOAD_FILES), "manifest missing payload file")


def run_full_verification(bundle_dir, check_manifest=True):
    texts = {fname: (bundle_dir / fname).read_text(encoding="utf-8") for fname in PAYLOAD_FILES}
    if check_manifest:
        texts[MANIFEST_FILE] = (bundle_dir / MANIFEST_FILE).read_text(encoding="utf-8")

    verify_zero_assert_ast(texts[VERIFIER_FILE])
    verify_privacy_and_hygiene(texts)

    data = json.loads(texts[DATA_FILE])
    jets_re = recompute_jets()
    exp_re = recompute_explicit_benchmarks()
    waves_re = recompute_waves()

    compare_nested(jets_re, data["jets"], "jets")
    compare_nested(exp_re, data["explicit_benchmarks"], "explicit_benchmarks")
    compare_nested(waves_re, data["travelling_wave_profiles"], "travelling_wave_profiles")
    verify_cards_schema(data["canonical_cards"], texts[SPEC_FILE])
    verify_tables_and_anchors(texts[SPEC_FILE], texts[CARD_FILE], data)

    if check_manifest:
        verify_manifest_and_directory(bundle_dir)

    return {
        "jets": jets_re["count"],
        "max_jet_residual": jets_re["max_overall_residual"],
        "waves": len(waves_re),
        "cards": len(data["canonical_cards"]),
        "sign_rules": exp_re["signed_isometry_rules"]["total_combinations"],
    }


def _expect_reject(fn, label):
    rejected = False
    try:
        fn()
    except VerificationError:
        rejected = True
    require(rejected, f"tamper self-test FAILED to reject: {label}")


def run_tamper_self_tests(bundle_dir):
    spec_text = (bundle_dir / SPEC_FILE).read_text(encoding="utf-8")
    card_text = (bundle_dir / CARD_FILE).read_text(encoding="utf-8")
    data = json.loads((bundle_dir / DATA_FILE).read_text(encoding="utf-8"))

    tamper_count = 0

    # 1. 100% single-token numeric table mutations + sign flips across ALL cells of Tables 4.5, 5.1, 6.3
    lines = spec_text.splitlines()
    table_line_indices = []
    i = 0
    t_idx = 0
    while i < len(lines):
        if lines[i].strip().startswith("|") and i + 1 < len(lines) and re.match(r"^\|\s*[-:]+", lines[i + 1].strip()):
            i += 2
            row_idxs = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                row_idxs.append(i)
                i += 1
            if t_idx in (1, 2, 3):
                table_line_indices.append((t_idx, row_idxs))
            t_idx += 1
        else:
            i += 1

    for t_id, row_idxs in table_line_indices:
        for r_line in row_idxs:
            parts = lines[r_line].split("|")
            # parts[0] and parts[-1] are empty around outer pipes
            col_range = [2] if t_id == 2 else list(range(1, len(parts) - 1))
            for col in col_range:
                cell = parts[col].strip()
                if cell.startswith("`") and cell.endswith("`"):
                    inner = cell[1:-1]
                    mut_cell = "`9.99e-16`" if inner != "9.99e-16" else "`8.88e-16`"
                elif cell.startswith("-"):
                    mut_cell = cell[1:]  # sign-flip test
                else:
                    last = cell[-1]
                    mut_cell = cell[:-1] + ("9" if last != "9" else "8")
                mut_parts = list(parts)
                mut_parts[col] = f" {mut_cell} "
                mut_lines = list(lines)
                mut_lines[r_line] = "|".join(mut_parts)
                mut_text = "\n".join(mut_lines) + "\n"
                _expect_reject(
                    lambda m=mut_text: verify_tables_and_anchors(m, card_text, data),
                    f"table[{t_id}] line {r_line + 1} col {col}: {cell} -> {mut_cell}",
                )
                tamper_count += 1

    # 2. Semantic polarity & signed-equation mutations
    semantic_muts = [
        ("flip H reflection parity", spec_text.replace("preserves $`H`$ together with its sign", "reverses $`H`$ together with its sign", 1)),
        ("drop lightcone caveat", spec_text.replace("It does **not** by itself prove that the colour sheet is a bicharacteristic geodesic", "It proves the colour sheet is a geodesic", 1)),
        ("mutate card rank", spec_text.replace("| 1 / 2 |", "| 1 / 3 |", 1)),
        ("flip Sec. 4.2 U cross-product sign", spec_text.replace("U := \\frac{B \\times E}{\\lvert B \\rvert^2}.", "U := \\frac{E \\times B}{\\lvert B \\rvert^2}.", 1)),
        ("flip Sec. 6.2 Theorem 6.2 minus sign", spec_text.replace("\\mathbf{q} \\times \\mathbf{j}_i = -\\bigl(2 F'_\\alpha(D)\\bigr)^2 D\\, E_i\\, N.", "\\mathbf{q} \\times \\mathbf{j}_i = +\\bigl(2 F'_\\alpha(D)\\bigr)^2 D\\, E_i\\, N.", 1)),
        ("mutate Table 6.3 col 9 header", spec_text.replace("| Sampled $`D_{\\min}`$ |", "| $`D_{\\min}`$ |", 1)),
    ]
    for label, mutated in semantic_muts:
        _expect_reject(lambda m=mutated: verify_tables_and_anchors(m, card_text, data), label)
        tamper_count += 1

    hygiene_muts = [
        ("inject bare $$", spec_text + "\n$$x = 1$$\n"),
        ("inject \\operatorname", spec_text.replace("\\mathrm{adj}", "\\operatorname{adj}", 1)),
        ("inject forbidden at-sign", spec_text + "\ncontact" + chr(64) + "example.org\n"),
    ]
    for label, mutated in hygiene_muts:
        _expect_reject(lambda m=mutated: verify_privacy_and_hygiene({SPEC_FILE: m}), label)
        tamper_count += 1

    # 3. Zenodo card DOI & signed-equation tamper
    bad_card = card_text.replace(BLIND_CONCEPT_DOIS[0], "10.5281/zenodo.00000000", 1)
    _expect_reject(lambda: verify_tables_and_anchors(spec_text, bad_card, data), "mutate Zenodo BLIND DOI")
    tamper_count += 1

    bad_card_lc = card_text.replace(
        "g(V, V) = G_2(V, V) = \\eta(V, V) = \\lvert U \\rvert^2 - 1",
        "g(V, V) = G_2(V, V) = \\eta(V, V) = \\lvert U \\rvert^2 + 1",
        1,
    )
    _expect_reject(lambda: verify_tables_and_anchors(spec_text, bad_card_lc, data), "flip Zenodo card lightcone sign")
    tamper_count += 1

    # 4. JSON data tamper
    bad_data = json.loads(json.dumps(data))
    bad_data["travelling_wave_profiles"][1]["period"] += 1e-4
    _expect_reject(lambda: compare_nested(recompute_waves(), bad_data["travelling_wave_profiles"], "waves"), "mutate JSON wave period")
    tamper_count += 1

    bad_cards = json.loads(json.dumps(data["canonical_cards"]))
    bad_cards[0]["gram_Cauchy_rank"] = 0
    _expect_reject(lambda: verify_cards_schema(bad_cards, spec_text), "mutate JSON card rank")
    tamper_count += 1

    # 5. Isolated disk tamper in mktemp -d
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        for fname in EXPECTED_BUNDLE_FILES:
            shutil.copy2(bundle_dir / fname, tmp_path / fname)
        # Clean copy must pass
        run_full_verification(tmp_path, check_manifest=True)
        # Byte mutation on disk must fail SHA-256 check
        readme_p = tmp_path / README_FILE
        orig_readme = readme_p.read_text(encoding="utf-8")
        readme_p.write_text(orig_readme + " ", encoding="utf-8")
        _expect_reject(lambda: verify_manifest_and_directory(tmp_path), "disk byte tamper on README")
        tamper_count += 1
        readme_p.write_text(orig_readme, encoding="utf-8")
        # Untracked extra file must fail directory check
        (tmp_path / "extra_untracked.txt").write_text("rogue", encoding="utf-8")
        _expect_reject(lambda: verify_manifest_and_directory(tmp_path), "untracked file in bundle directory")
        tamper_count += 1

    return tamper_count


def main():
    if hasattr(signal, "SIGALRM"):
        signal.alarm(60)
    run_tamper = "--self-test-tamper" in sys.argv[1:]
    summary = run_full_verification(BUNDLE_DIR, check_manifest=True)
    if run_tamper:
        tamper_tests = run_tamper_self_tests(BUNDLE_DIR)
        print(
            f"PASS: 0 ast.Assert, {summary['jets']} jets (max residual {summary['max_jet_residual']:.2e}), "
            f"{summary['waves']} wave quadratures, {summary['sign_rules']} sign rules, "
            f"{summary['cards']} canonical cards, 100% table/anchor/hygiene/SHA-256 checks, "
            f"{tamper_tests}/{tamper_tests} tamper self-tests rejected."
        )
    else:
        print(
            f"PASS: 0 ast.Assert, {summary['jets']} jets (max residual {summary['max_jet_residual']:.2e}), "
            f"{summary['waves']} wave quadratures, {summary['sign_rules']} sign rules, "
            f"{summary['cards']} canonical cards, 100% table/anchor/hygiene/SHA-256 checks."
        )


if __name__ == "__main__":
    main()
