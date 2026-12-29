"""Four signed triples, geodesic derivatives, constrained canonical evolution."""

import math
import numpy as np


OCTANTS_TPLUS = ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))
OCTANTS_TMINUS = ((-1, -1, -1), (-1, 1, 1), (1, -1, 1), (1, 1, -1))
OCTANTS_O8 = OCTANTS_TPLUS + OCTANTS_TMINUS


_PHI_A = (
    1.0,
    1.0 / 3.0,
    2.0 / 15.0,
    2.0 / 35.0,
    8.0 / 315.0,
    8.0 / 693.0,
    16.0 / 3003.0,
    16.0 / 6435.0,
)

_DPHI_B = tuple(-float(k) * _PHI_A[k] for k in range(1, len(_PHI_A)))


def get_octants(scheme):
    if scheme == "tplus":
        return OCTANTS_TPLUS
    if scheme == "tminus":
        return OCTANTS_TMINUS
    if scheme == "o8":
        return OCTANTS_O8
    raise ValueError(f"Unknown octant scheme: {scheme}")


def phi_and_dphi_logs2(mod, c):


    c_safe = mod.clip(c, -1.0 + 1e-12, 1.0)
    u = 1.0 - c_safe
    small = u < 1e-3


    phi_sm = (
        _PHI_A[0]
        + u * (
            _PHI_A[1]
            + u * (
                _PHI_A[2]
                + u * (
                    _PHI_A[3]
                    + u * (
                        _PHI_A[4]
                        + u * (_PHI_A[5] + u * (_PHI_A[6] + u * _PHI_A[7]))
                    )
                )
            )
        )
    )
    dphi_sm = (
        _DPHI_B[0]
        + u * (
            _DPHI_B[1]
            + u * (
                _DPHI_B[2]
                + u * (
                    _DPHI_B[3]
                    + u * (_DPHI_B[4] + u * (_DPHI_B[5] + u * _DPHI_B[6]))
                )
            )
        )
    )


    one_m_c2 = mod.where(small, 1.0, mod.maximum(u * (2.0 - u), 1e-24))
    c_gen = mod.where(small, 0.5, c_safe)
    phi_gen = mod.arccos(c_gen) / mod.sqrt(one_m_c2)
    dphi_gen = (c_gen * phi_gen - 1.0) / one_m_c2

    phi = mod.where(small, phi_sm, phi_gen)
    dphi = mod.where(small, dphi_sm, dphi_gen)
    return phi, dphi


def grad_logs2_axis(mod, N, axis, sign, inv_h):


    M = mod.roll(N, -int(sign), axis=axis)
    c = mod.sum(N * M, axis=0)
    phi, dphi = phi_and_dphi_logs2(mod, c)
    scale = (float(sign) * float(inv_h)) * phi
    X = scale[None] * (M - c[None] * N)
    return X, M, c, phi, dphi


def hamiltonian_density_logs2(mod, N, Pi, inv_h, octants):


    inv_S = 1.0 / float(len(octants))
    H_avg = mod.zeros(N.shape[1:], dtype=mod.float64)
    D_min_map = mod.full(N.shape[1:], 1e9, dtype=mod.float64)
    Z_pi = mod.sum(Pi * Pi, axis=0)

    for (sx, sy, sz) in octants:
        gx, _, _, _, _ = grad_logs2_axis(mod, N, 1, sx, inv_h)
        gy, _, _, _, _ = grad_logs2_axis(mod, N, 2, sy, inv_h)
        gz, _, _, _, _ = grad_logs2_axis(mod, N, 3, sz, inv_h)

        x11, x22, x33 = mod.sum(gx * gx, axis=0), mod.sum(gy * gy, axis=0), mod.sum(gz * gz, axis=0)
        x12, x13, x23 = mod.sum(gx * gy, axis=0), mod.sum(gx * gz, axis=0), mod.sum(gy * gz, axis=0)
        C = mod.maximum(
            1.0
            + (x11 + x22 + x33)
            + (x11 * x22 - x12 * x12)
            + (x11 * x33 - x13 * x13)
            + (x22 * x33 - x23 * x23),
            1.0,
        )
        p1, p2, p3 = mod.sum(Pi * gx, axis=0), mod.sum(Pi * gy, axis=0), mod.sum(Pi * gz, axis=0)
        H0 = mod.sqrt(mod.maximum(C + Z_pi + p1 * p1 + p2 * p2 + p3 * p3, 1e-30))
        u = C / H0
        H_avg += inv_S * H0
        D_min_map = mod.minimum(D_min_map, u * u)
        del gx, gy, gz, x11, x22, x33, x12, x13, x23, C, p1, p2, p3, H0, u

    del Z_pi
    return H_avg, D_min_map


def total_hamiltonian_logs2(mod, N, Pi, h, octants, a_rot=0.0):

    inv_h = 1.0 / float(h)
    dV = float(h) ** 3
    b_rot = math.sqrt(max(1.0 - float(a_rot) ** 2, 1e-15))
    H_avg, D_min_map = hamiltonian_density_logs2(mod, N, Pi, inv_h, octants)
    q3_dens = N[0] * Pi[1] - N[1] * Pi[0]
    w_dens = H_avg - float(a_rot) * q3_dens - b_rot
    return (
        float(mod.sum(H_avg) * dV),
        float(mod.sum(q3_dens) * dV),
        float(mod.sum(w_dens) * dV),
        float(mod.min(D_min_map)),
    )


def rhs_var_logs2_octants(mod, N, Pi, inv_h, octants):


    inv_S = 1.0 / float(len(octants))
    inv_h_f = float(inv_h)
    dN_tot = mod.zeros_like(N)
    dPi_free_tot = mod.zeros_like(Pi)
    Z_pi = mod.sum(Pi * Pi, axis=0)

    for (sx, sy, sz) in octants:
        gx, Mx, cx, phix, dphix = grad_logs2_axis(mod, N, 1, sx, inv_h_f)
        gy, My, cy, phiy, dphiy = grad_logs2_axis(mod, N, 2, sy, inv_h_f)
        gz, Mz, cz, phiz, dphiz = grad_logs2_axis(mod, N, 3, sz, inv_h_f)

        x11, x22, x33 = mod.sum(gx * gx, axis=0), mod.sum(gy * gy, axis=0), mod.sum(gz * gz, axis=0)
        x12, x13, x23 = mod.sum(gx * gy, axis=0), mod.sum(gx * gz, axis=0), mod.sum(gy * gz, axis=0)
        C = mod.maximum(
            1.0
            + (x11 + x22 + x33)
            + (x11 * x22 - x12 * x12)
            + (x11 * x33 - x13 * x13)
            + (x22 * x33 - x23 * x23),
            1.0,
        )
        p1, p2, p3 = mod.sum(Pi * gx, axis=0), mod.sum(Pi * gy, axis=0), mod.sum(Pi * gz, axis=0)
        w_sq = inv_S / mod.sqrt(mod.maximum(C + Z_pi + p1 * p1 + p2 * p2 + p3 * p3, 1e-30))
        del C

        dN_tot += w_sq[None] * Pi
        dN_tot += (w_sq * p1)[None] * gx
        dN_tot += (w_sq * p2)[None] * gy
        dN_tot += (w_sq * p3)[None] * gz


        Kx = (1.0 + x22 + x33)[None] * gx
        Kx -= x12[None] * gy
        Kx -= x13[None] * gz
        Kx += p1[None] * Pi
        Kx *= w_sq[None]
        dp_kx = dphix * mod.sum(Kx * Mx, axis=0)
        fac_x = float(sx) * inv_h_f
        dPi_free_tot -= (fac_x * dp_kx)[None] * Mx
        dPi_free_tot += (fac_x * cx * phix)[None] * Kx
        Bx = (fac_x * dp_kx)[None] * N
        Bx += (fac_x * phix)[None] * Kx
        dPi_free_tot -= mod.roll(Bx, int(sx), axis=1)
        del Kx, dp_kx, Bx, Mx, cx, phix, dphix


        Ky = (1.0 + x11 + x33)[None] * gy
        Ky -= x12[None] * gx
        Ky -= x23[None] * gz
        Ky += p2[None] * Pi
        Ky *= w_sq[None]
        dp_ky = dphiy * mod.sum(Ky * My, axis=0)
        fac_y = float(sy) * inv_h_f
        dPi_free_tot -= (fac_y * dp_ky)[None] * My
        dPi_free_tot += (fac_y * cy * phiy)[None] * Ky
        By = (fac_y * dp_ky)[None] * N
        By += (fac_y * phiy)[None] * Ky
        dPi_free_tot -= mod.roll(By, int(sy), axis=2)
        del Ky, dp_ky, By, My, cy, phiy, dphiy


        Kz = (1.0 + x11 + x22)[None] * gz
        Kz -= x13[None] * gx
        Kz -= x23[None] * gy
        Kz += p3[None] * Pi
        Kz *= w_sq[None]
        dp_kz = dphiz * mod.sum(Kz * Mz, axis=0)
        fac_z = float(sz) * inv_h_f
        dPi_free_tot -= (fac_z * dp_kz)[None] * Mz
        dPi_free_tot += (fac_z * cz * phiz)[None] * Kz
        Bz = (fac_z * dp_kz)[None] * N
        Bz += (fac_z * phiz)[None] * Kz
        dPi_free_tot -= mod.roll(Bz, int(sz), axis=3)
        del Kz, dp_kz, Bz, Mz, cz, phiz, dphiz
        del gx, gy, gz, x11, x22, x33, x12, x13, x23, p1, p2, p3, w_sq

    del Z_pi
    dN = dN_tot - mod.sum(N * dN_tot, axis=0, keepdims=True) * N
    del dN_tot
    dPi = dPi_free_tot - N * (
        mod.sum(N * dPi_free_tot, axis=0, keepdims=True) + mod.sum(Pi * dN, axis=0, keepdims=True)
    )
    del dPi_free_tot
    return dN, dPi


def edge_flux_budget_logs2(mod, N, Pi, h, octants, mask_in, a_rot=0.0):


    inv_h_f = 1.0 / float(h)
    dV = float(h) ** 3
    inv_S = 1.0 / float(len(octants))
    dN, dPi = rhs_var_logs2_octants(mod, N, Pi, inv_h_f, octants)


    J3_N = mod.stack([-N[1], N[0], mod.zeros_like(N[0])], axis=0)

    dQ3_in_dt = float(mod.sum((dN[0] * Pi[1] - dN[1] * Pi[0] + N[0] * dPi[1] - N[1] * dPi[0]) * mask_in) * dV)

    dH_in_dt = 0.0
    flux_H_out = 0.0
    flux_Q3_out = 0.0
    Z_pi = mod.sum(Pi * Pi, axis=0)
    mask_f = mask_in.astype(mod.float64)

    for (sx, sy, sz) in octants:
        gx, Mx, cx, phix, dphix = grad_logs2_axis(mod, N, 1, sx, inv_h_f)
        gy, My, cy, phiy, dphiy = grad_logs2_axis(mod, N, 2, sy, inv_h_f)
        gz, Mz, cz, phiz, dphiz = grad_logs2_axis(mod, N, 3, sz, inv_h_f)

        x11, x22, x33 = mod.sum(gx * gx, axis=0), mod.sum(gy * gy, axis=0), mod.sum(gz * gz, axis=0)
        x12, x13, x23 = mod.sum(gx * gy, axis=0), mod.sum(gx * gz, axis=0), mod.sum(gy * gz, axis=0)
        C = mod.maximum(
            1.0
            + (x11 + x22 + x33)
            + (x11 * x22 - x12 * x12)
            + (x11 * x33 - x13 * x13)
            + (x22 * x33 - x23 * x23),
            1.0,
        )
        p1, p2, p3 = mod.sum(Pi * gx, axis=0), mod.sum(Pi * gy, axis=0), mod.sum(Pi * gz, axis=0)
        w_sq = inv_S / mod.sqrt(mod.maximum(C + Z_pi + p1 * p1 + p2 * p2 + p3 * p3, 1e-30))

        V_s = w_sq[None] * (Pi + p1[None] * gx + p2[None] * gy + p3[None] * gz)
        dH_loc = mod.sum(V_s * dPi, axis=0)

        specs = (
            (1, sx, gx, Mx, cx, phix, dphix, (1.0 + x22 + x33), -x12, -x13, gy, gz, p1),
            (2, sy, gy, My, cy, phiy, dphiy, (1.0 + x11 + x33), -x12, -x23, gx, gz, p2),
            (3, sz, gz, Mz, cz, phiz, dphiz, (1.0 + x11 + x22), -x13, -x23, gx, gy, p3),
        )
        for (ax, s_i, g_a, M_a, c_a, phi_a, dphi_a, c_self, c_o1, c_o2, g_o1, g_o2, p_a) in specs:
            K_a = w_sq[None] * (c_self[None] * g_a + c_o1[None] * g_o1 + c_o2[None] * g_o2 + p_a[None] * Pi)
            k_a = mod.sum(K_a * M_a, axis=0)
            fac = float(s_i) * inv_h_f
            dp_k = dphi_a * k_a
            A_a = fac * (dp_k[None] * M_a - (c_a * phi_a)[None] * K_a)
            B_a = fac * (dp_k[None] * N + phi_a[None] * K_a)

            dN_nbr = mod.roll(dN, -int(s_i), axis=ax)
            J3_nbr = mod.roll(J3_N, -int(s_i), axis=ax)
            dH_loc += mod.sum(A_a * dN, axis=0) + mod.sum(B_a * dN_nbr, axis=0)


            m_y = mod.roll(mask_f, -int(s_i), axis=ax - 1)

            cross = mask_f - m_y
            fH_edge = -dV * mod.sum(B_a * dN_nbr, axis=0)
            fQ_edge = -dV * mod.sum(B_a * J3_nbr, axis=0)
            flux_H_out += float(mod.sum(cross * fH_edge))
            flux_Q3_out += float(mod.sum(cross * fQ_edge))

        dH_in_dt += float(mod.sum(dH_loc * mask_f) * dV)

    dW_in_dt = dH_in_dt - float(a_rot) * dQ3_in_dt
    flux_W_out = flux_H_out - float(a_rot) * flux_Q3_out
    return {
        "dH_in_dt": dH_in_dt,
        "flux_H_out": flux_H_out,
        "res_H": abs(dH_in_dt + flux_H_out),
        "dQ3_in_dt": dQ3_in_dt,
        "flux_Q3_out": flux_Q3_out,
        "res_Q3": abs(dQ3_in_dt + flux_Q3_out),
        "dW_in_dt": dW_in_dt,
        "flux_W_out": flux_W_out,
        "res_W": abs(dW_in_dt + flux_W_out),
    }


def tangent_basis_xp(mod, N):

    use_z = mod.abs(N[2]) < 0.7
    r0 = mod.where(use_z, 0.0, 1.0)
    r1 = mod.zeros_like(N[0])
    r2 = mod.where(use_z, 1.0, 0.0)
    ref = mod.stack([r0, r1, r2], axis=0)
    e1 = ref - mod.sum(ref * N, axis=0, keepdims=True) * N
    e1 /= mod.maximum(mod.sqrt(mod.sum(e1 * e1, axis=0, keepdims=True)), 1e-15)
    e2 = mod.stack(
        [
            N[1] * e1[2] - N[2] * e1[1],
            N[2] * e1[0] - N[0] * e1[2],
            N[0] * e1[1] - N[1] * e1[0],
        ],
        axis=0,
    )
    del use_z, r0, r1, r2, ref
    return e1, e2


def vel_to_pi_logs2_newton(mod, N, V_target, inv_h, octants, n_iter=15):


    V_t = V_target - mod.sum(V_target * N, axis=0, keepdims=True) * N
    e1, e2 = tangent_basis_xp(mod, N)
    inv_S = 1.0 / float(len(octants))
    inv_h_f = float(inv_h)

    oct_data = []

    m11_avg = mod.zeros(N.shape[1:], dtype=mod.float64)
    m12_avg = mod.zeros(N.shape[1:], dtype=mod.float64)
    m22_avg = mod.zeros(N.shape[1:], dtype=mod.float64)
    C_avg = mod.zeros(N.shape[1:], dtype=mod.float64)

    for (sx, sy, sz) in octants:
        gx, _, _, _, _ = grad_logs2_axis(mod, N, 1, sx, inv_h_f)
        gy, _, _, _, _ = grad_logs2_axis(mod, N, 2, sy, inv_h_f)
        gz, _, _, _, _ = grad_logs2_axis(mod, N, 3, sz, inv_h_f)
        x11, x22, x33 = mod.sum(gx * gx, axis=0), mod.sum(gy * gy, axis=0), mod.sum(gz * gz, axis=0)
        x12, x13, x23 = mod.sum(gx * gy, axis=0), mod.sum(gx * gz, axis=0), mod.sum(gy * gz, axis=0)
        C = mod.maximum(
            1.0
            + (x11 + x22 + x33)
            + (x11 * x22 - x12 * x12)
            + (x11 * x33 - x13 * x13)
            + (x22 * x33 - x23 * x23),
            1.0,
        )
        a1x, a2x = mod.sum(gx * e1, axis=0), mod.sum(gx * e2, axis=0)
        a1y, a2y = mod.sum(gy * e1, axis=0), mod.sum(gy * e2, axis=0)
        a1z, a2z = mod.sum(gz * e1, axis=0), mod.sum(gz * e2, axis=0)
        m11 = 1.0 + a1x * a1x + a1y * a1y + a1z * a1z
        m22 = 1.0 + a2x * a2x + a2y * a2y + a2z * a2z
        m12 = a1x * a2x + a1y * a2y + a1z * a2z
        oct_data.append((C, m11, m12, m22))
        C_avg += inv_S * C
        m11_avg += inv_S * m11
        m12_avg += inv_S * m12
        m22_avg += inv_S * m22
        del gx, gy, gz, x11, x22, x33, x12, x13, x23, a1x, a2x, a1y, a2y, a1z, a2z

    v1_t = mod.sum(V_t * e1, axis=0)
    v2_t = mod.sum(V_t * e2, axis=0)


    det_m = mod.maximum(m11_avg * m22_avg - m12_avg * m12_avg, 1e-12)
    q1 = (m22_avg * v1_t - m12_avg * v2_t) / det_m
    q2 = (-m12_avg * v1_t + m11_avg * v2_t) / det_m
    v_minv_v = mod.clip(v1_t * q1 + v2_t * q2, 0.0, 1.0 - 1e-6)
    seed_scale = mod.sqrt(C_avg / (1.0 - v_minv_v))
    p1 = q1 * seed_scale
    p2 = q2 * seed_scale
    del C_avg, m11_avg, m12_avg, m22_avg, det_m, q1, q2, v_minv_v, seed_scale

    max_res = 1.0
    for _ in range(n_iter):
        f1 = mod.zeros_like(p1)
        f2 = mod.zeros_like(p2)
        j11 = mod.zeros_like(p1)
        j12 = mod.zeros_like(p1)
        j22 = mod.zeros_like(p1)
        for (C, m11, m12, m22) in oct_data:
            w1 = m11 * p1 + m12 * p2
            w2 = m12 * p1 + m22 * p2
            H = mod.sqrt(mod.maximum(C + p1 * w1 + p2 * w2, 1e-30))
            inv_H = 1.0 / H
            u1 = w1 * inv_H
            u2 = w2 * inv_H
            f1 += inv_S * u1
            f2 += inv_S * u2
            j11 += (inv_S * inv_H) * (m11 - u1 * u1)
            j12 += (inv_S * inv_H) * (m12 - u1 * u2)
            j22 += (inv_S * inv_H) * (m22 - u2 * u2)
        r1 = f1 - v1_t
        r2 = f2 - v2_t
        max_res = float(mod.max(mod.sqrt(r1 * r1 + r2 * r2)))
        if max_res < 1e-15:
            break
        det = mod.maximum(j11 * j22 - j12 * j12, 1e-30)
        dp1 = (j22 * r1 - j12 * r2) / det
        dp2 = (-j12 * r1 + j11 * r2) / det
        nrm = mod.sqrt(dp1 * dp1 + dp2 * dp2)
        scale = mod.where(nrm > 5.0, 5.0 / mod.maximum(nrm, 1e-12), 1.0)
        p1 -= scale * dp1
        p2 -= scale * dp2

    Pi_out = p1[None] * e1 + p2[None] * e2
    Pi_out -= mod.sum(Pi_out * N, axis=0, keepdims=True) * N
    del oct_data, e1, e2, p1, p2, v1_t, v2_t, V_t
    return Pi_out, max_res


def rk4_step_logs2_xp(mod, N, Pi, dt, inv_h, scheme):

    octants = get_octants(scheme)
    dt_f = float(dt)

    kN, kP = rhs_var_logs2_octants(mod, N, Pi, inv_h, octants)
    N_acc = N + (dt_f / 6.0) * kN
    P_acc = Pi + (dt_f / 6.0) * kP

    N_st = N + (0.5 * dt_f) * kN
    N_st /= mod.maximum(mod.sqrt(mod.sum(N_st * N_st, axis=0, keepdims=True)), 1e-15)
    P_st = Pi + (0.5 * dt_f) * kP
    P_st -= mod.sum(N_st * P_st, axis=0, keepdims=True) * N_st
    del kN, kP

    kN, kP = rhs_var_logs2_octants(mod, N_st, P_st, inv_h, octants)
    del N_st, P_st
    N_acc += (dt_f / 3.0) * kN
    P_acc += (dt_f / 3.0) * kP

    N_st = N + (0.5 * dt_f) * kN
    N_st /= mod.maximum(mod.sqrt(mod.sum(N_st * N_st, axis=0, keepdims=True)), 1e-15)
    P_st = Pi + (0.5 * dt_f) * kP
    P_st -= mod.sum(N_st * P_st, axis=0, keepdims=True) * N_st
    del kN, kP

    kN, kP = rhs_var_logs2_octants(mod, N_st, P_st, inv_h, octants)
    del N_st, P_st
    N_acc += (dt_f / 3.0) * kN
    P_acc += (dt_f / 3.0) * kP

    N_st = N + dt_f * kN
    N_st /= mod.maximum(mod.sqrt(mod.sum(N_st * N_st, axis=0, keepdims=True)), 1e-15)
    P_st = Pi + dt_f * kP
    P_st -= mod.sum(N_st * P_st, axis=0, keepdims=True) * N_st
    del kN, kP

    kN, kP = rhs_var_logs2_octants(mod, N_st, P_st, inv_h, octants)
    del N_st, P_st
    N_acc += (dt_f / 6.0) * kN
    P_acc += (dt_f / 6.0) * kP
    del kN, kP

    c_defect = max(
        float(mod.max(mod.abs(mod.sum(N_acc * N_acc, axis=0) - 1.0))),
        float(mod.max(mod.abs(mod.sum(N_acc * P_acc, axis=0)))),
    )
    N_acc /= mod.maximum(mod.sqrt(mod.sum(N_acc * N_acc, axis=0, keepdims=True)), 1e-15)
    P_acc -= mod.sum(N_acc * P_acc, axis=0, keepdims=True) * N_acc
    return N_acc, P_acc, c_defect
