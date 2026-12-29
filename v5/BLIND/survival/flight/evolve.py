"""Free flight, diagnostics and original numerical admission tests. See README.md."""

import gc, json, math, time, runpy, types
from pathlib import Path
import numpy as np
L2=types.SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name("operator_s2.py"))))
FD8_C = (4.0 / 5.0, -1.0 / 5.0, 4.0 / 105.0, -1.0 / 280.0)


def get_mod(backend):
    if backend == "cupy":
        import cupy as cp
        return cp, True
    return np, False


def free_mem(mod, is_gpu):
    if is_gpu:
        try:
            mod.fft.config.get_plan_cache().clear()
        except Exception:
            pass
        mod.get_default_memory_pool().free_all_blocks()
        mod.get_default_pinned_memory_pool().free_all_blocks()


def bell_pure_np(t):
    t_arr = np.asarray(t, dtype=np.float64)
    out = np.empty_like(t_arr, dtype=np.float64)
    lo = t_arr <= 1e-12
    hi = t_arr >= 1.0 - 1e-12
    mid = (~lo) & (~hi)
    out[lo] = 1.0
    out[hi] = 0.0
    if np.any(mid):
        x = t_arr[mid]
        z = 1.0 / x - 1.0 / (1.0 - x)
        pos = z >= 0.0
        res = np.empty_like(z)
        zp = np.minimum(z[pos], 500.0)
        zn = np.maximum(z[~pos], -500.0)
        res[pos] = 1.0 / (1.0 + np.exp(-zp))
        en = np.exp(zn)
        res[~pos] = en / (1.0 + en)
        out[mid] = res
    return out


def bell_deriv_pure_np(t):
    t_arr = np.asarray(t, dtype=np.float64)
    out = np.zeros_like(t_arr, dtype=np.float64)
    mid = (t_arr > 1e-6) & (t_arr < 1.0 - 1e-6)
    if np.any(mid):
        x = t_arr[mid]
        z = 1.0 / x - 1.0 / (1.0 - x)
        dz = -1.0 / (x * x) - 1.0 / ((1.0 - x) * (1.0 - x))
        zc = np.clip(np.abs(z), 0.0, 300.0)
        em = np.exp(-zc)
        out[mid] = (em / ((1.0 + em) ** 2)) * dz
    return out


def diff_fd8_axis_np(F, axis, inv_h):
    out = FD8_C[0] * (np.roll(F, -1, axis=axis) - np.roll(F, 1, axis=axis))
    out += FD8_C[1] * (np.roll(F, -2, axis=axis) - np.roll(F, 2, axis=axis))
    out += FD8_C[2] * (np.roll(F, -3, axis=axis) - np.roll(F, 3, axis=axis))
    out += FD8_C[3] * (np.roll(F, -4, axis=axis) - np.roll(F, 4, axis=axis))
    out *= inv_h
    return out


def geodesic_exp_s2_np(N, xi):
    xi_t = xi - np.sum(xi * N, axis=0, keepdims=True) * N
    norm = np.sqrt(np.sum(xi_t * xi_t, axis=0, keepdims=True))
    sinc = np.where(norm > 1e-12, np.sin(norm) / np.maximum(norm, 1e-12), 1.0 - norm * norm / 6.0)
    N_new = np.cos(norm) * N + sinc * xi_t
    N_new /= np.maximum(np.sqrt(np.sum(N_new * N_new, axis=0, keepdims=True)), 1e-15)
    return N_new


def trilinear_wrap_np(field3d, ix, iy, iz):
    Nx, Ny, Nz = field3d.shape
    i0 = np.floor(ix).astype(np.int64) % Nx
    j0 = np.floor(iy).astype(np.int64) % Ny
    k0 = np.floor(iz).astype(np.int64) % Nz
    i1 = (i0 + 1) % Nx
    j1 = (j0 + 1) % Ny
    k1 = (k0 + 1) % Nz
    fx = ix - np.floor(ix)
    fy = iy - np.floor(iy)
    fz = iz - np.floor(iz)
    omx, omy, omz = 1.0 - fx, 1.0 - fy, 1.0 - fz
    return (
        omx * omy * omz * field3d[i0, j0, k0]
        + fx * omy * omz * field3d[i1, j0, k0]
        + omx * fy * omz * field3d[i0, j1, k0]
        + fx * fy * omz * field3d[i1, j1, k0]
        + omx * omy * fz * field3d[i0, j0, k1]
        + fx * omy * fz * field3d[i1, j0, k1]
        + omx * fy * fz * field3d[i0, j1, k1]
        + fx * fy * fz * field3d[i1, j1, k1]
    )


def quick_theta_max_deg_xp(xp, N):
    d1 = float(xp.min(xp.sum(N * xp.roll(N, -1, axis=1), axis=0)))
    d2 = float(xp.min(xp.sum(N * xp.roll(N, -1, axis=2), axis=0)))
    d3 = float(xp.min(xp.sum(N * xp.roll(N, -1, axis=3), axis=0)))
    dm = max(-1.0, min(1.0, min(d1, d2, d3)))
    return math.degrees(math.acos(dm))


def eval_fem_pure_np(prof_data, r_arr, z_arr):
    scale = float(prof_data["scale"])
    gamma = float(prof_data["gamma"])
    end = float(prof_data["end"])
    nr = int(prof_data["nr"])
    nt = int(prof_data["nt"])
    deg = int(prof_data["deg"])
    power = float(prof_data["power"])
    u_unp = prof_data["u_unpacked"]

    r_a = np.asarray(r_arr, dtype=np.float64)
    z_raw = np.asarray(z_arr, dtype=np.float64)
    z_abs = np.abs(z_raw)
    z_sgn = np.where(z_raw >= 0.0, 1.0, -1.0)
    s = np.hypot(r_a, z_abs / gamma)
    th = np.arctan2(z_abs / gamma, r_a)

    x = np.arctan(s / scale) / end * nr
    xt = th * (nt * 2.0 / math.pi)
    i = np.minimum(np.floor(x).astype(np.int64), nr - 1)
    j = np.minimum(np.floor(xt).astype(np.int64), nt - 1)
    q = x - i
    t = xt - j
    nodes = np.linspace(0.0, 1.0, deg + 1)

    def lagrange_vals(xi):
        out = np.ones(xi.shape + (deg + 1,), dtype=np.float64)
        for m in range(deg + 1):
            val = np.ones_like(xi)
            for k in range(deg + 1):
                if k != m:
                    val *= (xi - nodes[k]) / (nodes[m] - nodes[k])
            out[..., m] = val
        return out

    f = lagrange_vals(q)
    gg = lagrange_vals(t)
    d = np.zeros(r_a.shape + (2,), dtype=np.float64)
    for b_idx in range(deg + 1):
        for c_idx in range(deg + 1):
            w_bc = f[..., b_idx] * gg[..., c_idx]
            d += w_bc[..., None] * u_unp[deg * i + b_idx, deg * j + c_idx]
    sc = (1.0 + (s / scale) ** 2) ** (-0.5 * power)
    c_out = np.empty_like(d)
    c_out[..., 0] = 1.0 + d[..., 0] * (sc * sc)
    c_out[..., 1] = d[..., 1] * sc * z_sgn
    return c_out


def add_smooth_3d_noise_np(N, Vt, R_sph, f_tap, r_norm, amp, seed):
    Nx, Ny, Nz = N.shape[1], N.shape[2], N.shape[3]
    rng = np.random.default_rng(int(seed))
    kx1 = np.fft.fftfreq(Nx) * Nx
    ky1 = np.fft.fftfreq(Ny) * Ny
    kz1 = np.fft.fftfreq(Nz) * Nz
    KX, KY, KZ = np.meshgrid(kx1, ky1, kz1, indexing="ij")
    K2 = KX * KX + KY * KY + KZ * KZ
    band = (K2 >= 1.0) & (K2 <= 16.0)
    env_n = np.exp(-(R_sph * R_sph) / max(r_norm * r_norm * 0.7, 9.0)) * f_tap
    mask_r = R_sph <= float(r_norm)

    def make_vec(N_ref):
        arr = np.zeros((3, Nx, Ny, Nz), dtype=np.float64)
        n_b = int(np.sum(band))
        for comp in range(3):
            spec = np.zeros((Nx, Ny, Nz), dtype=np.complex128)
            vals = (rng.standard_normal(n_b) + 1j * rng.standard_normal(n_b)) / np.sqrt(np.maximum(K2[band], 1.0))
            spec[band] = vals
            arr[comp] = np.fft.ifftn(spec).real * env_n
        arr -= np.sum(arr * N_ref, axis=0, keepdims=True) * N_ref
        rms = math.sqrt(max(float(np.mean(np.sum(arr[:, mask_r] ** 2, axis=0))), 1e-30))
        return arr * (float(amp) / rms)

    dN_xi = make_vec(N)
    N_new = geodesic_exp_s2_np(N, dN_xi)
    dV_xi = make_vec(N_new)
    Vt_new = Vt + dV_xi
    Vt_new -= np.sum(Vt_new * N_new, axis=0, keepdims=True) * N_new
    return N_new, Vt_new


def build_sr_ic_np(cfg, prof_data):

    Nx = int(cfg.get("Nx", cfg.get("N", 0)))
    Ny = int(cfg.get("Ny", cfg.get("N", 0)))
    Nz = int(cfg.get("Nz", cfg.get("N", 0)))
    h = float(cfg["h"])
    inv_h = 1.0 / h
    a_rot = float(prof_data["a"])
    v_z = float(prof_data["v"])
    pert_kind = cfg.get("pert_kind", "none")
    amp = float(cfg.get("pert_amp", 0.0))
    dv_x = float(cfg.get("dv_x", 0.0))
    r_tap_in = float(cfg["r_tap_in"])
    r_tap_out = float(cfg["r_tap_out"])

    x_np = (np.arange(Nx) - 0.5 * Nx) * h
    y_np = (np.arange(Ny) - 0.5 * Ny) * h
    z_np = (np.arange(Nz) - 0.5 * Nz) * h
    X = np.broadcast_to(x_np[:, None, None], (Nx, Ny, Nz))
    Y = np.broadcast_to(y_np[None, :, None], (Nx, Ny, Nz))
    Z = np.broadcast_to(z_np[None, None, :], (Nx, Ny, Nz))
    RHO = np.hypot(X, Y)
    R_sph = np.sqrt(X * X + Y * Y + Z * Z)
    f_tap = bell_pure_np((R_sph - r_tap_in) / max(r_tap_out - r_tap_in, 1e-12))

    RHO_eval = RHO
    if pert_kind == "m2_crow" and abs(amp) > 0.0:
        eps = amp * np.exp(-R_sph * R_sph / 25.0)
        RHO_eval = np.hypot(X * (1.0 + eps), Y * (1.0 - eps))

    c = eval_fem_pure_np(prof_data, RHO_eval, Z)
    c[..., 0] = 1.0 + f_tap * (c[..., 0] - 1.0)
    c[..., 1] = f_tap * c[..., 1]
    l2 = 1.0 + c[..., 0] ** 2 + c[..., 1] ** 2
    N = np.stack([2.0 * c[..., 0] / l2, 2.0 * c[..., 1] / l2, (2.0 - l2) / l2], axis=0)
    N /= np.maximum(np.sqrt(np.sum(N * N, axis=0, keepdims=True)), 1e-15)

    gz = diff_fd8_axis_np(N, 3, inv_h)
    Vt = np.stack([-a_rot * N[1], a_rot * N[0], np.zeros_like(N[2])], axis=0) - v_z * gz
    if abs(dv_x) > 0.0:
        gx = diff_fd8_axis_np(N, 1, inv_h)
        Vt = Vt - dv_x * gx

    if pert_kind == "m2_crow" and abs(amp) > 0.0:
        phi = np.arctan2(Y, X)
        norm_2 = 9.0 * math.exp(-1.0)
        psi_2 = ((RHO * RHO) * np.exp(-R_sph * R_sph / 12.0) / norm_2) * np.cos(2.0 * phi)
        e1_tan = np.stack([1.0 - N[0] * N[0], -N[0] * N[1], -N[0] * N[2]], axis=0)
        Vt = Vt - (amp * psi_2)[None] * e1_tan
    Vt -= np.sum(Vt * N, axis=0, keepdims=True) * N

    if pert_kind == "noise3d" and abs(amp) > 0.0:
        N, Vt = add_smooth_3d_noise_np(N, Vt, R_sph, f_tap, r_norm=7.5, amp=amp, seed=cfg.get("seed", 20261229))
    return N, Vt, (x_np, y_np, z_np)


def periodic_centroid_3d_cpu(weight, X, Y, Z, Ls, dV):
    Lx, Ly, Lz = float(Ls[0]), float(Ls[1]), float(Ls[2])
    out = []
    for coord, Li in ((X, Lx), (Y, Ly), (Z, Lz)):
        ki = 2.0 * math.pi / Li
        sc = float(np.sum(weight * np.cos(ki * coord)) * dV)
        ss = float(np.sum(weight * np.sin(ki * coord)) * dV)
        out.append(math.atan2(ss, sc) / ki)
    return out[0], out[1], out[2]


def ball_work_centroid_3d_cpu(w_d, X, Y, Z, Ls, dV, cx0, cy0, cz0, R_ball=8.0, n_iter=3):
    Lx, Ly, Lz = float(Ls[0]), float(Ls[1]), float(Ls[2])
    cx, cy, cz = float(cx0), float(cy0), float(cz0)
    for _ in range(int(n_iter)):
        dx = X - cx
        dx -= Lx * np.round(dx / Lx)
        dy = Y - cy
        dy -= Ly * np.round(dy / Ly)
        dz = Z - cz
        dz -= Lz * np.round(dz / Lz)
        R = np.sqrt(dx * dx + dy * dy + dz * dz)
        chi = bell_pure_np((R / float(R_ball) - 0.9) / 0.2)
        wt = chi * np.maximum(w_d, 0.0)
        sw = max(float(np.sum(wt) * dV), 1e-18)
        cx += float(np.sum(wt * dx) * dV) / sw
        cy += float(np.sum(wt * dy) * dV) / sw
        cz += float(np.sum(wt * dz) * dV) / sw
        cx -= Lx * round(cx / Lx)
        cy -= Ly * round(cy / Ly)
        cz -= Lz * round(cz / Lz)
    return cx, cy, cz


def unwrap_val(val, prev_w, prev_u, L):
    if prev_w is None:
        return float(val)
    d = float(val) - float(prev_w)
    d -= float(L) * round(d / float(L))
    return float(prev_u) + d


def compute_ball_work_cpu(w_cpu, X, Y, Z, Ls, dV, cx, cy, cz, R_ball):
    Lx, Ly, Lz = float(Ls[0]), float(Ls[1]), float(Ls[2])
    dx = X - cx
    dx -= Lx * np.round(dx / Lx)
    dy = Y - cy
    dy -= Ly * np.round(dy / Ly)
    dz = Z - cz
    dz -= Lz * np.round(dz / Lz)
    R = np.sqrt(dx * dx + dy * dy + dz * dz)
    chi = bell_pure_np((R / float(R_ball) - 0.9) / 0.2)
    return float(np.sum(chi * w_cpu) * dV)


def compute_azimuthal_modes_cpu(N_cpu, w_cpu, coords, Ls, h, cx, cy, cz, t_cur, a_rot, r_max=7.0):
    x0, y0, z0 = float(coords[0][0]), float(coords[1][0]), float(coords[2][0])
    n_rho, n_z, n_phi = 20, 40, 32
    rho_1d = np.linspace(0.25, float(r_max), n_rho)
    drho = float(rho_1d[1] - rho_1d[0])
    z_1d = np.linspace(-float(r_max), float(r_max), n_z)
    dz = float(z_1d[1] - z_1d[0])
    phi_1d = np.linspace(0.0, 2.0 * math.pi, n_phi, endpoint=False)

    RR, ZZ, PP = np.meshgrid(rho_1d, z_1d, phi_1d, indexing="ij")
    ix = (cx + RR * np.cos(PP) - x0) / h
    iy = (cy + RR * np.sin(PP) - y0) / h
    iz = (cz + ZZ - z0) / h

    N_cyl = np.stack([trilinear_wrap_np(N_cpu[c], ix, iy, iz) for c in range(3)], axis=0)
    w_cyl = trilinear_wrap_np(w_cpu, ix, iy, iz)

    ang = float(a_rot) * float(t_cur)
    ca, sa = math.cos(ang), math.sin(ang)
    dN_r = np.stack([ca * N_cyl[0] + sa * N_cyl[1] - 1.0, -sa * N_cyl[0] + ca * N_cyl[1], N_cyl[2]], axis=0)

    ball_mask = (rho_1d[:, None] ** 2 + z_1d[None, :] ** 2) <= (float(r_max) ** 2)
    wt_rz = (2.0 * math.pi * rho_1d[:, None] * drho * dz) * ball_mask
    hat_N = np.fft.rfft(dN_r, axis=-1) / float(n_phi)
    hat_w = np.fft.rfft(w_cyl, axis=-1) / float(n_phi)

    E_N = {str(m): float(np.sum(wt_rz * (1.0 if m == 0 else 2.0) * np.sum(np.abs(hat_N[:, :, :, m]) ** 2, axis=0))) for m in range(5)}
    E_w = {str(m): float(np.sum(wt_rz * (1.0 if m == 0 else 2.0) * (np.abs(hat_w[:, :, m]) ** 2))) for m in range(5)}
    e0_n = max(E_N["0"], 1e-30)
    e0_w = max(E_w["0"], 1e-30)
    return {
        "A_N": {str(m): round(math.sqrt(max(E_N[str(m)], 0.0) / e0_n), 6) for m in range(1, 5)},
        "A_w": {str(m): round(math.sqrt(max(E_w[str(m)], 0.0) / e0_w), 6) for m in range(1, 5)},
    }


def compute_full_diagnostics_cpu(N_cpu, Pi_cpu, coords, Ls, h, a_rot, octants, cx, cy, cz, v_z, R_flux=8.0, compute_flux=True):

    x_np, y_np, z_np = coords
    Lx, Ly, Lz = float(Ls[0]), float(Ls[1]), float(Ls[2])
    Nx, Ny, Nz = len(x_np), len(y_np), len(z_np)
    inv_h = 1.0 / float(h)
    dV = float(h) ** 3
    b_rot = math.sqrt(max(1.0 - float(a_rot) ** 2, 1e-15))
    inv_S = 1.0 / float(len(octants))

    H_avg = np.zeros((Nx, Ny, Nz), dtype=np.float64)
    dN_tot = np.zeros_like(N_cpu) if compute_flux else None
    Px_f = np.zeros_like(N_cpu) if compute_flux else None
    Py_f = np.zeros_like(N_cpu) if compute_flux else None
    Pz_f = np.zeros_like(N_cpu) if compute_flux else None
    Z_pi = np.sum(Pi_cpu * Pi_cpu, axis=0)

    X = np.broadcast_to(x_np[:, None, None], (Nx, Ny, Nz))
    Y = np.broadcast_to(y_np[None, :, None], (Nx, Ny, Nz))
    Z = np.broadcast_to(z_np[None, None, :], (Nx, Ny, Nz))
    dx = X - cx
    dx -= Lx * np.round(dx / Lx)
    dy = Y - cy
    dy -= Ly * np.round(dy / Ly)
    dz = Z - cz
    dz -= Lz * np.round(dz / Lz)
    R = np.sqrt(dx * dx + dy * dy + dz * dz)
    w_m8 = bell_pure_np((R / 8.0 - 0.9) / 0.2)
    w_m10 = bell_pure_np((R / 10.0 - 0.9) / 0.2)

    px = py = pz = Q_geo = 0.0
    px8 = pz8 = px10 = pz10 = 0.0
    for (sx, sy, sz) in octants:
        gx = L2.grad_logs2_axis(np, N_cpu, 1, sx, inv_h)[0]
        gy = L2.grad_logs2_axis(np, N_cpu, 2, sy, inv_h)[0]
        gz = L2.grad_logs2_axis(np, N_cpu, 3, sz, inv_h)[0]
        sx_d = -np.sum(Pi_cpu * gx, axis=0)
        sy_d = -np.sum(Pi_cpu * gy, axis=0)
        sz_d = -np.sum(Pi_cpu * gz, axis=0)
        px += inv_S * float(np.sum(sx_d) * dV)
        py += inv_S * float(np.sum(sy_d) * dV)
        pz += inv_S * float(np.sum(sz_d) * dV)
        px8 += inv_S * float(np.sum(sx_d * w_m8) * dV)
        pz8 += inv_S * float(np.sum(sz_d * w_m8) * dV)
        px10 += inv_S * float(np.sum(sx_d * w_m10) * dV)
        pz10 += inv_S * float(np.sum(sz_d * w_m10) * dV)

        c12 = np.sum(np.cross(gx, gy, axis=0) ** 2, axis=0)
        c23 = np.sum(np.cross(gy, gz, axis=0) ** 2, axis=0)
        c31 = np.sum(np.cross(gz, gx, axis=0) ** 2, axis=0)
        Q_geo += inv_S * float(np.sum(np.sqrt(c12 + c23 + c31)) * dV)

        x11, x22, x33 = np.sum(gx * gx, axis=0), np.sum(gy * gy, axis=0), np.sum(gz * gz, axis=0)
        x12, x13, x23 = np.sum(gx * gy, axis=0), np.sum(gx * gz, axis=0), np.sum(gy * gz, axis=0)
        C = np.maximum(
            1.0 + (x11 + x22 + x33) + (x11 * x22 - x12 * x12)
            + (x11 * x33 - x13 * x13) + (x22 * x33 - x23 * x23),
            1.0,
        )
        p1, p2, p3 = np.sum(Pi_cpu * gx, axis=0), np.sum(Pi_cpu * gy, axis=0), np.sum(Pi_cpu * gz, axis=0)
        H0 = np.sqrt(np.maximum(C + Z_pi + p1 * p1 + p2 * p2 + p3 * p3, 1e-30))
        H_avg += inv_S * H0
        if compute_flux:
            w_sq = inv_S / H0
            dN_tot += w_sq[None] * (Pi_cpu + p1[None] * gx + p2[None] * gy + p3[None] * gz)
            Px_f += w_sq[None] * ((1.0 + x22 + x33)[None] * gx - x12[None] * gy - x13[None] * gz + p1[None] * Pi_cpu)
            Py_f += w_sq[None] * ((1.0 + x11 + x33)[None] * gy - x12[None] * gx - x23[None] * gz + p2[None] * Pi_cpu)
            Pz_f += w_sq[None] * ((1.0 + x11 + x22)[None] * gz - x13[None] * gx - x23[None] * gy + p3[None] * Pi_cpu)

    q3 = N_cpu[0] * Pi_cpu[1] - N_cpu[1] * Pi_cpu[0]
    w_d = H_avg - float(a_rot) * q3 - b_rot
    W_tot = float(np.sum(w_d) * dV)
    H_exc = float(np.sum(H_avg - 1.0 / b_rot) * dV)
    Q3_exc = float(np.sum(q3 - float(a_rot) / b_rot) * dV)

    Phi_cm = 0.0
    if compute_flux:
        dN_tot -= np.sum(dN_tot * N_cpu, axis=0, keepdims=True) * N_cpu
        K_N = np.stack([-N_cpu[1], N_cpu[0], np.zeros_like(N_cpu[2])], axis=0)
        V_rel = dN_tot - float(a_rot) * K_N
        Sw_x = -np.sum(V_rel * Px_f, axis=0)
        Sw_y = -np.sum(V_rel * Py_f, axis=0)
        Sw_z = -np.sum(V_rel * Pz_f, axis=0)

        arg = (R / float(R_flux) - 0.9) / 0.2
        out_fac = -(bell_deriv_pure_np(arg) / (0.2 * float(R_flux))) / np.maximum(R, 1e-12)
        Phi_cm = float(np.sum(out_fac * (dx * Sw_x + dy * Sw_y + dz * (Sw_z - float(v_z) * w_d))) * dV)

    P_mag = math.sqrt(px * px + py * py + pz * pz)
    P_over_W = P_mag / max(abs(W_tot), 1e-12)
    q_val = Q_geo / max(abs(W_tot), 1e-12)
    nu_695 = 4.0 * q_val - 3.0 + P_over_W * P_over_W
    P_over_H = P_mag / max(abs(H_exc), 1e-12)
    q_H = Q_geo / max(abs(H_exc), 1e-12)
    nu_695_H = 4.0 * q_H - 3.0 + P_over_H * P_over_H

    return {
        "W_tot": round(W_tot, 4),
        "H_exc": round(H_exc, 4),
        "Q3_exc": round(Q3_exc, 4),
        "Px": round(px, 5),
        "Py": round(py, 5),
        "Pz": round(pz, 5),
        "Px8_cm": round(px8, 5),
        "Pz8_cm": round(pz8, 5),
        "Px10_cm": round(px10, 5),
        "Pz10_cm": round(pz10, 5),
        "P_over_W": round(P_over_W, 5),
        "Q_geo": round(Q_geo, 4),
        "q": round(q_val, 5),
        "nu_695": round(nu_695, 5),
        "nu_695_Hexc": round(nu_695_H, 5),
        "Phi8_cm": round(Phi_cm, 5),
    }


def geodesic_blend_to_vac_cpu(N_in, V_in, N_vac_vec, V_vac_vec, chi_keep):
    N_vac = np.broadcast_to(N_vac_vec[:, None, None, None], N_in.shape)
    V_vac = np.broadcast_to(V_vac_vec[:, None, None, None], V_in.shape)
    dot = np.clip(np.sum(N_vac * N_in, axis=0, keepdims=True), -1.0, 1.0)
    theta = np.arccos(dot)
    diff = N_in - dot * N_vac
    diff_norm = np.sqrt(np.sum(diff * diff, axis=0, keepdims=True))
    u_dir = np.where(diff_norm > 1e-13, diff / np.maximum(diff_norm, 1e-13), 0.0)
    th_scaled = chi_keep[None] * theta
    N_out = np.cos(th_scaled) * N_vac + np.sin(th_scaled) * u_dir
    mask_in = chi_keep >= 1.0 - 1e-14
    mask_out = chi_keep <= 1e-14
    N_out[:, mask_in] = N_in[:, mask_in]
    N_out[:, mask_out] = N_vac[:, mask_out]
    N_out /= np.maximum(np.sqrt(np.sum(N_out * N_out, axis=0, keepdims=True)), 1e-15)

    V_out = chi_keep[None] * V_in + (1.0 - chi_keep[None]) * V_vac
    V_out[:, mask_in] = V_in[:, mask_in]
    V_out[:, mask_out] = V_vac[:, mask_out]
    V_out -= np.sum(V_out * N_out, axis=0, keepdims=True) * N_out
    return N_out, V_out


def evolve_passport_run(cfg, N_g, Pi_g, coords, xp, is_gpu, out_dir, collar_spec=None):

    t0 = time.time()
    mode = cfg["mode"]
    x_np, y_np, z_np = coords
    Nx, Ny, Nz = len(x_np), len(y_np), len(z_np)
    h = float(cfg["h"])
    Lx, Ly, Lz = Nx * h, Ny * h, Nz * h
    Ls = (Lx, Ly, Lz)
    inv_h = 1.0 / h
    dV = h ** 3
    dt = float(cfg["dt"])
    T = float(cfg["T"])
    a_rot = float(cfg["a"])
    b_rot = math.sqrt(1.0 - a_rot * a_rot)
    v_z = float(cfg["v_z"])
    n_steps = int(round(T / dt))
    sample_every = max(1, int(round(float(cfg["sample_dt"]) / dt)))
    cut_step = int(round(float(collar_spec["t_cut"]) / dt)) if collar_spec is not None else -1
    octants = L2.get_octants("tplus")

    H0, D0_map = L2.hamiltonian_density_logs2(xp, N_g, Pi_g, inv_h, octants)
    w0 = H0 - a_rot * (N_g[0] * Pi_g[1] - N_g[1] * Pi_g[0]) - b_rot
    W0_ref = float(xp.sum(w0) * dV)
    D_min0 = float(xp.min(D0_map))
    th0 = quick_theta_max_deg_xp(xp, N_g)
    w_min0 = float(xp.min(w0))
    del H0, D0_map, w0
    free_mem(xp, is_gpu)

    first_fail_t = None
    first_fail_reason = None
    if not (D_min0 >= 0.05 and th0 <= 45.0 and w_min0 >= -1e-9):
        first_fail_t = 0.0
        first_fail_reason = f"t=0 D={D_min0:.5f} th={th0:.2f} w={w_min0:.2e}"

    global_D_min, global_th_max, global_c_def = D_min0, th0, 0.0
    seg_D_min, seg_th_max, seg_w_min, seg_c_def = D_min0, th0, w_min0, 0.0

    X_cpu = np.broadcast_to(x_np[:, None, None], (Nx, Ny, Nz))
    Y_cpu = np.broadcast_to(y_np[None, :, None], (Nx, Ny, Nz))
    Z_cpu = np.broadcast_to(z_np[None, None, :], (Nx, Ny, Nz))

    prev_w = {"xC": None, "zC": None, "xW_all": None, "xW8": None}
    unw = {"xC": 0.0, "zC": 0.0, "xW_all": 0.0, "xW8": 0.0}
    frames = []
    collar_audit = None

    for step in range(n_steps + 1):
        t_cur = round(step * dt, 5)
        if step > 0:
            N_g, Pi_g, c_def = L2.rk4_step_logs2_xp(xp, N_g, Pi_g, dt, inv_h, "tplus")
            c_def_f = float(c_def)
            H_s, D_s = L2.hamiltonian_density_logs2(xp, N_g, Pi_g, inv_h, octants)
            w_s = H_s - a_rot * (N_g[0] * Pi_g[1] - N_g[1] * Pi_g[0]) - b_rot
            d_step = float(xp.min(D_s))
            th_step = quick_theta_max_deg_xp(xp, N_g)
            w_step = float(xp.min(w_s))
            del H_s, D_s, w_s
            seg_D_min = min(seg_D_min, d_step)
            seg_th_max = max(seg_th_max, th_step)
            seg_w_min = min(seg_w_min, w_step)
            seg_c_def = max(seg_c_def, c_def_f)
            global_D_min = min(global_D_min, d_step)
            global_th_max = max(global_th_max, th_step)
            global_c_def = max(global_c_def, c_def_f)
            if first_fail_t is None and (d_step < 0.05 or th_step > 45.0 or w_step < -1e-9 or c_def_f > 2e-5):
                first_fail_t = t_cur
                first_fail_reason = f"step={step} D={d_step:.5f} th={th_step:.2f} w={w_step:.2e}"


        if collar_spec is not None and step == cut_step:
            R_in = float(collar_spec["R_in"])
            R_out = float(collar_spec["R_out"])
            H_b, _ = L2.hamiltonian_density_logs2(xp, N_g, Pi_g, inv_h, octants)
            w_b = H_b - a_rot * (N_g[0] * Pi_g[1] - N_g[1] * Pi_g[0]) - b_rot
            W_before_cut = float(xp.sum(w_b) * dV)
            del H_b, w_b
            V_g, _ = L2.rhs_var_logs2_octants(xp, N_g, Pi_g, inv_h, octants)
            N_cpu = N_g.get() if is_gpu else np.asarray(N_g).copy()
            V_cpu = V_g.get() if is_gpu else np.asarray(V_g).copy()
            del V_g
            free_mem(xp, is_gpu)

            u4_c = np.maximum(N_cpu[2], 0.0) ** 4
            cx_c, cy_c, cz_c = periodic_centroid_3d_cpu(u4_c, X_cpu, Y_cpu, Z_cpu, Ls, dV)
            dx = X_cpu - cx_c
            dx -= Lx * np.round(dx / Lx)
            dy = Y_cpu - cy_c
            dy -= Ly * np.round(dy / Ly)
            dz = Z_cpu - cz_c
            dz -= Lz * np.round(dz / Lz)
            R_cm = np.sqrt(dx * dx + dy * dy + dz * dz)

            phi_ex = a_rot * t_cur
            N_vac_v = np.array([math.cos(phi_ex), math.sin(phi_ex), 0.0], dtype=np.float64)
            V_vac_v = np.array([-a_rot * math.sin(phi_ex), a_rot * math.cos(phi_ex), 0.0], dtype=np.float64)
            u_ramp = np.clip((R_cm - R_in) / max(R_out - R_in, 1e-12), 0.0, 1.0)
            chi_k = 0.5 * (1.0 + np.cos(math.pi * u_ramp))
            N_st_cpu, V_st_cpu = geodesic_blend_to_vac_cpu(N_cpu, V_cpu, N_vac_v, V_vac_v, chi_k)
            max_N_diff_in = float(np.max(np.abs(N_st_cpu[:, R_cm <= R_in] - N_cpu[:, R_cm <= R_in])))
            del N_cpu, V_cpu
            gc.collect()

            N_g = xp.asarray(N_st_cpu)
            V_st_g = xp.asarray(V_st_cpu)
            del N_st_cpu, V_st_cpu
            gc.collect()
            Pi_g, inv_res_cut = L2.vel_to_pi_logs2_newton(xp, N_g, V_st_g, inv_h, octants, n_iter=24)
            del V_st_g
            gc.collect()
            free_mem(xp, is_gpu)
            if (not math.isfinite(float(inv_res_cut))) or float(inv_res_cut) >= 1e-8:
                raise RuntimeError(f"Collar Newton failed: {inv_res_cut}")

            H_a, D_a = L2.hamiltonian_density_logs2(xp, N_g, Pi_g, inv_h, octants)
            w_a = H_a - a_rot * (N_g[0] * Pi_g[1] - N_g[1] * Pi_g[0]) - b_rot
            W_after_cut = float(xp.sum(w_a) * dV)
            w_a_cpu = w_a.get() if is_gpu else np.asarray(w_a).copy()
            max_w_out = float(np.max(np.abs(w_a_cpu[R_cm >= (R_out + h)]))) if np.any(R_cm >= (R_out + h)) else 0.0
            del H_a, D_a, w_a, w_a_cpu
            free_mem(xp, is_gpu)

            W0_ref = W_after_cut
            collar_audit = {
                "t_cut": t_cur,
                "R_in": R_in,
                "R_out": R_out,
                "center_at_cut": [round(cx_c, 4), round(cy_c, 4), round(cz_c, 4)],
                "newton_res_cut": float(inv_res_cut),
                "W_before_cut": round(W_before_cut, 4),
                "W_after_cut": round(W_after_cut, 4),
                "W_stripped": round(W_before_cut - W_after_cut, 4),
                "W_stripped_pct": round(100.0 * (W_before_cut - W_after_cut) / max(W_before_cut, 1e-12), 4),
                "max_N_diff_in": max_N_diff_in,
                "max_abs_w_out": max_w_out,
            }
            print(f"  [COLLAR CUT t={t_cur:.2f}] W: {W_before_cut:.3f} -> {W_after_cut:.3f} (stripped {W_before_cut - W_after_cut:.3f}, newton={float(inv_res_cut):.2e})", flush=True)

        if (step % sample_every == 0) or (step == n_steps) or (collar_spec is not None and step == cut_step):
            H_avg, D_map = L2.hamiltonian_density_logs2(xp, N_g, Pi_g, inv_h, octants)
            q3 = N_g[0] * Pi_g[1] - N_g[1] * Pi_g[0]
            w_d = H_avg - a_rot * q3 - b_rot
            W_tot = float(xp.sum(w_d) * dV)
            dW_rel = abs(W_tot - W0_ref) / max(abs(W0_ref), 1e-12)
            D_now = float(xp.min(D_map))
            D_max_now = float(xp.max(D_map))
            vol_d_gt_1 = float(xp.sum(D_map > 1.0) * dV)
            th_now = quick_theta_max_deg_xp(xp, N_g)
            w_now_min = float(xp.min(w_d))

            N_cpu = N_g.get() if is_gpu else np.asarray(N_g).copy()
            Pi_cpu = Pi_g.get() if is_gpu else np.asarray(Pi_g).copy()
            w_cpu = w_d.get() if is_gpu else np.asarray(w_d).copy()
            del H_avg, D_map, q3, w_d
            free_mem(xp, is_gpu)

            u4 = np.maximum(N_cpu[2], 0.0) ** 4
            x_cm, y_cm, z_cm = periodic_centroid_3d_cpu(u4, X_cpu, Y_cpu, Z_cpu, Ls, dV)
            unw["xC"] = unwrap_val(x_cm, prev_w["xC"], unw["xC"], Lx)
            unw["zC"] = unwrap_val(z_cm, prev_w["zC"], unw["zC"], Lz)
            prev_w["xC"], prev_w["zC"] = x_cm, z_cm

            diag = compute_full_diagnostics_cpu(
                N_cpu, Pi_cpu, coords, Ls, h, a_rot, octants, x_cm, y_cm, z_cm, v_z,
                R_flux=8.0, compute_flux=(mode in ("core", "collar")),
            )

            ok_fr = bool(
                seg_D_min >= 0.05 and seg_th_max <= 45.0 and seg_w_min >= -1e-9
                and dW_rel <= 0.005 and seg_c_def <= 2e-5
            )
            fr = {
                "t": t_cur,
                "W_tot": round(W_tot, 4),
                "H_exc": diag["H_exc"],
                "Q3_exc": diag["Q3_exc"],
                "dW_rel": float(dW_rel),
                "D_min": round(D_now, 5),
                "D_max": round(D_max_now, 5),
                "vol_d_gt_1": round(vol_d_gt_1, 4),
                "D_min_interframe": round(seg_D_min, 5),
                "theta_max_deg": round(th_now, 3),
                "theta_max_interframe_deg": round(seg_th_max, 3),
                "c_defect": float(seg_c_def),
                "x_cm": round(x_cm, 5),
                "y_cm": round(y_cm, 5),
                "z_unwrapped": round(unw["zC"], 5),
                "Px": diag["Px"],
                "Py": diag["Py"],
                "Pz": diag["Pz"],
                "Px8_cm": diag["Px8_cm"],
                "Pz8_cm": diag["Pz8_cm"],
                "Px10_cm": diag["Px10_cm"],
                "Pz10_cm": diag["Pz10_cm"],
                "Q_geo": diag["Q_geo"],
                "q": diag["q"],
                "P_over_W": diag["P_over_W"],
                "nu_695": diag["nu_695"],
                "nu_695_Hexc": diag["nu_695_Hexc"],
                "W8_cm": round(compute_ball_work_cpu(w_cpu, X_cpu, Y_cpu, Z_cpu, Ls, dV, x_cm, y_cm, z_cm, 8.0), 4),
                "admissible": ok_fr,
            }

            if mode in ("core", "collar"):
                dx = X_cpu - x_cm
                dx -= Lx * np.round(dx / Lx)
                dy = Y_cpu - y_cm
                dy -= Ly * np.round(dy / Ly)
                dz = Z_cpu - z_cm
                dz -= Lz * np.round(dz / Lz)
                RHO_rel = np.hypot(dx, dy)
                s_u4 = max(float(np.sum(u4) * dV), 1e-18)
                r_mean = float(np.sum(u4 * RHO_rel) * dV) / s_u4
                sig_z = math.sqrt(max(float(np.sum(u4 * (dz * dz)) * dV) / s_u4, 0.0))
                m_f, m_b = dz > 0.0, dz < 0.0
                r_f = float(np.sum(u4[m_f] * RHO_rel[m_f]) * dV) / max(float(np.sum(u4[m_f]) * dV), 1e-18)
                r_b = float(np.sum(u4[m_b] * RHO_rel[m_b]) * dV) / max(float(np.sum(u4[m_b]) * dV), 1e-18)
                u_top = u4 * (np.abs(dz) <= 1.0)
                r_pk_est = float(np.sum(u_top * RHO_rel) * dV) / max(float(np.sum(u_top) * dV), 1e-18)
                fr.update({
                    "W10_cm": round(compute_ball_work_cpu(w_cpu, X_cpu, Y_cpu, Z_cpu, Ls, dV, x_cm, y_cm, z_cm, 10.0), 4),
                    "Phi8_cm": diag["Phi8_cm"],
                    "r_pk_est": round(r_pk_est, 4),
                    "r_mean": round(r_mean, 4),
                    "sig_z": round(sig_z, 4),
                    "dr_fb_w": round(r_f - r_b, 4),
                    "modes": compute_azimuthal_modes_cpu(N_cpu, w_cpu, coords, Ls, h, x_cm, y_cm, z_cm, t_cur, a_rot, r_max=7.0),
                })
            else:
                xWa, _, _ = periodic_centroid_3d_cpu(np.maximum(w_cpu, 0.0), X_cpu, Y_cpu, Z_cpu, Ls, dV)
                xW8, _, _ = ball_work_centroid_3d_cpu(w_cpu, X_cpu, Y_cpu, Z_cpu, Ls, dV, x_cm, y_cm, z_cm, R_ball=8.0, n_iter=3)
                unw["xW_all"] = unwrap_val(xWa, prev_w["xW_all"], unw["xW_all"], Lx)
                unw["xW8"] = unwrap_val(xW8, prev_w["xW8"], unw["xW8"], Lx)
                prev_w["xW_all"], prev_w["xW8"] = xWa, xW8
                fr.update({
                    "xC": round(unw["xC"], 6),
                    "xW_all": round(unw["xW_all"], 6),
                    "xW8": round(unw["xW8"], 6),
                })

            frames.append(fr)
            print(
                f"  [{cfg['name']:26s} t={t_cur:5.2f}] W={W_tot:6.2f} W8={fr['W8_cm']:6.2f} "
                f"D={D_now:.3f}(m{seg_D_min:.3f}) th={th_now:4.1f}(p{seg_th_max:4.1f}) ok={ok_fr}",
                flush=True,
            )
            del N_cpu, Pi_cpu, w_cpu
            seg_D_min, seg_th_max, seg_w_min, seg_c_def = D_now, th_now, w_now_min, 0.0
            gc.collect()
            free_mem(xp, is_gpu)

    del N_g, Pi_g
    gc.collect()
    free_mem(xp, is_gpu)

    horizons = {
        "t_free_ball8_c1_z": round((Lz - 16.0) / (1.0 + v_z), 3),
        "t_free_ball8_b_z": round((Lz - 16.0) / (b_rot + v_z), 3),
        "t_free_center_c1_z": round(Lz / (1.0 + v_z), 3),
        "t_free_center_b_z": round(Lz / (b_rot + v_z), 3),
        "t_free_ball8_c1_xy": round((min(Lx, Ly) - 16.0) / 1.0, 3),
        "t_free_ball8_b_xy": round((min(Lx, Ly) - 16.0) / b_rot, 3),
        "t_free_center_c1_xy": round(min(Lx, Ly) / 1.0, 3),
        "t_free_center_b_xy": round(min(Lx, Ly) / b_rot, 3),
    }
    res = {
        "name": cfg["name"],
        "mode": mode,
        "cfg": dict(cfg),
        "shape": [Nx, Ny, Nz],
        "box_L": [Lx, Ly, Lz],
        "h": h,
        "b": b_rot,
        "echo_free_horizons": horizons,
        "elapsed_s": round(time.time() - t0, 2),
        "all_admissible": bool(first_fail_t is None and all(f["admissible"] for f in frames)),
        "first_fail_t": first_fail_t,
        "first_fail_reason": first_fail_reason,
        "D_min_all": round(global_D_min, 5),
        "theta_max_all": round(global_th_max, 3),
        "c_def_max": float(global_c_def),
        "W0_initial": frames[0]["W_tot"],
        "collar_audit": collar_audit,
        "frames": frames,
    }
    (out_dir / f"run_{cfg['name']}.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
    return res
