// Planar transit experiment. Recompute the three-centre start and central readings.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <thread>
#include <vector>
#include <sys/resource.h>

using namespace std;

static constexpr double PI = 3.1415926535897932384626433832795;

struct Vec3 { double x, y, z; };
static inline Vec3 operator+(Vec3 a, Vec3 b) { return {a.x + b.x, a.y + b.y, a.z + b.z}; }
static inline Vec3 operator-(Vec3 a, Vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static inline Vec3 operator*(Vec3 a, double s) { return {a.x * s, a.y * s, a.z * s}; }
static inline double dot(Vec3 a, Vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static inline Vec3 normalize(Vec3 a) {
    double n = sqrt(dot(a, a));
    return (n > 1e-15) ? a * (1.0 / n) : Vec3{1.0, 0.0, 0.0};
}
static inline double wrap_pi(double d) {
    while (d > PI) d -= 2.0 * PI;
    while (d < -PI) d += 2.0 * PI;
    return d;
}
static inline double smooth_step_up(double r, double r0, double r1) {
    if (r <= r0) return 0.0;
    if (r >= r1) return 1.0;
    double u = (r - r0) / (r1 - r0);
    double e1 = exp(-1.0 / u), e2 = exp(-1.0 / (1.0 - u));
    return e1 / (e1 + e2);
}
static inline double cbump(double r, double r0, double r1) {
    return 1.0 - smooth_step_up(r, r0, r1);
}
static inline double coat_shell_env(double r, double r_in0, double r_in1, double r_out0, double r_out1) {
    return smooth_step_up(r, r_in0, r_in1) * cbump(r, r_out0, r_out1);
}

struct Solver2D {
    int N, nthreads;
    double L, h, inv_h, a0, b0, qa, t_now = 0.0;
    vector<Vec3> N_arr, P_arr, gx_arr, gy_arr, Fx_arr, Fy_arr, dN_arr, dP_arr, RN, RP;

    Solver2D(int N_, double L_, double a0_, int nt = 4)
        : N(N_), nthreads(nt), L(L_), h(L_ / N_), inv_h(N_ / L_),
          a0(a0_), b0(sqrt(1.0 - a0_ * a0_)), qa(a0_ / sqrt(1.0 - a0_ * a0_)),
          N_arr(N_ * N_), P_arr(N_ * N_), gx_arr(N_ * N_), gy_arr(N_ * N_),
          Fx_arr(N_ * N_), Fy_arr(N_ * N_), dN_arr(N_ * N_), dP_arr(N_ * N_),
          RN(N_ * N_), RP(N_ * N_) {}

    inline int idx(int i, int j) const { return i * N + j; }
    inline double x_of(int i) const { return (i - N / 2 + 0.5) * h; }
    inline double y_of(int j) const { return (j - N / 2 + 0.5) * h; }

    inline Vec3 deriv_x(const vector<Vec3>& A, int i, int j) const {
        if (i >= 4 && i <= N - 5) {
            return ((A[idx(i + 4, j)] - A[idx(i - 4, j)]) * (-1.0 / 280.0)
                  + (A[idx(i + 3, j)] - A[idx(i - 3, j)]) * (4.0 / 105.0)
                  - (A[idx(i + 2, j)] - A[idx(i - 2, j)]) * (1.0 / 5.0)
                  + (A[idx(i + 1, j)] - A[idx(i - 1, j)]) * (4.0 / 5.0)) * inv_h;
        }
        int im = max(0, i - 1), ip = min(N - 1, i + 1);
        return (A[idx(ip, j)] - A[idx(im, j)]) * (inv_h / double(ip - im));
    }

    inline Vec3 deriv_y(const vector<Vec3>& A, int i, int j) const {
        if (j >= 4 && j <= N - 5) {
            return ((A[idx(i, j + 4)] - A[idx(i, j - 4)]) * (-1.0 / 280.0)
                  + (A[idx(i, j + 3)] - A[idx(i, j - 3)]) * (4.0 / 105.0)
                  - (A[idx(i, j + 2)] - A[idx(i, j - 2)]) * (1.0 / 5.0)
                  + (A[idx(i, j + 1)] - A[idx(i, j - 1)]) * (4.0 / 5.0)) * inv_h;
        }
        int jm = max(0, j - 1), jp = min(N - 1, j + 1);
        return (A[idx(i, jp)] - A[idx(i, jm)]) * (inv_h / double(jp - jm));
    }

    double set_P_from_V(const vector<Vec3>& V_arr) {
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                int k = idx(i, j); Vec3 n = N_arr[k];
                Vec3 gx = deriv_x(N_arr, i, j), gy = deriv_y(N_arr, i, j);
                gx_arr[k] = gx - n * dot(gx, n);
                gy_arr[k] = gy - n * dot(gy, n);
            }
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) {
                int k = idx(i, j); Vec3 n = N_arr[k], v = V_arr[k];
                v = v - n * dot(v, n);
                Vec3 gx = gx_arr[k], gy = gy_arr[k];
                double cxx = 1.0 + dot(gx, gx), cyy = 1.0 + dot(gy, gy), cxy = dot(gx, gy);
                double detC = cxx * cyy - cxy * cxy;
                if (dot(v, v) < 1e-30) { P_arr[k] = {0.0, 0.0, 0.0}; continue; }
                double m00 = 1.0 + gx.x*gx.x + gy.x*gy.x + n.x*n.x;
                double m11 = 1.0 + gx.y*gx.y + gy.y*gy.y + n.y*n.y;
                double m22 = 1.0 + gx.z*gx.z + gy.z*gy.z + n.z*n.z;
                double m01 = gx.x*gx.y + gy.x*gy.y + n.x*n.y;
                double m02 = gx.x*gx.z + gy.x*gy.z + n.x*n.z;
                double m12 = gx.y*gx.z + gy.y*gy.z + n.y*n.z;
                double detM3 = m00*(m11*m22 - m12*m12) - m01*(m01*m22 - m12*m02) + m02*(m01*m12 - m11*m02);
                double id = 1.0 / detM3;
                Vec3 u = {
                    id*((m11*m22 - m12*m12)*v.x + (m02*m12 - m01*m22)*v.y + (m01*m12 - m02*m11)*v.z),
                    id*((m02*m12 - m01*m22)*v.x + (m00*m22 - m02*m02)*v.y + (m01*m02 - m00*m12)*v.z),
                    id*((m01*m12 - m02*m11)*v.x + (m01*m02 - m00*m12)*v.y + (m00*m11 - m01*m01)*v.z)
                };
                u = u - n * dot(u, n);
                double vu = dot(v, u);
                if (!(vu >= 0.0 && vu <= 0.96)) {
                    cerr << "FATAL: luminal violation vu=" << vu << " at (" << i << "," << j << ")\n";
                    abort();
                }
                Vec3 p = u * sqrt(detC / (1.0 - vu));
                P_arr[k] = p - n * dot(p, n);
            }
        double dm, tm; compute_rhs(dm, tm);
        double max_res = 0.0;
        for (int k = 0; k < N * N; ++k) {
            Vec3 v = V_arr[k] - N_arr[k] * dot(V_arr[k], N_arr[k]);
            Vec3 err = v - dN_arr[k];
            max_res = max(max_res, sqrt(dot(err, err)));
        }
        return max_res;
    }

    void compute_rhs(double& d_min_out, double& th_max_deg_out) {
        vector<double> td(nthreads, 1e20), tc(nthreads, 1.0);
        vector<thread> ths;
        for (int tid = 0; tid < nthreads; ++tid) {
            ths.emplace_back([&, tid]() {
                int ch = (N + nthreads - 1) / nthreads;
                int i0 = tid * ch, i1 = min(N, i0 + ch);
                double dm = 1e20, cm = 1.0;
                for (int i = i0; i < i1; ++i)
                    for (int j = 0; j < N; ++j) {
                        int k = idx(i, j); Vec3 n = N_arr[k], p = P_arr[k];
                        if (i + 1 < N) cm = min(cm, dot(n, N_arr[idx(i + 1, j)]));
                        if (j + 1 < N) cm = min(cm, dot(n, N_arr[idx(i, j + 1)]));
                        Vec3 gx = deriv_x(N_arr, i, j), gy = deriv_y(N_arr, i, j);
                        gx = gx - n * dot(gx, n); gy = gy - n * dot(gy, n);
                        gx_arr[k] = gx; gy_arr[k] = gy;
                        double cxx = 1.0 + dot(gx, gx), cyy = 1.0 + dot(gy, gy), cxy = dot(gx, gy);
                        double detC = cxx * cyy - cxy * cxy;
                        double px = dot(p, gx), py = dot(p, gy);
                        double H2 = max(detC + dot(p, p) + px * px + py * py, 1e-12);
                        double H = sqrt(H2), iH = 1.0 / H;
                        if (i >= 5 && i < N - 5 && j >= 5 && j < N - 5)
                            dm = min(dm, (detC * detC) / H2);
                        Vec3 dN = (p + gx * px + gy * py) * iH;
                        dN_arr[k] = dN - n * dot(dN, n);
                        Fx_arr[k] = (gx * cyy - gy * cxy + p * px) * iH;
                        Fy_arr[k] = (gy * cxx - gx * cxy + p * py) * iH;
                    }
                td[tid] = dm; tc[tid] = cm;
            });
        }
        for (auto& th : ths) th.join();
        d_min_out = 1e20; double c_min = 1.0;
        for (int t = 0; t < nthreads; ++t) {
            d_min_out = min(d_min_out, td[t]);
            c_min = min(c_min, tc[t]);
        }
        th_max_deg_out = acos(clamp(c_min, -1.0, 1.0)) * (180.0 / PI);

        ths.clear();
        for (int tid = 0; tid < nthreads; ++tid) {
            ths.emplace_back([&, tid]() {
                int ch = (N + nthreads - 1) / nthreads;
                int i0 = tid * ch, i1 = min(N, i0 + ch);
                for (int i = i0; i < i1; ++i)
                    for (int j = 0; j < N; ++j) {
                        int k = idx(i, j);
                        if (i < 4 || i >= N - 4 || j < 4 || j >= N - 4) {
                            Vec3 n = N_arr[k], p = P_arr[k];
                            dN_arr[k] = {-a0 * n.y, a0 * n.x, 0.0};
                            dP_arr[k] = {-a0 * p.y, a0 * p.x, 0.0};
                            continue;
                        }
                        Vec3 n = N_arr[k], p = P_arr[k];
                        Vec3 divF = deriv_x(Fx_arr, i, j) + deriv_y(Fy_arr, i, j);
                        dP_arr[k] = divF - n * (dot(divF, n) + dot(dN_arr[k], p));
                    }
            });
        }
        for (auto& th : ths) th.join();
    }

    void step_ck54(double dt, double& d_min_step, double& th_max_step) {
        static const double CK_A[5] = {
            0.0, -567301805773.0 / 1357537059087.0, -2404267990393.0 / 2016746695238.0,
            -3550918686646.0 / 2091501179385.0, -1275806237668.0 / 842570457699.0
        };
        static const double CK_B[5] = {
            1432997174477.0 / 9575080441755.0, 5161836677717.0 / 13612068292357.0,
            1720146321549.0 / 2090206949498.0, 3134564353537.0 / 4481467310338.0,
            2277821191437.0 / 14882151754819.0
        };
        d_min_step = 1e20; th_max_step = 0.0;
        int tot = N * N;
        for (int s = 0; s < 5; ++s) {
            double dm, tm; compute_rhs(dm, tm);
            d_min_step = min(d_min_step, dm); th_max_step = max(th_max_step, tm);
            double rka = CK_A[s], rkb = CK_B[s];
            for (int k = 0; k < tot; ++k) {
                RN[k] = RN[k] * rka + dN_arr[k] * dt;
                RP[k] = RP[k] * rka + dP_arr[k] * dt;
                N_arr[k] = N_arr[k] + RN[k] * rkb;
                P_arr[k] = P_arr[k] + RP[k] * rkb;
                if (s == 4) {
                    Vec3 n = normalize(N_arr[k]);
                    N_arr[k] = n;
                    P_arr[k] = P_arr[k] - n * dot(P_arr[k], n);
                }
            }
        }
        t_now += dt;
    }

    inline double local_w(int k) const {
        Vec3 n = N_arr[k], p = P_arr[k], gx = gx_arr[k], gy = gy_arr[k];
        double cxx = 1.0 + dot(gx, gx), cyy = 1.0 + dot(gy, gy), cxy = dot(gx, gy);
        double detC = cxx * cyy - cxy * cxy;
        double px = dot(p, gx), py = dot(p, gy);
        double H = sqrt(max(detC + dot(p, p) + px * px + py * py, 1e-12));
        return H - a0 * (n.x * p.y - n.y * p.x) - b0;
    }

    inline double local_dq3(int k) const {
        Vec3 n = N_arr[k], p = P_arr[k];
        return (n.x * p.y - n.y * p.x) - qa;
    }

    void refresh_derivs(double& dm, double& tm) { compute_rhs(dm, tm); }

    void total_integrals(double& W_out, double& Q_out) const {
        W_out = 0.0; Q_out = 0.0;
        double dA = h * h;
        for (int i = 6; i < N - 6; ++i)
            for (int j = 6; j < N - 6; ++j) {
                int k = idx(i, j);
                W_out += local_w(k) * dA;
                Q_out += local_dq3(k) * dA;
            }
    }

    void disk_integrals(double xc, double yc, double R,
                        double& W_out, double& Q_out) const {
        W_out = 0.0; Q_out = 0.0;
        double dA = h * h, R2 = R * R;
        for (int i = 6; i < N - 6; ++i) {
            double dx = x_of(i) - xc;
            if (dx * dx > R2) continue;
            for (int j = 6; j < N - 6; ++j) {
                double dy = y_of(j) - yc;
                if (dx * dx + dy * dy > R2) continue;
                int k = idx(i, j);
                W_out += local_w(k) * dA;
                Q_out += local_dq3(k) * dA;
            }
        }
    }

    double far_field_flux(double R_far) const {
        const int M = 256;
        auto sample_phi = [&](double x, double y) {
            double fi = x / h + N / 2.0 - 0.5;
            double fj = y / h + N / 2.0 - 0.5;
            int i0 = clamp(int(floor(fi)), 0, N - 2);
            int j0 = clamp(int(floor(fj)), 0, N - 2);
            double tx = fi - i0, ty = fj - j0;
            Vec3 n = N_arr[idx(i0, j0)] * ((1 - tx) * (1 - ty))
                   + N_arr[idx(i0 + 1, j0)] * (tx * (1 - ty))
                   + N_arr[idx(i0, j0 + 1)] * ((1 - tx) * ty)
                   + N_arr[idx(i0 + 1, j0 + 1)] * (tx * ty);
            return atan2(n.y, n.x);
        };
        double sum = 0.0, prev = sample_phi(R_far, 0.0);
        for (int m = 1; m <= M; ++m) {
            double ang = 2.0 * PI * m / M;
            double cur = sample_phi(R_far * cos(ang), R_far * sin(ang));
            sum += wrap_pi(cur - prev);
            prev = cur;
        }
        return sum / (2.0 * PI);
    }

    void track_north_core(double& xc, double& yc, double search_r = 2.8) const {
        double best_nz = -2.0, bx = xc, by = yc;
        for (int i = 6; i < N - 6; ++i) {
            double x = x_of(i);
            if (fabs(x - xc) > search_r) continue;
            for (int j = 6; j < N - 6; ++j) {
                double y = y_of(j);
                if (hypot(x - xc, y - yc) > search_r) continue;
                double nz = N_arr[idx(i, j)].z;
                if (nz > best_nz) { best_nz = nz; bx = x; by = y; }
            }
        }
        double sx = 0.0, sy = 0.0, sw = 0.0;
        for (int i = 6; i < N - 6; ++i) {
            double x = x_of(i);
            if (fabs(x - bx) > 2.4) continue;
            for (int j = 6; j < N - 6; ++j) {
                double y = y_of(j);
                if (hypot(x - bx, y - by) > 2.4) continue;
                double nz = max(0.0, N_arr[idx(i, j)].z);
                if (nz > 0.35 * best_nz) {
                    double w = nz * nz * nz * nz;
                    sx += x * w; sy += y * w; sw += w;
                }
            }
        }
        if (sw > 1e-12) { xc = sx / sw; yc = sy / sw; }
        else { xc = bx; yc = by; }
    }
};
struct CoreSpec { double x, y; int n_top; };
static int layout=0, subset=7;
static bool far_start=false, fast_inside=false;
double taper(double x,double y,double &der){
    double r=hypot(x,y);
    der=0;
    if(!far_start||r<=4)return 1;
    if(r>=7)return 0;
    double u=(7-r)/3;
    der=-10*u*u*(1-u)*(1-u)*x/r;
    return u*u*u*(10+u*(6*u-15));
}
static void init_exp2_triad_and_ring(Solver2D& S, bool with_triad, bool with_giant_coat,
                                     int incoming_sign,
                                     double& v_res_out) {
    const int N = S.N;
    const double a0 = S.a0;
    const double b0 = S.b0;
    const double rho_q = 4.2, r_scr = 7.4;
    const double Rtri = layout==2?12.:4.6;
    vector<CoreSpec> cores;
    if (with_triad) {
        cores = {
            {-0.8660254 * Rtri,  0.5 * Rtri, +1},
            {+0.8660254 * Rtri,  0.5 * Rtri, +1},
            { 0.0,              -Rtri,       -1}
        };
    }
    if(subset!=7){
        vector<CoreSpec> z;
        for(int i=0;i<3;i++)if(subset&(1<<i))z.push_back(cores[i]);
        cores=z;
    }
    if(layout==1)cores={{0.,0.,1}};

    const double x_in = far_start?-26.:-17.5, y_in = 0.0;
    const double sig_in = 2.2;
    const double A_in = 0.38;

    for (int i = 0; i < N; ++i) {
        double x = S.x_of(i);
        for (int j = 0; j < N; ++j) {
            double y = S.y_of(j);
            double r = hypot(x, y);
            double wre = 1.0, wim = 0.0;
            bool has_top = !cores.empty();
            for (const auto& c : cores) {
                double dx = x - c.x, dy = y - c.y;
                double d2 = dx * dx + dy * dy;
                double dy_s = (c.n_top > 0) ? dy : -dy;
                double re2 = (rho_q * rho_q) * exp(-d2 / (r_scr * r_scr));
                double den = sqrt(d2 + re2);
                double fre = dx / den, fim = dy_s / den;
                double nr = wre * fre - wim * fim;
                double ni = wre * fim + wim * fre;
                wre = nr; wim = ni;
            }
            double th_c = has_top ? (2.0 * atan(hypot(wre, wim))) : (0.5 * PI);
            double ph_c = has_top ? atan2(wim, wre) : 0.0;
            double gsh = with_giant_coat ? coat_shell_env(r, 7.6, 10.6, 13.4, 17.0) : 0.0;
            double th_tot = th_c + 0.22 * gsh;
            if (incoming_sign != 0) {
                double dx = x - x_in, dy = y - y_in;
                double env = exp(-0.5 * (dx * dx + dy * dy) / (sig_in * sig_in));
                double du; th_tot += double(incoming_sign) * A_in * env * taper(dx,dy,du);
            }
            S.N_arr[S.idx(i, j)] = normalize({sin(th_tot) * cos(ph_c), sin(th_tot) * sin(ph_c), cos(th_tot)});
        }
    }

    vector<Vec3> V(N * N);
    for (int i = 0; i < N; ++i) {
        double x = S.x_of(i);
        for (int j = 0; j < N; ++j) {
            double y = S.y_of(j);
            int k = S.idx(i, j);
            double r = hypot(x, y);
            double grot = fast_inside ? cbump(r, 12.2, 17.0) : 0.0;
            double om_loc = a0 + 0.20 * grot;
            Vec3 n = S.N_arr[k];
            Vec3 vt = {-om_loc * n.y, om_loc * n.x, 0.0};
            if (incoming_sign != 0) {
                double dx = x - x_in, dy = y - y_in;
                double env = exp(-0.5 * (dx * dx + dy * dy) / (sig_in * sig_in));
                double du; double u=taper(dx,dy,du); double dth_dx = incoming_sign*A_in*env*(du-u*dx/(sig_in*sig_in));
                double dth_dt = -b0 * dth_dx;
                double s_xy = hypot(n.x, n.y);
                Vec3 e_th = (s_xy > 1e-12) ? Vec3{(n.x / s_xy) * n.z, (n.y / s_xy) * n.z, -s_xy} : Vec3{1.0, 0.0, 0.0};
                vt = vt + e_th * dth_dt;
            }
            V[k] = vt - n * dot(vt, n);
        }
    }
    v_res_out = S.set_P_from_V(V);
}
int main() {
    constexpr int n=200;
    Solver2D solver(n,115,.25,1);
    layout=2; subset=7; far_start=0; fast_inside=0;
    double err;
    init_exp2_triad_and_ring(solver,true,false,0,err);
    if(!(err<1.e-10))return 2;
    cout<<"t,W,Q,rate\n";
    for(int t=0;t<=1440;t++){
        double d,angle;
        if(t%480==0){
            solver.refresh_derivs(d,angle);
            double W=0,Q=0,B=0,I=0;
            for(int i=0;i<n;i++)for(int j=0;j<n;j++){
                if(hypot(solver.x_of(i),solver.y_of(j))>6)continue;
                int k=solver.idx(i,j);
                Vec3 x=solver.N_arr[k],v=solver.dN_arr[k];
                W+=solver.local_w(k)*solver.h*solver.h;
                Q+=solver.local_dq3(k)*solver.h*solver.h;
                B+=x.x*v.y-x.y*v.x; I+=x.x*x.x+x.y*x.y;
            }
            cout<<setprecision(15)<<t/40<<","<<W<<","<<Q<<","<<B/I<<endl;
        }
        if(t<1440)solver.step_ck54(.025,d,angle);
    }
}
