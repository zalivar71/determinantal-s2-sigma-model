# Effective Unimodular Metric Test on Mercury's Perihelion (`MESSENGER` / `BepiColombo MORE`) and External-Field Quadrupole $Q_2$ Benchmarks (`Cassini`)

**Author:** Zuikov, Vladimir (Independent Researcher; ORCID `0009-0006-5973-0085`)  
**Timestamp:** `2026-12-07T17:35Z` · **Version:** `1.1` · **CERN Zenodo Concept DOI:** [`10.5281/zenodo.24945607`](https://doi.org/10.5281/zenodo.24945607) · **License:** `CC-BY-4.0`  
**Canonical Repository:** [https://github.com/zalivar71/determinantal-s2-sigma-model](https://github.com/zalivar71/determinantal-s2-sigma-model)

---

## 1. Scope & Explicit Verification Boundaries

This verification capsule evaluates the post-Newtonian orbital predictions of a prescribed effective unimodular metric arising when an effective Einstein–Hilbert curvature term $\kappa_R R(\tilde g[\Sigma])$ is coupled to the Born–Infeld-type determinant density $F_\alpha(-\det h) = (\sqrt{-\det h} + \alpha(-\det h))/(1 + 2\alpha)$ ($\alpha > 0$) relative to a fixed background reference volume form $\epsilon_0$.

**What the bundled pure-stdlib script (`verify_mercury_1pn.py`) verifies directly:**
1. Numerical evaluation of strict convexity $V''_{\mathrm{stat}}(v) > 0$ of the reduced 4-volume potential after unique stationary elimination $\delta\mathcal{S}/\delta h_{\mu\nu} = 0$, cross-checked against central finite differences at selected parameter points (including $\alpha = 0.003095$, $v \in \{0.6, 1.0, 1.8\}$ and $\alpha = 0.01, v = 1.0$).
2. Numerical $4\times 4$ unit-determinant evaluations $\det(\tilde g) = -1$ at selected sample points (`9` Cartesian Kerr–Schild sample points and `48` exterior rotating-chart sample points) for $\tilde g_{\mu\nu} = \eta_{\mu\nu} + 2 H(x) k_\mu k_\nu$ ($\eta^{\mu\nu} k_\mu k_\nu = 0$) and for $(t, \xi = r^3/3 + a_*^2 r u^2, u = -\cos\theta, \varphi)$ on $r > M + \sqrt{M^2 - a_*^2}$, $u \in (-1, 1)$.
3. Fourth-order Yoshida symplectic geodesic integration ($|\Delta H| < 10^{-12}$) alongside analytic `1PN` evaluations of the gravitoelectric perihelion advance at prescribed PPN parameters ($\gamma_{\mathrm{PPN}} = \beta_{\mathrm{PPN}} = 1$ on two prescribed J2000 reference element pairs $(a, e)$, contrasted against test metrics $\beta_{\mathrm{PPN}} \in \{0, 2\}$ at fixed $\gamma_{\mathrm{PPN}} = 1$ and Nordström $\gamma = -1, \beta = 1/2$) compared against the gravitoelectric row of Table 3 in Park et al. (2017, *AJ* 153, 121), plus separate analytic evaluations of `1.5PN` solar Lense–Thirring precession and solar $J_{2\odot}$ precession.
4. Suppression ratio $q_2(\mu_2)/q_2(\mu_\infty) = 20.8438$ and physical conversion $Q_2 = \frac{3}{2}(a_{\mathrm{Milne}} / r_M)\,q_2$ of exported 2D axisymmetric finite-element (`256 × 96` and `384 × 128`) and Green-integral external-field quadrupole values across a six-member interpolation family $\mu(x)$ compared against the published Cassini radiometric bounds of Hees et al. (2014, *Phys. Rev. D* 89, 102002) and Park et al. (2026, `arXiv:2602.17884`).

**What this capsule does NOT verify or claim:**
- The script evaluates $4\times 4$ determinants and $V''_{\mathrm{stat}}(v)$ numerically at selected sample points rather than proving symbolic curvature or determinant identities across all parameter values.
- The curvature term $\kappa_R R(\tilde g)$ and covariant coupling to solar mass and spin are taken as effective inputs here; `verify_mercury_1pn.py` does **not** derive PPN couplings or Einstein–Hilbert dynamics from a microscopic $S^2$ path integral, does **not** test vector-ghost sectors, and does **not** perform galaxy rotation curve fits.
- The 2-second script audits exported 2D finite-element quadrupole values rather than re-solving the 2D nonlinear elliptic PDE or performing an N-body spacecraft radiometric covariance fit.

---

## 2. Stationary Volume Potential & Exterior Unit-Determinant Charts

Relative to a fixed reference volume form $\epsilon_0$ (written $\epsilon_0 = d^4x$ in unimodular reference coordinates), let $\tilde g_{\mu\nu}[\Sigma] := \sqrt{-\det\Sigma}\,(\Sigma^{-1})_{\mu\nu}$ where $v := d\mathrm{vol}_{\tilde g}/\epsilon_0 > 0$ is the scalar ratio of volume forms and $y := \sqrt{-\det h}/\epsilon_0 > 0$. For the functional

```math
\mathcal{S}[h, \Sigma] = \int \epsilon_0 \left\{ -F_\alpha(y^2) + \frac{1}{2}\Sigma^{\mu\nu} h_{\mu\nu} + v\,\bigl[-\rho_0 + \kappa_R\,R(\tilde g[\Sigma])\bigr] \right\},
```

stationary elimination $\delta\mathcal{S}/\delta h_{\mu\nu} = 0$ defines the bijection $v(y) = [(1 + 2\alpha y)/(1 + 2\alpha)]^2 y$ and reduced potential $V_{\mathrm{stat}}(v)$ satisfying

```math
V'_{\mathrm{stat}}(v) = -\frac{1 + 2\alpha}{1 + 2\alpha\,y(v)}, \qquad V''_{\mathrm{stat}}(v) = \frac{2\alpha(1 + 2\alpha)^3}{(1 + 2\alpha y)^3(1 + 6\alpha y)} > 0 \qquad (\forall\,\alpha > 0,\; y > 0).
```

At $\alpha = 0.003095$ and $v = 1$, $V''_{\mathrm{stat}}(1) = +0.00607715 > 0$ (matching central finite differences to $3.8\times 10^{-9}$). Varying $\tilde g^{\mu\nu}$ at fixed $\epsilon_0$ yields $\kappa_R G_{\mu\nu}(\tilde g) + \frac{1}{2}[\rho_0 + V'_{\mathrm{stat}}(v)]\tilde g_{\mu\nu} = 0$, and the contracted Bianchi identity $\tilde\nabla^\mu G_{\mu\nu}(\tilde g) \equiv 0$ forces constancy of the scalar volume-form ratio $v = v_* = \mathrm{const}$ on each connected component. At fixed $\epsilon_0$, coordinate transformations preserve the scalar ratio $v$; setting $v_* = 1$ by normalizing the reference form $\epsilon_0$ (or by the asymptotic boundary condition $d\mathrm{vol}_{\tilde g} \to \epsilon_0$), where $V'_{\mathrm{stat}}(1) = -1$, requires $\rho_0 = 1$ for an asymptotically flat vacuum solution $R_{\mu\nu}(\tilde g) = 0$.

On the exterior domain $r > M + \sqrt{M^2 - a_*^2}$, $u = -\cos\theta \in (-1, 1)$, both Cartesian Kerr–Schild coordinates and the chart $(t, \xi = r^3/3 + a_*^2 r u^2, u, \varphi)$ satisfy $\det\tilde g = -1$ (numerically confirmed across all `9 + 48` sample points to $3.55\times 10^{-15}$ and $6.66\times 10^{-16}$), and equatorial bounded geodesics at $M/p \ll 1$ ($p = a(1 - e^2)$) obey the apsidal expansion

```math
\Delta\varphi - 2\pi = \frac{6\pi M}{p} - 8\pi\left(\frac{a_*}{M}\right)\left(\frac{M}{p}\right)^{3/2} + O\!\left(\frac{M^2}{p^2}\right).
```

---

## 3. Gravitoelectric (`1PN`) Yoshida-4 Geodesic Test & Separate `Park et al. (2017)` Table 3 Terms

In Table 3 of Park et al. (2017, *AJ* 153, 121), the gravitoelectric (`1PN`) precession `42.9799 ± 0.0009''/cy`, the gravitomagnetic Lense–Thirring precession `-0.0020 ± 0.0002''/cy`, and the solar quadrupole $J_{2\odot}$ precession `+0.0286 ± 0.0011''/cy` are reported as separate rows of the ephemeris decomposition and must not be summed when comparing against `42.9799 ± 0.0009''/cy`. Both the 4th-order Yoshida symplectic integrator and the closed-form `1PN` formula are evaluated below on two published J2000 reference element pairs (`Pair 1`: NASA Mercury Fact Sheet `J2000` $a = 0.38709893\;\mathrm{AU}, e = 0.20563069$; `Pair 2`: JPL/Standish J2000 Table 1 `1800 AD–2050 AD` fit $a = 0.38709927\;\mathrm{AU}, e = 0.20563593$):

| Metric & Prescribed Element Pair (TDB solar mass parameter $GM_\odot = 1.32712440042\times 10^{20}\;\mathrm{m}^3/\mathrm{s}^2$) | $\gamma_{\mathrm{PPN}}$ | $\beta_{\mathrm{PPN}}$ | Yoshida-4 Symplectic (`''/cy`) | Analytic `1PN` (`''/cy`) | Comparison with Park et al. (2017) Table 3 Gravitoelectric (`42.9799 ± 0.0009''/cy`) |
|---|---:|---:|---:|---:|---|
| **Effective Unimodular `1PN` — Pair 1 (`NASA Mercury Fact Sheet (J2000)` $a, e$)** | `1` | `1` | **`+42.98045`** | **`+42.98047`** | $\Delta = +0.00055''$ / $+0.00057''/\mathrm{cy}$ (within $1\sigma$) |
| **Effective Unimodular `1PN` — Pair 2 (`JPL/Standish J2000 Table 1, 1800–2050` $a, e$)** | `1` | `1` | **`+42.98045`** | **`+42.98048`** | $\Delta = +0.00055''$ / $+0.00058''/\mathrm{cy}$ (within $1\sigma$) |
| Test Metric A on Pair 1 (fixed $\gamma_{\mathrm{PPN}} = 1$, acoustic-type clock) | `1` | `2` | `+28.6536` | `+28.6536` | `-33.3%` (`-14.33''/cy`) |
| Test Metric B on Pair 1 (fixed $\gamma_{\mathrm{PPN}} = 1$, linear clock) | `1` | `0` | `+57.3073` | `+57.3073` | `+33.3%` (`+14.33''/cy`) |
| Scalar Nordström Baseline on Pair 1 | `-1` | `1/2` | `-7.1634` | `-7.1634` | Retrograde sign |

**Separate Dynamical Terms & `BepiColombo MORE` Covariance Context (`Schettino et al. 2018`, `arXiv:1804.02996`, Tables 6–7):**
- **Separate `1.5PN` Solar Lense–Thirring ($S_\odot = 1.92\times 10^{41}\;\mathrm{kg\cdot m^2/s}$, $\iota_{\mathrm{eq}} = 3.38^\circ$, assuming $\Delta_{\mathrm{LT}} = 1$):** **`-0.00204''/cy`** ($\dot\Omega_{\mathrm{LT}} = +0.00102''/\mathrm{cy}$, matching Park et al. Table 3 `-0.0020 ± 0.0002''/cy`).
- **Separate Solar Oblateness ($J_{2\odot} = 2.25\times 10^{-7}$):** `+0.02843''/cy` (vs Park et al. Table 3 `+0.0286 ± 0.0011''/cy`).
- **`MORE` Simulation Context:** In the simulation scenarios of Schettino et al. (2018, *Celest. Mech. Dyn. Astron.* 130, 72, Tables 6–7), omitting solar Lense–Thirring biases the recovered $J_{2\odot}$ by $27\sigma$ relative to the fixed-spin formal uncertainty $\sigma(J_{2\odot}) = 6.0\times 10^{-10}$, whereas simultaneous unconstrained estimation of $(J_{2\odot}, GS_\odot)$ exhibits a **`0.9928`** correlation ($\sigma(J_{2\odot}) = 5.0\times 10^{-9}$). Imposing an a priori helioseismic constraint on solar spin ($\lesssim 10\%$) improves the formal accuracy in that simulation to $\sigma(J_{2\odot}) = 1.7\times 10^{-9}$ (correlation `0.9354`), underscoring why multi-parameter covariance analysis is needed once `MORE` tracking begins after the December 9–10, 2026 `MPO` / `Mio` separation.
- **Inner-Body Analytic `1PN` Cross-Checks:** Venus `+8.6246''/cy` (`8.62 ± 0.05`), Earth `+3.8387''/cy` (`3.84 ± 0.05`), 1566 Icarus `+10.0569''/cy` (`10.05 ± 0.08`).

---

## 4. Exported 2D External-Field Quadrupole $Q_2$ Benchmarks vs. `Cassini` (`Hees et al. 2014`; `Park et al. 2026`)

For the 2D axisymmetric nonlinear elliptic boundary-value problem $\nabla\cdot[\mu(|\nabla\Phi|/a_{\mathrm{Milne}})\nabla\Phi] = 4\pi G M_\odot\delta(\mathbf{r})$ in an asymptotic external gradient $\eta = 1.75$ (at scale $a_{\mathrm{Milne}} = 1.097\times 10^{-10}\;\mathrm{m/s}^2$, $r_M = \sqrt{G M_\odot / a_{\mathrm{Milne}}} = 7{,}354\;\mathrm{AU}$), the dimensionless inner potential expansion uses $u(r,\theta) = -\frac{1}{2}q_2 r^2 P_2(\cos\theta)$, whereas the Cassini planetary ephemeris parameterization defines $\delta\Phi = -\frac{1}{2}Q_2(z^2 - r^2/3) = -\frac{1}{3}Q_2 r^2 P_2(\cos\theta)$ (Hees et al. 2014, *Phys. Rev. D* 89, 102002; Park et al. 2026, `arXiv:2602.17884`, Eq. 6). Equating the coefficients of $r^2 P_2(\cos\theta)$ yields the exact physical conversion

```math
Q_2 = \frac{3}{2}\left(\frac{a_{\mathrm{Milne}}}{r_M}\right) q_2 \approx \left(149.533\times 10^{-27}\;\mathrm{s}^{-2}\right) q_2.
```

Comparing the exported `256 × 96` (and `384 × 128` + Green-integral) benchmarks against both the 2014 Cassini bound $Q_2 = (3 \pm 3)\times 10^{-27}\;\mathrm{s}^{-2}$ ($2\sigma$ upper bound $9.0\times 10^{-27}\;\mathrm{s}^{-2}$, Hees et al. 2014) and the updated `Cassini + DE440` simultaneous fit $Q_2 = (1.6 \pm 1.8)\times 10^{-27}\;\mathrm{s}^{-2}$ ($1\sigma$ upper bound $3.4$, $2\sigma$ upper bound $5.2\times 10^{-27}\;\mathrm{s}^{-2}$, Park et al. 2026, Table I) gives:

| Tested Function $\mu(x)$ ($\eta = 1.75$) | Dimensionless $q_2$ (`256 × 96` FEM) | Physical $Q_2 = \frac{3}{2}(a_{\mathrm{Milne}}/r_M)q_2$ ($10^{-27}\;\mathrm{s}^{-2}$) | Status vs. Hees et al. (2014) ($2\sigma \le 9.0$) & Park et al. (2026) ($1\sigma \le 3.4$, $2\sigma \le 5.2$) |
|---|---:|---:|---|
| $\mu_1(x) = x/(1+x)$ | `0.2431124` | **`36.35`** | Above $2\sigma$ of both Hees (2014) and Park (2026) |
| $\mu_2(x) = x/\sqrt{1+x^2}$ | `0.1306384` | **`19.53`** | Above $2\sigma$ of both Hees (2014) and Park (2026) |
| $\mu_3(x) = x/(1+x^3)^{1/3}$ | `0.0772492` | **`11.55`** | Above $2\sigma$ of both Hees (2014) and Park (2026) |
| $\mu_{\mathrm{exp}}(x) = \sqrt{1 - e^{-x^2}}$ | `0.0620840` | **`9.28`** | Above $2\sigma$ of both Hees (2014) and Park (2026) |
| $\mu_8(x) = x/(1+x^8)^{1/8}$ | `0.0151950` | **`2.27`** | Within $1\sigma$ of both Hees (2014) and Park (2026) |
| $\mu_\infty(x) = \min(x, 1)$ | `0.0062675` *(`384×128`: `0.006273`, Green: `0.006281`)* | **`0.94`** | Within $1\sigma$ of both (**`20.84`**$\times$ lower than $\mu_2$) |

*(Scope note: these values characterize only the six tested functions at the stated $(a_{\mathrm{Milne}}, \eta = 1.75)$ parameters and do not establish a general exclusion across arbitrary MOND interpolations or test galactic rotation data.)*

---

## 5. Two-Second Zero-Trust Verification

```sh
shasum -a 256 -c SHA256SUMS_MERCURY.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_mercury_1pn.py --self-test-tamper
```
