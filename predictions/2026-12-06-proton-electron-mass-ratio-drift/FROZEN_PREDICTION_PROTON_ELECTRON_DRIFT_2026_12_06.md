> Portable reading copy for 5.3.0. Two machine-specific links now point to the local verifier. The statement, numerical certificate and calculation are unchanged. The [original text](https://github.com/zalivar71/determinantal-s2-sigma-model/blob/v5.2.0/predictions/2026-12-06-proton-electron-mass-ratio-drift/FROZEN_PREDICTION_PROTON_ELECTRON_DRIFT_2026_12_06.md) has SHA-256 `0214d3d43a695160ceae631e0fd76d7a130875832759e3c75706c273d6039b01`. The original manifest has SHA-256 `d770c68538e7d91e05d59ab16f854bbe74186fd6ba5deffce4de4ede4db62969`. The adjacent manifest covers this copy.

# Preregistered & Frozen Falsifiable Prediction Record: Positive Present-Epoch Drift of the Proton-to-Electron Mass Ratio ($\dot\mu/\mu > 0$)

**Author:** Zuikov, Vladimir (Independent Researcher; ORCID `0009-0006-5973-0085`)  
**Frozen Timestamp:** `2026-12-06T20:31Z` (`2026-12-06 23:31 MSK`) · **Version:** `1.0-frozen` · **License:** `CC-BY-4.0`  
**Model:** Potential-free determinantal $S^2$ sigma model $\mathcal{L}_\alpha(N, \partial N) = -[F_\alpha(D) - F_\alpha(b)]$, $F_\alpha(D) = (\sqrt{D} + \alpha D)/(1 + 2\alpha)$  
**Canonical Repository:** [`https://github.com/zalivar71/determinantal-s2-sigma-model`](https://github.com/zalivar71/determinantal-s2-sigma-model)  
**Verification Bundle:** [the local verification bundle](verify_frozen_prediction.py) (`verify_frozen_prediction.py`, `prediction_certificate.json`, `SHA256SUMS_PREDICTION.txt`)

> **Epistemic Status Note:** This record is intentionally kept **separate** from the pure-PDE monograph *Paper XLIII* (which consolidates only sealed Experimenter 3 PDE packages `150–153`). It freezes—before next-generation experimental measurements—the signed numerical prediction and concrete falsification protocols arising from two distinct channels of the determinantal $S^2$ program: **Channel A** (space-memory instanton freeze-out, conditional on dynamical emergence of the non-Markovian Coulomb phase inside pure local $\mathcal{L}_\alpha$) and **Channel B** (exact classical Milne rotor spindown floor, already established in sealed PDE Package 153).

---

## 1. Physical Mechanism & Sign Law (Why the Electron Loses Weight)

Define the dimensionless proton-to-electron mass ratio
$$
\mu(t) := \frac{m_p(t)}{m_e(t)}, \qquad \mu_{\mathrm{lab}}(t_0) = 1836.15267343(11).
$$

In the determinantal $S^2$ picture, the proton ($H = \pm 1$) is locked from below by $\pi_3(S^2) = \mathbb{Z}$ topology with classical dimensionless energy $E_{\mathrm{cl}}(\alpha)$ satisfying the universal $\alpha$-invariant
$$
g(\alpha) := E_{\mathrm{cl}}(\alpha)\sqrt{\frac{1 + 2\alpha}{2\alpha}} \in [294.90,\; 297.13] \qquad (\alpha \in [10^{-4}, \infty),\;\; \text{spread} < 0.75\%).
$$
By contrast, the light charged state ($m_e$) starts heavy in the early dense, short-memory epoch ($m_e > m_n - m_p = 1.2933\;\mathrm{MeV}$, i.e., $\mu < 725.48$, where free Hydrogen cannot exist because $p + e^- \to n + \nu$ is energetically favored). As cosmic memory grows, the electron's bare/thermal mass gap melts downward—**the electron gets lighter ($m_e \downarrow$)**—driving $\mu(t) = m_p/m_e(t)$ upward across the Hydrogen-birth threshold $\mu_{\mathrm{H}} = 725.48$ until it brakes against its irreducible 1-loop electromagnetic radiative mass floor inside the corridor
$$
\mu \in [857.5,\; 2999] \qquad \left(\left.\frac{m_p}{m_e}\right|_{\mathrm{1-loop}} = \frac{E_{\mathrm{cl}}(\alpha)}{8\pi\sqrt{3}}\,\alpha_{\mathrm{EM}}^{-1} = 857.5,\quad \mu_{\mathrm{CW}} = 2999\right),
$$
preventing condensation into the Higgs/Meissner ordered phase ($m_e^2 < 0$).

**Locked Sign Prediction (Unconditional on Prefactor):**
$$
\left.\frac{\dot\mu}{\mu}\right|_{t_0} > 0 \qquad \Longleftrightarrow \qquad \frac{\Delta\mu}{\mu}(z) := \frac{\mu(z) - \mu_{\mathrm{lab}}}{\mu_{\mathrm{lab}}} < 0 \quad (z > 0).
$$
In the laboratory today, $\mu$ is **slowly increasing** (the electron is still asymptotically losing residual mass toward its radiative plateau); in high-redshift quasar spectra ($z > 0$), $\mu(z)$ was **strictly smaller** than today.

---

## 2. Exact Frozen Numerical Prediction (Zero Fitted Mass Parameters)

Using CODATA values $\alpha_{\mathrm{EM}}^{-1} = 137.035999177$, $m_p = 0.938272088\;\mathrm{GeV}$ ($\tau_p = \hbar/(m_p c^2) = 7.01515\times 10^{-25}\;\mathrm{s}$), $t_0 = 13.8\;\mathrm{Gyr} = 4.35495\times 10^{17}\;\mathrm{s}$, exact 4D lattice Watson integral $W_4(0) = 0.15493339023105757$, and the exact continuum–lattice matching (with no dropped $\sqrt{2}$ factor):
$$
\frac{M_p}{\Lambda_{\mathrm{UV}}} = \frac{g(\alpha)}{4\sqrt{\pi}}\sqrt{W_4(0)\,\alpha_{\mathrm{EM}}^{-1}} =
\begin{cases}
177.036 & (E_{\mathrm{cl}} = 272.4,\text{ 3D-relaxed}), \\
191.660\text{–}193.110 & (g(\alpha) \in [294.90, 297.13],\;\alpha \in [10^{-4}, \infty)),
\end{cases}
$$
the UV attempt timescale is $\tau_{\mathrm{UV}} = (M_p/\Lambda_{\mathrm{UV}})\,\tau_p \in [1.242,\; 1.355]\times 10^{-22}\;\mathrm{s}$. The minimal $1\times 1$ 4D lattice monopole-instanton loop action ($G_4(0) - G_4(\hat e_1) = 1/8$) is
$$
S_{\mathrm{mon}, 1\times 1} = \frac{\pi}{4}\,\alpha_{\mathrm{EM}}^{-1} = 107.627822, \qquad e^{S_{\mathrm{mon}}} = 5.5229\times 10^{46},
$$
yielding the memory-relaxation timescale $\tau_{\mathrm{mem}} = \tau_{\mathrm{UV}}\,e^{S_{\mathrm{mon}}} \in [2.173,\; 2.371]\times 10^{17}\;\mathrm{yr}$ ($\approx (1.58\text{–}1.72)\times 10^7\,t_0$).

| Channel / Observable | Exact Formula | Frozen Prediction | Current Bound / Status |
|---|---|---|---|
| **Channel A (bare instanton, $K_{\mathrm{det}} = 1$)** | $+\tau_{\mathrm{UV}}^{-1}\,e^{-\frac{\pi}{4}\alpha_{\mathrm{EM}}^{-1}}$ | **`+[4.22, 4.60] × 10⁻¹⁸ yr⁻¹`** | Passes PTB 2021 `(-0.8 ± 3.6)×10⁻¹⁷ yr⁻¹` |
| **Channel A (with 1-zero-mode Jacobian $K_{\mathrm{det}} = \sqrt{S_{\mathrm{mon}}/(2\pi)} = 4.139$)** | $+\sqrt{\frac{S_{\mathrm{mon}}}{2\pi}}\,\tau_{\mathrm{UV}}^{-1}\,e^{-S_{\mathrm{mon}}}$ | **`+[1.75, 1.90] × 10⁻¹⁷ yr⁻¹`** | Passes PTB 2021 at `< 0.6σ` |
| **Channel A combined falsifiable band (today)** | Parameter-free instanton band | **`+[4.2 × 10⁻¹⁸, 1.9 × 10⁻¹⁷] yr⁻¹`** | **Testable within 3–5 years** |
| **Channel A lookback shift at $z = 2.5$ ($\Delta t \approx 11.0\;\mathrm{Gyr}$)** | $-\left(\dot\mu/\mu\right)_{t_0}\,\Delta t$ | **`−[4.6 × 10⁻⁸, 2.1 × 10⁻⁷]`** | Passes VLT (`~5×10⁻⁷`); inside ELT/ANDES (`10⁻⁸`) |
| **Channel B (classical Milne rotor floor, $\lvert a_0\rvert \le 10^{-5}$)** | $2\lvert c_a\rvert a(t_0)^2 / t_0$ ($c_a \sim 1/12$) | **`≤ 1.21 × 10⁻²¹ yr⁻¹`** | Unconditional exact-PDE floor (Package 153) |

---

## 3. Three Independent Experimental Verification & Falsification Protocols

### Protocol 1 · Molecular Vibrational & Optical-to-Hyperfine Atomic Clock Ratios (`10⁻¹⁸ yr⁻¹` Horizon)
- **Physical observables:** Compare pure electronic optical clocks ($\text{Sr}$, $\text{Yb}^+$ E2/E3; $\nu_{\mathrm{el}} \propto m_e \alpha_{\mathrm{EM}}^2$) against molecular vibrational transitions ($\text{HD}^+$, $\text{Sr}_2$, $\text{O}_2^+$; $\nu_{\mathrm{vib}} \propto \mu^{-1/2}\nu_{\mathrm{el}}$, sensitivity $K_\mu = -1/2$) and hyperfine clocks ($\text{Cs}$, $\text{Rb}$; $\nu_{\mathrm{hf}} \propto \mu^{-1}\nu_{\mathrm{el}}$, $K_\mu = -1$).
- **Predicted signal:**
  $$
  \frac{\mathrm{d}}{\mathrm{d}t}\ln\!\left(\frac{\nu_{\mathrm{vib}}}{\nu_{\mathrm{el}}}\right) = -\frac{1}{2}\left(\frac{\dot\mu}{\mu}\right)_{t_0} \in \mathbf{-\bigl[2.1\times 10^{-18},\; 9.5\times 10^{-18}\bigr]\;\text{yr}^{-1}},
  $$
  $$
  \frac{\mathrm{d}}{\mathrm{d}t}\ln\!\left(\frac{\nu_{\mathrm{hf}}}{\nu_{\mathrm{el}}}\right) = -\left(\frac{\dot\mu}{\mu}\right)_{t_0} \in \mathbf{-\bigl[4.2\times 10^{-18},\; 1.9\times 10^{-17}\bigr]\;\text{yr}^{-1}} \qquad (\text{at } |\dot\alpha/\alpha| \ll 10^{-18}\;\text{yr}^{-1}).
  $$
- **Falsification rule for Channel A:** A 3–5 year multi-laboratory optical-to-molecular campaign measuring $|\dot\mu/\mu| < 1\times 10^{-18}\;\text{yr}^{-1}$ at $3\sigma$ (or a statistically significant **negative** $\dot\mu/\mu < 0$) **falsifies Channel A** (leaving only Channel B's $\le 1.2\times 10^{-21}\;\text{yr}^{-1}$ classical floor).

### Protocol 2 · $^{229}\text{Th}$ Nuclear Isomer Clock (`148.38 nm` / `8.3557 eV`) vs. Electronic Optical Clocks (`10⁻¹⁹ yr⁻¹` Horizon)
- **Physical observable:** Long-term frequency ratio of the $^{229}\text{Th}$ nuclear isomer transition (governed by topological/strong nuclear binding + nuclear Coulomb energy) against an electronic optical transition ($\text{Sr}$ / $\text{Yb}^+$), combined with an $\text{Yb}^+$ E3/E2 optical ratio to isolate $\dot\alpha/\alpha$ independently.
- **Predicted signal:** After subtracting the independently measured $\dot\alpha/\alpha$ component, the residual nuclear-to-electronic mass-scale drift tracks $+\dot\mu/\mu \in +[4.2\times 10^{-18},\; 1.9\times 10^{-17}]\;\text{yr}^{-1}$—**20× to 200× above** the projected $10^{-19}\;\text{yr}^{-1}$ sensitivity floor of solid-state/ion $^{229}\text{Th}$ nuclear clocks.

### Protocol 3 · ELT / ANDES High-Resolution Quasar Absorption Spectra ($z = 2\text{–}4$, `10⁻⁸` Horizon)
- **Physical observable:** Differential wavelength shifts of molecular hydrogen ($\text{H}_2$ Lyman and Werner bands) and methanol ($\text{CH}_3\text{OH}$) absorption lines in damped Lyman-$\alpha$ systems toward bright quasars at $z \approx 2.0\text{–}3.5$ ($\Delta t \approx 10.3\text{–}11.8\;\mathrm{Gyr}$).
- **Predicted signal:** A **strictly negative** redshift shift
  $$
  \frac{\Delta\mu}{\mu}(z = 2.5) \in \mathbf{-\bigl[4.6\times 10^{-8},\; 2.1\times 10^{-7}\bigr]},
  $$
  scaling linearly with lookback time $\Delta t(z)$ for $z \lesssim 4$, with sign **opposite** to the positive present-day laboratory drift $\dot\mu/\mu > 0$.

---

## 4. Cryptographic Verification

From [the local verification bundle](verify_frozen_prediction.py):
```sh
shasum -a 256 -c SHA256SUMS_PREDICTION.txt
PYTHONDONTWRITEBYTECODE=1 python3 -B -O verify_frozen_prediction.py
```
