# Unified $`S^2`$ Pattern & Colour-Fibre Language (Edition 1.0)

**Technical Specification, Operational Notation Standard, and Exact Kinematic–Causal Reference for the Potential-Free Determinantal $`S^2`$ Sigma Model**

- **Edition:** 1.0 (Archival Technical Specification)
- **Date:** 2026-12-13
- **Author:** Vladimir Zuikov (`Zuikov, Vladimir`), Independent Researcher
- **ORCID:** `0009-0006-5973-0085`
- **License:** CC-BY-4.0
- **Companion Data & Verifier:** `s2_pattern_language_data.json`, `verify_s2_pattern_language.py` (pure Python standard library, zero `assert` statements, tamper-checked against `SHA256SUMS_S2_PATTERN_LANGUAGE.txt`)

> **Epistemic Scope Notice:** This specification fixes a canonical notation, a seven-field pattern record schema, operational measurement definitions, and exact kinematic, algebraic, and characteristic-cone theorems for the unmodified potential-free determinantal $`S^2`$ sigma model. The word **"colour"** denotes solely a target value $`p \in S^2`$ in a declared target frame; it introduces no extra field and implies no particle-physics colour charge. Physical identifications, stability claims, and dynamical excitation proofs lie strictly outside a vocabulary specification and require independent PDE derivation.

---

## Table of Contents

1. [Unmodified Determinantal $`S^2`$ Action and Tangent-Plane Algebra](#1-unmodified-determinantal-s2-action-and-tangent-plane-algebra)
2. [Canonical Seven-Field Pattern Record Schema](#2-canonical-seven-field-pattern-record-schema)
3. [Exact Rank Hierarchy and Global Map Comparison](#3-exact-rank-hierarchy-and-global-map-comparison)
4. [Complete Colour-Fibre Calculus](#4-complete-colour-fibre-calculus)
5. [Universal Colour-Sheet Causality Theorem](#5-universal-colour-sheet-causality-theorem)
6. [Current Transport Theorems, Exact Profiles, and Obstructions](#6-current-transport-theorems-exact-profiles-and-obstructions)
7. [Topological Invariants, Symmetry Rules, and Symbol Disambiguation](#7-topological-invariants-symmetry-rules-and-symbol-disambiguation)
8. [Eight Canonical Reference Pattern Cards](#8-eight-canonical-reference-pattern-cards)
9. [Scope, Epistemic Boundaries, and Open Ledger](#9-scope-epistemic-boundaries-and-open-ledger)

---

## 1. Unmodified Determinantal $`S^2`$ Action and Tangent-Plane Algebra

### 1.1 Action and Admissibility Domain

Let $`N : \mathbb{R}^{1,d} \to S^2 \subset \mathbb{R}^3`$ be a smooth unit-vector map ($`\lvert N \rvert^2 = 1`$) on flat Minkowski spacetime with metric $`\eta = \mathrm{diag}(-1, 1, \dots, 1)`$ (primarily $`d = 3`$, with $`d = 2`$ and $`d = 1`$ explicitly tracked for slice reductions). Throughout Edition 1.0, the Lagrangian density is the unmodified potential-free determinantal $`S^2`$ action:

```math
\mathcal{L}_\alpha(N, \partial N) = -\bigl[F_\alpha(D) - F_\alpha(1)\bigr], \qquad
F_\alpha(D) = \frac{\sqrt{D} + \alpha D}{1 + 2\alpha}, \qquad \alpha \ge 0,
```

where the determinantal invariant $`D`$ is built from the spacetime differential $`dN = (N_t, N_1, \dots, N_d)`$:

```math
D = -\det(\eta + dN^{\mathsf{T}} dN) > 0.
```

No potential $`V(N)`$, external gauge field, or auxiliary coupling is added. The derivatives of $`F_\alpha`$ are strictly signed on the admissible domain $`D > 0, \alpha \ge 0`$:

```math
F'_\alpha(D) = \frac{\tfrac{1}{2} D^{-1/2} + \alpha}{1 + 2\alpha} > 0, \qquad
2 F'_\alpha(D) = \frac{D^{-1/2} + 2\alpha}{1 + 2\alpha} > 0,
```

```math
F''_\alpha(D) = -\frac{1}{4(1 + 2\alpha) D^{3/2}} < 0, \qquad
\theta(D) := -\frac{2 D F''_\alpha(D)}{F'_\alpha(D)} = \frac{1}{1 + 2\alpha\sqrt{D}} \in (0, 1].
```

### 1.2 Tangent-Plane Reduction and Strict Positivity of $`M`$

At any point $`(t, x)`$, let $`u := N_t \in T_N S^2`$ and $`A := d_x N : \mathbb{R}^d \to T_N S^2`$ (represented in an orthonormal frame on the two-dimensional tangent plane $`T_N S^2`$ as a $`2 \times 1`$ vector $`u`$ and a $`2 \times d`$ matrix $`A`$). Define the $`2 \times 2`$ symmetric tangent-plane matrix

```math
C := I_2 + A A^{\mathsf{T}} - u u^{\mathsf{T}}, \qquad
M := 2 F'_\alpha(D)\,\mathrm{adj}(C) = 2 F'_\alpha(D)\, D\, C^{-1}.
```

**Theorem 1.1 (Determinant Identity and Strict Positivity of $`M`$):** For every smooth $`N : \mathbb{R}^{1,d} \to S^2`$ with $`D > 0`$ and $`\alpha \ge 0`$, the following hold identically:
1. $`D = -\det(\eta + dN^{\mathsf{T}} dN) = \det C`$.
2. Both $`C`$ and $`M`$ are strictly positive definite on $`T_N S^2`$, with $`\det M = (2 F'_\alpha(D))^2 D > 0`$.
3. The canonical conjugate momentum $`\Pi`$ and spatial Lagrangian derivatives $`\partial\mathcal{L}_\alpha/\partial N_i`$ satisfy

```math
\Pi := \frac{\partial \mathcal{L}_\alpha}{\partial N_t} = M u, \qquad
\frac{\partial \mathcal{L}_\alpha}{\partial N_i} = -M N_i,
```

and coincide identically with the columns of the ambient $`(1+d) \times (1+d)`$ formula

```math
\frac{\partial \mathcal{L}_\alpha}{\partial (dN)} = -2 F'_\alpha(D)\, D\, (dN)\,(\eta + dN^{\mathsf{T}} dN)^{-1}.
```

*Proof.* (1) Since $`dN = [u, A]`$ has rank at most $`2`$, Sylvester's determinant identity gives

```math
-\det(\eta + dN^{\mathsf{T}} dN)
= -\det(\eta)\det\bigl(I_{1+d} + \eta^{-1} dN^{\mathsf{T}} dN\bigr)
= \det\bigl(I_2 + dN\,\eta^{-1} dN^{\mathsf{T}}\bigr)
= \det(I_2 - u u^{\mathsf{T}} + A A^{\mathsf{T}}) = \det C.
```

(2) The symmetric matrix $`C_0 := I_2 + A A^{\mathsf{T}}`$ satisfies $`C_0 \ge I_2 > 0`$. Since $`C = C_0 - u u^{\mathsf{T}}`$ subtracts a rank-at-most-one positive-semidefinite matrix from $`C_0`$, Cauchy's eigenvalue interlacing theorem forces the larger eigenvalue of $`C`$ to obey $`\lambda_2(C) \ge \lambda_1(C_0) \ge 1 > 0`$. Because $`\lambda_1(C)\lambda_2(C) = \det C = D > 0`$, we must also have $`\lambda_1(C) > 0`$. Thus $`C > 0`$, $`\mathrm{adj}(C) = D C^{-1} > 0`$, and since $`2 F'_\alpha(D) > 0`$, $`M > 0`$ with $`\det M = (2 F'_\alpha(D))^2 \det(\mathrm{adj}\,C) = (2 F'_\alpha(D))^2 D`$.

(3) Differentiating $`D = \det C`$ gives $`\delta D = \mathrm{tr}(\mathrm{adj}(C)\,\delta C) = -2 u^{\mathsf{T}} \mathrm{adj}(C)\,\delta u + 2 \sum_{i=1}^d N_i^{\mathsf{T}} \mathrm{adj}(C)\,\delta N_i`$. Multiplying by $`-F'_\alpha(D)`$ yields $`\Pi = 2 F'_\alpha(D)\,\mathrm{adj}(C)\,u = M u`$ and $`\partial\mathcal{L}_\alpha/\partial N_i = -2 F'_\alpha(D)\,\mathrm{adj}(C)\,N_i = -M N_i`$. By the matrix push-through identity $`(dN)(\eta + dN^{\mathsf{T}} dN)^{-1} = (I_2 + dN\,\eta^{-1} dN^{\mathsf{T}})^{-1} (dN)\,\eta^{-1} = C^{-1} [u, A]\,\mathrm{diag}(-1, 1, \dots, 1)`$, multiplying by $`-2 F'_\alpha(D) D`$ recovers $`[+M u, -M A]`$. $`\square`$

---

## 2. Canonical Seven-Field Pattern Record Schema

Every study, numerical dataset, or analytical construction adopting Edition 1.0 of this specification records each pattern using the seven applicable fields below. Only applicable fields need to be filled; omitted or undetermined entries must follow the status conventions in Field 7.

| Field | Required Specification | Mandatory Guardrails |
|---|---|---|
| **1. Medium** | Action $`\mathcal{L}_\alpha`$, coupling $`\alpha`$, background and reference frame, spatial dimension $`d`$, domain and boundary conditions, normalization, averaging measure, and background subtractions. | Explicitly separate parameters held fixed from parameters varied. |
| **2. Map** $`(N, \Pi)`$ | Explicit recipe for $`N`$ and conjugate momentum $`\Pi`$ (or equivalent Cauchy data), slice time $`t`$, admissibility $`D > 0`$, and regularity checks; for numerical maps, grid, step size, and truncation justification. | A single snapshot of $`N`$ alone cannot reconstruct motion ($`\Pi \mapsto -\Pi`$ leaves $`N`$ and every slice fibre identical). |
| **3. Form & Rank** | Observed carrier locus, its dimension $`l`$, transverse codimension $`d - l`$, spatial differential rank $`\mathrm{rank}(d_x N)`$, and full differential rank $`\mathrm{rank}(dN)`$ when needed. | Front in 3D has $`l = 2`$; tube axis or ring has $`l = 1`$; isolated zero in 2D has $`l = 0`$; leave $`l`$ unspecified (`—` / `null`) when no distinguished locus exists. Physical mode counts come from dynamics after quotienting redundancies. Apply Section 4 for target values $`p \in S^2`$. |
| **4. Assembly** | Period, shift, orientation, relative phases, gluing, and return after traversal. | Distinguish (a) coincidence of $`N`$, (b) return of full Cauchy data $`(N, \Pi)`$, and (c) return up to an admissible symmetry. Record operation order even when final maps coincide. Separately verify smooth-map compatibility. |
| **5. Symmetries & Invariants** | Admissible joint spacetime and target transformations compatible with background, boundaries, and controls. | Distinguish measured-amplitude winding $`w`$, framing twist $`m`$, primary integer section fluxes $`c_\Sigma`$, Hopf invariant $`H`$, loop index in map space, and Noether charge excess $`Q`$. Attach domain, orientation, and formula to every label; never transfer a sign from one invariant to another without derivation. |
| **6. Observables** | Density, current, integral, measurement window, boundary motion, and boundary leakage. | Distinguish total energy, work in the chosen frame, linear momentum $`P`$, angular momentum $`J`$, and inertial response. For two-region decompositions, report both totals and the exterior remainder. For optics, distinguish principal symbol, packet/group velocity, spatial helicity, and target polarization. |
| **7. Test & Status** | State which property is varied while all others are held fixed. Distinguish admissible form, slice data, PDE solution, energy/cost at fixed integrals, stability, and creation from other data. | Report an exact theorem with hypotheses, a numerical value with error/quadrature tolerance, or `OPEN`. **`0`** denotes a proven or measured zero within stated tolerance; **`null`** denotes no answer (record reason); non-applicability must be stated separately. |

### 2.1 Vocabulary Governance and Update Rules

1. Any new term enters the specification only with: (a) a formal definition, (b) an operational measurement procedure, (c) explicit boundaries of applicability, and (d) a worked example.
2. Discoveries and negative results live in their own sealed packages and are linked from the vocabulary rather than folded in implicitly.
3. Whenever a symbol changes meaning, the legacy convention and an explicit translation rule must be preserved permanently (see Section 7.3). Identical mathematical concepts keep a single canonical name.
4. A proposed term gains canonical status only after passing verification against the existing reference cards (Section 8).

---

## 3. Exact Rank Hierarchy and Global Map Comparison

Confusion between local differential ranks and global image dimension is a common source of error in $`S^2`$ pattern classification. Edition 1.0 distinguishes four separate ranks on a regular patch of a slice $`t = \mathrm{const}`$:

1. **Spatial differential rank** $`r := \mathrm{rank}(d_x N) = \mathrm{rank}(G_{ij})`$, where $`G_{ij} := N_i \cdot N_j`$ is the spatial pullback metric ($`1 \le i, j \le d`$).
2. **Full spacetime differential rank** $`u := \mathrm{rank}(dN) = \mathrm{rank}(G_{\mu\nu})`$, where $`G_{\mu\nu} := N_\mu \cdot N_\nu`$ ($`0 \le \mu, \nu \le d`$).
3. **Global image Gram rank** $`a := \mathrm{rank}(K_N)`$, where $`K_N(x, y) := N(x) \cdot N(y)`$ is the two-point Gram kernel over the spatial slice, so $`a = \dim \mathrm{span}\{N(x)\} \le 3`$.
4. **Cauchy Gram rank** $`b := \mathrm{rank}(K_{N,\Pi})`$, obtained by adjoining the conjugate momentum $`\Pi(x)`$ into the slice Gram matrix, so $`b = \dim \mathrm{span}(\{N(x)\} \cup \{\Pi(x)\}) \le 3`$.

**Theorem 3.1 (Universal Rank Inequalities):** On any nonempty open regular region of a smooth $`d`$-dimensional slice with $`D > 0`$, the four ranks satisfy

```math
0 \le r \le \min(d, 2), \qquad
r \le u \le \min(r + 1, 2), \qquad
r + 1 \le a \le b \le 3.
```

*Proof.* Since $`d_x N(x) : \mathbb{R}^d \to T_{N(x)} S^2`$ maps into a two-dimensional plane, $`0 \le r \le \min(d, 2)`$. Adjoining the single column $`N_t(x) \in T_{N(x)} S^2`$ increases rank by at most $`1`$ and never exceeds $`\dim T_{N(x)} S^2 = 2`$, giving $`r \le u \le \min(r + 1, 2)`$. At any point $`x_0`$ where $`\mathrm{rank}(d_x N(x_0)) = r`$, the vector $`N(x_0)`$ is orthogonal to $`T_{N(x_0)} S^2`$, while the image of $`d_x N(x_0)`$ spans an $`r`$-dimensional subspace of $`T_{N(x_0)} S^2`$. First-order variations $`N(x_0 + \varepsilon v) = N(x_0) + \varepsilon d_x N(x_0) v + O(\varepsilon^2)`$ therefore span at least $`r + 1`$ linearly independent vectors in $`\mathbb{R}^3`$, forcing $`a \ge r + 1`$. Adjoining $`\Pi(x) \in \mathbb{R}^3`$ cannot reduce the span and cannot exceed $`\dim \mathbb{R}^3 = 3`$, hence $`a \le b \le 3`$. $`\square`$

**Key Diagnostic Examples:**
- **Non-constant small circle at nonzero latitude** (Card 2, $`N = (r\cos\xi, r\sin\xi, h)`$, $`0 < \lvert h \rvert < 1`$): locally $`r = u = 1`$, yet the image spans all of $`\mathbb{R}^3`$, so $`a = b = 3`$. Three linearly independent values in $`\mathbb{R}^3`$ do *not* imply three independent derivatives.
- **Homogeneous rotor** (Card 1, $`N = (\cos at, \sin at, 0)`$): on a spatial slice $`r = 0, a = 1`$, while time motion lifts $`u = 1`$ and $`\Pi \perp N`$ lifts $`b = 2`$.
- **Full rank $`u = 2`$ with $`B = 0`$:** A spatial slice can have $`r = 1`$ (hence $`B = 0`$) while $`N_t`$ is transverse to the spatial gradient, giving $`u = 2`$. Formulas dividing by $`\lvert B \rvert^2`$ do not apply there.

### 3.1 Comparing Whole Maps up to $`O(3)`$ vs $`SO(3)`$

When comparing two entire maps on a fixed point-to-point domain correspondence:
1. Two maps $`N, \tilde{N}`$ agree up to a constant orthogonal target isometry $`O \in O(3)`$ if and only if their two-point Gram kernels coincide: $`K_N(x, y) = K_{\tilde{N}}(x, y)`$ for all $`x, y`$.
2. When $`a = \mathrm{rank}(K_N) = 3`$, distinguishing proper rotations $`SO(3)`$ from improper reflections $`O(3) \setminus SO(3)`$ requires recording the sign of the oriented anchor volume $`\det[N(x_1), N(x_2), N(x_3)]`$ on three linearly independent anchor points $`x_1, x_2, x_3`$.
3. To compare full Cauchy data $`(N, \Pi)`$, include all mixed inner products $`N(x) \cdot \Pi(y)`$ and $`\Pi(x) \cdot \Pi(y)`$ in $`K_{N,\Pi}`$.
4. When the admissible target symmetry is restricted to a proper subgroup (e.g., rotations fixing a background pole or axis), check the transformation of both anchors and background explicitly. Low-order moments, visual plots, and any selected subset of colour fibres can coincide for genuinely distinct maps.

---

## 4. Complete Colour-Fibre Calculus

### 4.1 Regular Preimages Across Dimensions

A **colour** is a target point $`p \in S^2`$ specified in a declared target frame. A **colour fibre** in a 3D spatial slice is a connected one-dimensional component of the regular preimage $`N^{-1}(p)`$.

- **Local vs global regularity:** Locally around $`x \in N^{-1}(p)`$, $`\mathrm{rank}(d_x N(x)) = 2`$ implies that $`N^{-1}(p)`$ is a smooth 1D curve. Global regularity of the colour $`p`$ requires $`\mathrm{rank}(d_x N(x)) = 2`$ at **every** point $`x \in N^{-1}(p)`$. A critical value may still possess smooth regular arcs, but continuation across a critical point is never automatic.
- **Topology by dimension:**
  - In a compact 3D slice without boundary, any nonempty regular preimage $`N^{-1}(p)`$ is a finite disjoint union of smooth circles. In open $`\mathbb{R}^3`$, compactness of $`N^{-1}(p)`$ must be checked separately (fibres may escape to infinity as open lines).
  - In a genuine 2D spatial slice ($`d = 2`$), regular rank-2 preimages are isolated points ($`l = 0`$). Extending a 2D map independently of $`z`$ turns those points into straight lines (in open $`\mathbb{R}^3`$) or circles (if $`z`$ is periodic).
  - In 1D ($`d = 1`$), spatial rank 2 never occurs ($`r \le \min(1, 2) = 1`$).
  - In $`(1+3)`$-dimensional spacetime, a regular preimage of full rank $`u = 2`$ is a smooth 2D **colour sheet**.
- **Distinct operational objects:** A chain of neighbouring arrows, an energy-flux streamline, a tube axis, and a colour fibre $`N^{-1}(p)`$ are defined by four distinct operations and need not coincide. A jump in component numbering across time steps does not by itself prove a discontinuity in $`N`$.

### 4.2 Pullback Area Form, Kinematical Fields, and Colour Velocity

Let $`\Omega_{S^2}`$ be the unit-sphere area 2-form normalized by $`\int_{S^2} \Omega_{S^2} = 4\pi`$ (in positive orientation, standard Berry curvature is $`F/2`$). Define the pullback 2-form $`F := N^* \Omega_{S^2} = \tfrac{1}{2} F_{\mu\nu}\, dx^\mu \wedge dx^\nu`$ in a right-handed 3D spatial frame:

```math
F_{\mu\nu} = N \cdot (N_\mu \times N_\nu), \qquad
E_i := F_{0i} = N \cdot (N_t \times N_i), \qquad
B_i := \frac{1}{2} \varepsilon_{ijk} F_{jk}.
```

*(Sign convention: under the opposite definition $`E_i^{\mathrm{alt}} = F_{i0}`$, reverse the sign of $`E`$ in every formula below.)*

On every smooth patch prior to coarse-graining or averaging:

```math
dF = 0, \qquad F \wedge F = 0, \qquad \nabla \cdot B = 0, \qquad \partial_t B = \nabla \times E, \qquad E \cdot B = 0.
```

> **Coarse-Phase Artifact Warning:** Principal-branch angle wrapping on sparse discrete grids can manufacture spurious unit sources even when all fine subcells have zero topological flux (see Card 8). Whenever coarse-graining phase angles, retain discarded winding turns explicitly.

At any spatial rank-2 point ($`B \neq 0`$), $`d_x N(B) = 0`$ and $`\ker(d_x N) = \mathbb{R} B`$, so $`B`$ is tangent to the colour fibre. Define the **transverse colour velocity**:

```math
U := \frac{B \times E}{\lvert B \rvert^2}.
```

Then $`U`$ is the unique vector satisfying

```math
N_t + d_x N(U) = 0, \qquad U \cdot B = 0, \qquad E = U \times B, \qquad \partial_t B = \nabla \times (U \times B).
```

Preimage geometry leaves the longitudinal velocity component along $`B`$ completely unconstrained. The Lorentz-type quadratic invariant of $`F`$ reads

```math
I_4 := \lvert B \rvert^2 - \lvert E \rvert^2 = \lvert B \rvert^2 \bigl(1 - \lvert U \rvert^2\bigr).
```

When $`I_4 < 0`$ ($`\lvert U \rvert > 1`$), no causal worldline can stay on that colour value. When $`B = 0`$, division by $`\lvert B \rvert^2`$ is undefined.

### 4.3 Canonical Momentum Density, Noether Currents, and Dual Vector $`h_e`$

Fix a unit target axis $`e \in S^2`$ with **positive rotation generator** $`K := e \times N \in T_N S^2`$. Define the canonical momentum / energy-flux vector $`S`$ and the $`e`$-axis Noether charge density $`q_e`$ and spatial current $`j_e`$:

```math
S_i := -\Pi \cdot N_i = -(A^{\mathsf{T}} \Pi)_i, \qquad
q_e := (e \times N) \cdot \Pi = K^{\mathsf{T}} \Pi, \qquad
j_{e,i} := (e \times N) \cdot \frac{\partial \mathcal{L}_\alpha}{\partial N_i} = -(A^{\mathsf{T}} M K)_i.
```

Equivalently, introducing the full $`\mathbb{R}^3`$ internal Noether triples

```math
\mathbf{q} := N \times \Pi, \qquad
\mathbf{j}_i := N \times \frac{\partial \mathcal{L}_\alpha}{\partial N_i} = -N \times M N_i,
```

we have $`q_e = e \cdot \mathbf{q}`$ and $`j_{e,i} = e \cdot \mathbf{j}_i`$.

- **Conservation law:** On any PDE solution with constant axis $`e`$, $`\partial_t q_e + \nabla \cdot j_e = 0`$. Under the opposite generator $`-e \times N`$ (or an overall minus sign before $`\partial\mathcal{L}_\alpha/\partial N_\mu`$), **both** $`q_e`$ and $`j_e`$ reverse sign together. For a spacetime-varying axis $`e(t, x)`$,
  ```math
  \partial_t q_e + \nabla \cdot j_e = \mathbf{q} \cdot \partial_t e + \sum_{i=1}^3 \mathbf{j}_i \cdot \partial_i e.
  ```
- **Dual vector $`h_e`$:** At every spatial rank-2 point ($`B \neq 0`$), $`d_x N`$ restricts to a linear isomorphism $`B^\perp \xrightarrow{\sim} T_N S^2`$. Hence there exists a unique spatial vector $`h_e \perp B`$ solving $`d_x N(h_e) = e \times N`$. Computing its cross product with $`B`$ gives $`(B \times h_e)_i = \Omega_{S^2}(e \times N, N_i) = N \cdot ((e \times N) \times N_i) = e \cdot N_i = \partial_i(e \cdot N)`$, so

```math
B \times h_e = \nabla(e \cdot N), \qquad
h_e = \frac{\nabla(e \cdot N) \times B}{\lvert B \rvert^2}.
```

### 4.4 Exact Transport and Tube-Side Flux Theorems

**Theorem 4.1 (Pointwise Colour-Fibre Transport Identities):** At every spatial rank-2 point ($`B \neq 0`$) with $`D > 0`$ and $`\alpha \ge 0`$, prior to background subtraction or spatial averaging:

```math
S \cdot B = 0, \qquad j_e \cdot B = 0, \qquad S \cdot U = \Pi \cdot u, \qquad q_e = -S \cdot h_e = U \cdot j_e.
```

Consequently:
1. If $`q_e \neq 0`$ and $`\lvert U \rvert < 1`$, then $`\lvert j_e \rvert \ge \lvert q_e \rvert / \lvert U \rvert > \lvert q_e \rvert`$. Thus $`j_e`$ cannot equal the convective flux $`q_e U`$. Exact pointwise coincidence $`j_e = q_e U`$ with $`q_e \neq 0`$ requires $`\lvert U \rvert = 1`$ and $`j_e \parallel U`$. (Because $`q_e`$ is a signed charge density, $`\lvert j_e \rvert > \lvert q_e \rvert`$ does **not** imply superluminal signal propagation.)
2. Away from the target poles $`N = \pm e`$, at spatial rank 2 we have $`j_e \neq 0`$ even when $`q_e = 0`$ (since $`K \neq 0`$, $`M > 0`$, and $`A^{\mathsf{T}}`$ is injective on $`T_N S^2`$).
3. Helical identity without dividing by $`B`$: whenever $`N_z = -k(e \times N)`$ at a point (even if $`B = 0`$), $`S_z = -\Pi \cdot N_z = k q_e`$ holds identically.
4. Momentum-reversal control: holding $`N`$ (and every slice colour fibre) fixed while reversing $`\Pi \mapsto -\Pi`$ reverses $`u, U, E, q_e, S`$ while preserving $`D, B, M, j_e`$ and the total energy density (a rotating background requires separate checking).

*Proof.* Since $`A B = 0`$, $`S \cdot B = -\Pi^{\mathsf{T}} A B = 0`$ and $`j_e \cdot B = -K^{\mathsf{T}} M A B = 0`$. Since $`A U = -u`$, $`S \cdot U = -\Pi^{\mathsf{T}} A U = \Pi^{\mathsf{T}} u`$, and by symmetry $`M^{\mathsf{T}} = M`$,

```math
U \cdot j_e = -K^{\mathsf{T}} M (A U) = K^{\mathsf{T}} M u = K^{\mathsf{T}} \Pi = q_e.
```

Similarly, since $`A h_e = K`$, $`-S \cdot h_e = \Pi^{\mathsf{T}} A h_e = \Pi^{\mathsf{T}} K = q_e`$. For $`q_e \neq 0`$ and $`\lvert U \rvert < 1`$, Cauchy–Schwarz gives $`\lvert q_e \rvert = \lvert U \cdot j_e \rvert \le \lvert U \rvert \lvert j_e \rvert`$, whence $`\lvert j_e \rvert \ge \lvert q_e \rvert / \lvert U \rvert > \lvert q_e \rvert`$. If $`j_e = q_e U`$, then $`q_e = U \cdot j_e = q_e \lvert U \rvert^2`$, forcing $`\lvert U \rvert = 1`$. $`\square`$

For a moving control volume $`V(t)`$ on a PDE solution, the Reynolds transport balance reads

```math
\frac{d}{dt} \int_{V(t)} q_e\, d^3 x = -\int_{\partial V(t)} (j_e - q_e V_{\mathrm{gr}}) \cdot n\, dA.
```

On lateral walls tracking a fixed set of colours, $`V_{\mathrm{gr}} \cdot n = U \cdot n`$; endcaps must always be included in the boundary integral.

**Theorem 4.2 (Exact Tube-Side Relative Flux Formula):** Let $`n`$ be any unit spatial normal orthogonal to the colour fibre ($`n \perp B`$), and denote the full $`\mathbb{R}^3`$ internal current flux across $`n`$ by $`\mathbf{j}(n) := \sum_{i=1}^3 \mathbf{j}_i n_i = -N \times M A n`$. Then at every spatial rank-2 point with $`D > 0`$ and $`\alpha \ge 0`$,

```math
\mathbf{j}(n) - (N \times \Pi)(U \cdot n) = -N \times M A\bigl[n - U(U \cdot n)\bigr].
```

This full internal triple vanishes if and only if $`U = \pm n`$ (in which case it vanishes identically).

*Proof.* Using $`\Pi = M u = -M A U`$, we obtain $`-(N \times \Pi)(U \cdot n) = +N \times M A U (U \cdot n)`$. Adding $`\mathbf{j}(n) = -N \times M A n`$ yields the displayed identity. Since both $`n`$ and $`U`$ lie in $`B^\perp`$, so does $`w := n - U(U \cdot n)`$. Because $`A : B^\perp \to T_N S^2`$ is bijective, $`M > 0`$ is invertible on $`T_N S^2`$, and $`N \times (\cdot)`$ is an isometry on $`T_N S^2`$, the right-hand side vanishes if and only if $`w = 0`$. Taking the inner product of $`n = (U \cdot n) U`$ with $`n`$ gives $`1 = (U \cdot n)^2`$, so $`U \cdot n = \pm 1`$ and therefore $`U = \pm n`$. $`\square`$

> **Projection & Cancellation Caveat:** Vanishing of a *single* axis component $`e \cdot [\mathbf{j}(n) - (N \times \Pi)(U \cdot n)]`$ or of the integrated flux over a closed surface does **not** require $`U = \pm n`$. Always report the chosen axis $`e`$, the surface patch, and whether non-zero relative fluxes cancel tangentially or across opposite sides.

### 4.5 Explicit Sign-Check and $`B = 0`$ Helical Benchmarks

Take the reference slice $`N = e_3`$, $`N_x = e_1`$, $`N_y = e_2`$, $`N_z = 0`$, $`u = -v e_1`$, and $`e = e_2`$. Then $`C = \mathrm{diag}(2 - v^2, 2)`$, $`D = 2(2 - v^2) > 0`$ for $`v^2 < 2`$, $`B = \hat{z}`$, $`E = -v\hat{y}`$, $`U = v\hat{x}`$, $`K = e_1`$, $`h_e = \hat{x}`$, $`q_e = -v M_{11}`$, $`j_{e,x} = -M_{11}`$, and $`S_x = +v M_{11}`$. At $`v = 0.6`$ ($`D = 3.280000`$):

| $`\alpha`$ | $`v`$ | $`D`$ | $`M_{11}`$ | $`M_{22}`$ | $`U_x`$ | $`q_e`$ | $`j_{e,x}`$ | $`S_x`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000000 | 0.6 | 3.280000 | 1.104315 | 0.905539 | 0.6 | -0.662589 | -1.104315 | 0.662589 |
| 0.003095 | 0.6 | 3.280000 | 1.109825 | 0.910057 | 0.6 | -0.665895 | -1.109825 | 0.665895 |
| 0.500000 | 0.6 | 3.280000 | 1.552158 | 1.272769 | 0.6 | -0.931295 | -1.552158 | 0.931295 |

For the $`B = 0`$ helical benchmark ($`N = e_3`$, $`e = e_2`$, $`N_x = N_y = 0`$, $`N_z = -k e_1`$ with $`k = 1.7`$, $`u = (0.4, 0.3)`$, $`\alpha = 0.003095`$): $`D = 3.379900`$, $`\lvert B \rvert = 0`$, $`q_e = 0.218697`$, and $`S_z = k q_e = 0.371785`$ with zero residual, confirming Theorem 4.1(3) without dividing by $`B`$.

---

## 5. Universal Colour-Sheet Causality Theorem

Small perturbations of the determinantal $`S^2`$ action $`\mathcal{L}_\alpha`$ propagate according to two symmetric characteristic metrics: the induced metric $`g`$ and the second characteristic metric $`G_2`$ whose inverse is the convex combination of $`g^{-1}`$ and $`\eta^{-1}`$ with weight $`\theta(D) = (1 + 2\alpha\sqrt{D})^{-1}`$:

```math
g := \eta + dN^{\mathsf{T}} dN, \qquad
G_2^{-1} := \theta(D)\, g^{-1} + \bigl(1 - \theta(D)\bigr)\,\eta^{-1}, \qquad
\theta(D) = -\frac{2 D F''_\alpha(D)}{F'_\alpha(D)} = \frac{1}{1 + 2\alpha\sqrt{D}}.
```

**Theorem 5.1 (Universal Colour-Sheet Causality Theorem):** At every spatial rank-2 point ($`B \neq 0`$) with $`D > 0`$ and $`\alpha \ge 0`$, let $`V := (1, U)`$ and, for any longitudinal velocity $`s \in \mathbb{R}`$ along the unit fibre tangent $`\hat{b} := B / \lvert B \rvert`$, let $`V_s := (1, U + s\hat{b})`$. Because $`V, V_s \in \ker(dN)`$, both characteristic metrics coincide identically with the flat Minkowski metric on the entire tangent plane of the colour sheet:

```math
g V = G_2 V = \eta V, \qquad
g(V, V) = G_2(V, V) = \eta(V, V) = \lvert U \rvert^2 - 1,
```

```math
g V_s = G_2 V_s = \eta V_s, \qquad
g(V_s, V_s) = G_2(V_s, V_s) = \eta(V_s, V_s) = \lvert U \rvert^2 + s^2 - 1.
```

In particular, membership of a colour-sheet tangent vector $`V_s`$ in **both** characteristic causal cones is identically equivalent to the flat-space condition $`\lvert U \rvert^2 + s^2 \le 1`$ (and $`\lvert U \rvert \le 1`$ for the normal trajectory $`V`$), uniformly across all couplings $`\alpha \ge 0`$ and all admissible field strengths $`D > 0`$.

*Proof.* Because $`N_t + d_x N(U) = 0`$ and $`d_x N(\hat{b}) = 0`$, every vector $`W \in \{V, V_s\}`$ satisfies $`dN(W) = 0`$. Consequently,

```math
g W = (\eta + dN^{\mathsf{T}} dN) W = \eta W \implies g^{-1}(\eta W) = W.
```

Applying $`G_2^{-1}`$ to $`\eta W`$ therefore yields

```math
G_2^{-1}(\eta W) = \theta g^{-1}(\eta W) + (1 - \theta)\eta^{-1}(\eta W) = \theta W + (1 - \theta) W = W,
```

whence $`G_2 W = \eta W`$. Contracting with $`W`$ gives $`g(W, W) = G_2(W, W) = \eta(W, W)`$. Since $`U \cdot \hat{b} = 0`$ and $`\lvert \hat{b} \rvert = 1`$, $`\eta(V, V) = \lvert U \rvert^2 - 1`$ and $`\eta(V_s, V_s) = \lvert U \rvert^2 + s^2 - 1`$. $`\square`$

> **Mandatory Dynamical Caveat:** Theorem 5.1 is an exact algebraic property of restricting $`g`$ and $`G_2`$ to $`\ker(dN)`$. It does **not** by itself prove that the colour sheet is a bicharacteristic geodesic or that a physical perturbation is excited or transported along the colour sheet.

### 5.1 Machine Verification Across 192 Deterministic Jets

To verify Theorems 1.1, 4.1, 4.2, 5.1, and 6.2 simultaneously across weak, moderate, and strong couplings and across all three speed regimes ($`\lvert U \rvert < 1`$, $`\lvert U \rvert = 1`$, $`\lvert U \rvert > 1`$), `verify_s2_pattern_language.py` independently generates **192 deterministic regular jets** (seed `262`, $`\alpha \in \{0.0, 0.003095, 0.5\}`$, speeds $`\lvert U \rvert \in \{0.4, 0.75, 1.0, 1.1\}`$, 16 jets per cell; 96 subluminal, 48 luminal, 48 superluminal; longitudinal shift $`s = 0.35`$; minimum observed $`D_{\min} = 0.773798`$, minimum eigenvalue $`\lambda_{\min}(M) = 0.547832`$):

| Identity / Diagnostic Check (192 Jets) | Max Residual |
|---|---:|
| Transverse velocity recovery $`\lVert U - U_{\mathrm{target}} \rVert`$ | `3.42e-16` |
| Fibre orthogonality $`\lvert S \cdot B \rvert`$ | `3.89e-16` |
| Fibre orthogonality $`\lvert j_e \cdot B \rvert`$ | `1.94e-16` |
| Noether–colour identity $`\lvert q_e - U \cdot j_e \rvert`$ | `4.44e-16` |
| Dual-vector charge identity $`\lvert q_e + S \cdot h_e \rvert`$ | `3.33e-16` |
| Energy-flux contraction $`\lvert S \cdot U - \Pi \cdot u \rvert`$ | `8.88e-16` |
| Dual-vector map check $`\lVert A h_e - K \rVert`$ | `3.43e-16` |
| Cross-product gradient check $`\lVert B \times h_e - \nabla(e \cdot N) \rVert`$ | `2.48e-16` |
| Ambient $`4 \times 4`$ vs tangent-plane derivative | `1.55e-15` |
| Current reconstruction $`\mathbf{j}_1 \times \mathbf{j}_2 = (2 F'_\alpha)^2 D F_{12} N`$ | `6.66e-16` |
| Current reconstruction $`\mathbf{q} \times \mathbf{j}_2 = -(2 F'_\alpha)^2 D E_2 N`$ | `8.88e-16` |
| First characteristic cone $`\lVert g V - \eta V \rVert`$ | `9.69e-16` |
| Second characteristic cone $`\lVert G_2 V - \eta V \rVert`$ | `1.45e-15` |
| Longitudinal shift $`\lVert g V_s - \eta V_s \rVert`$ ($`s = 0.35`$) | `8.07e-16` |
| Longitudinal shift $`\lVert G_2 V_s - \eta V_s \rVert`$ ($`s = 0.35`$) | `1.16e-15` |
| Tube-side relative flux identity (Theorem 4.2) | `6.75e-16` |
| Exact tube-side null at $`U = n`$ (48 luminal jets) | `9.04e-16` |
| Momentum-reversal control ($`\Pi \mapsto -\Pi`$) | `1.78e-15` |

---

## 6. Current Transport Theorems, Exact Profiles, and Obstructions

Throughout this section, consider the total Noether current $`J^\mu = (q_e, j_e)`$ of a single constant target axis $`e`$ on flat $`\mathbb{R}^{1,3}`$ with $`D > 0`$ and $`\alpha \ge 0`$. No electromagnetic identification is assumed.

### 6.1 Open-Domain Null-Ray Theorem

**Theorem 6.1 (Straight Null Transport on Open Regular Domains):** Suppose on an open spacetime domain of regular colour fibres ($`B \neq 0`$) we have $`q_e \neq 0`$ and zero pointwise relative flux $`(j_e - q_e U) \cdot n = 0`$ across every infinitesimal lateral patch ($`n \perp B`$) moving with the colour. Then:
1. $`j_e = q_e U`$, which is equivalent to $`J^\mu \partial_\mu N = 0`$ (i.e., $`dN(J) = 0`$).
2. In spherical coordinates $`N = (\sin f\cos\phi, \sin f\sin\phi, \cos f)`$ aligned with axis $`e`$ (away from poles $`\sin f = 0`$, where $`q_e = 0`$), $`dN(J) = 0`$ is strictly equivalent to
   ```math
   \partial f \cdot \partial \phi = 0, \qquad (\partial \phi)^2 = 0,
   ```
   where contractions use $`\eta^{-1}`$.
3. On an open domain, $`k_\nu := \partial_\nu \phi`$ satisfies the flat-space null geodesic equation $`k^\mu \partial_\mu k_\nu = \tfrac{1}{2}\partial_\nu(k^2) = 0`$, and $`J^\mu`$ is collinear with $`k^\mu`$. Consequently, **nonzero Noether charge cannot travel along a curved trajectory inside an open domain while remaining locked to the same colour at every point.**

*Proof.* Since both $`j_e`$ and $`U`$ lie in $`B^\perp`$, vanishing of $`(j_e - q_e U) \cdot n`$ for all $`n \perp B`$ forces $`j_e = q_e U`$. Because $`q_e \neq 0`$ and $`N_t + d_x N(U) = 0`$, $`j_e = q_e U \iff q_e N_t + j_e^i N_i = 0 \iff J^\mu \partial_\mu N = 0`$. Setting $`X := df`$ and $`Y := \sin f\, d\phi`$, we have $`C = \begin{pmatrix} 1 + X^2 & X \cdot Y \\ X \cdot Y & 1 + Y^2 \end{pmatrix}`$, so

```math
D = (1 + X^2)(1 + Y^2) - (X \cdot Y)^2, \qquad
J^\mu = -2 F'_\alpha(D)\sin f\,\bigl[(1 + X^2) Y^\mu - (X \cdot Y) X^\mu\bigr].
```

Contracting with $`X_\mu`$ yields $`J^\mu X_\mu = -2 F'_\alpha(D)\sin f\,(X \cdot Y)`$, so $`J^\mu \partial_\mu f = 0 \iff X \cdot Y = 0 \iff \partial f \cdot \partial\phi = 0`$. Substituting $`X \cdot Y = 0`$ and contracting with $`Y_\mu`$ yields $`J^\mu Y_\mu = -2 F'_\alpha(D)\sin f\,(1 + X^2) Y^2`$. Because $`C > 0`$ by Theorem 1.1, its diagonal entry satisfies $`1 + X^2 > 0`$; hence $`J^\mu \partial_\mu \phi = 0 \iff Y^2 = 0 \iff (\partial\phi)^2 = 0`$. The converse holds immediately. On an open domain, $`k^2 = \eta^{\alpha\beta}\partial_\alpha\phi\,\partial_\beta\phi \equiv 0`$ may be differentiated in every spacetime direction, giving $`k^\mu \partial_\mu k_\nu = k^\mu \partial_\nu k_\mu = \tfrac{1}{2}\partial_\nu(k^2) = 0`$. Since $`J^\mu = -2 F'_\alpha(D)\sin^2 f\,(1 + X^2)\, k^\mu`$, the integral curves of $`J^\mu`$ are straight Minkowski null lines, and local branch choices of $`\phi`$ glue with identical $`k_\nu`$. $`\square`$

> **Scope Caveats for Theorem 6.1:** (a) If $`k^2 = 0`$ holds only on a single hypersurface rather than an open set, normal derivatives of $`k^2`$ need not vanish. (b) The obstruction does not rule out closed rings whose colour varies along the trajectory, net flux cancellation across a finite cross-section, or sign-alternating pulsations; vanishing integrated flux across an entire ring boundary is strictly weaker than pointwise locking.

### 6.2 Independent Geometry Reconstruction from Internal Currents

**Theorem 6.2 (Current-to-Colour Line Reconstruction):** With the full internal Noether triples $`\mathbf{q} = N \times \Pi`$ and $`\mathbf{j}_i = -N \times M N_i`$,

```math
\mathbf{j}_i \times \mathbf{j}_j = \bigl(2 F'_\alpha(D)\bigr)^2 D\, F_{ij}\, N, \qquad
\mathbf{q} \times \mathbf{j}_i = -\bigl(2 F'_\alpha(D)\bigr)^2 D\, E_i\, N.
```

At $`\alpha = 0`$, the prefactor $`(2 F'_0(D))^2 D = 1`$ identically. Reconstructing the colour line $`\mathbb{R} N`$ from a spatial pair $`(i, j)`$ requires **two non-collinear internal current vectors**, i.e., $`F_{ij} \neq 0`$ (linear independence of spatial directions $`i, j`$ alone is insufficient if one lies along $`B`$). Choosing sphere orientation and fixing the overall sign against the reference map remain necessary.

*Proof.* For any $`v, w \in T_N S^2`$, $`(N \times v) \times (N \times w) = [N \cdot (v \times w)] N`$. Applying this to $`v = -M N_i, w = -M N_j`$ yields $`[N \cdot (M N_i \times M N_j)] N = (\det M) F_{ij} N = (2 F'_\alpha)^2 D F_{ij} N`$. Applying it to $`v = M u, w = -M N_i`$ yields $`-(\det M) E_i N = -(2 F'_\alpha)^2 D E_i N`$. $`\square`$

On the explicit reference slice of Section 4.5 ($`\alpha = 0.003095, v = 0.6, D = 3.280000, B = \hat{z}`$), $`F_{12} = 1`$ gives $`(\mathbf{j}_1 \times \mathbf{j}_2)_z = (2 F'_\alpha)^2 D = 1.010004`$ (recovering $`+N = e_3`$ to machine precision), whereas the linearly independent spatial pair $`(1, 3)`$ has $`F_{13} = 0`$ and gives $`\lVert \mathbf{j}_1 \times \mathbf{j}_3 \rVert = 0`$.

### 6.3 Exact Travelling-Profile Benchmark Family

Consider the exact travelling-wave ansatz $`f = f(x)`$, $`\phi = \omega t - k z`$ with $`k > 0`$. Set $`g(f) := 1 + (k^2 - \omega^2)\sin^2 f`$ and $`Y_0 := (f')^2`$. Then $`D = g(1 + Y_0)`$, the $`\phi`$ Euler–Lagrange equation holds identically, and the autonomous $`f`$ equation with initial condition $`f(0) = 0, f'(0) = 1`$ admits the exact first integral

```math
-\sqrt{\frac{g}{1 + Y_0}} + \alpha g(Y_0 - 1) = -\frac{1}{\sqrt{2}}.
```

Whenever $`\min_f g(f) > 1/2`$, the left-hand side at $`Y_0 = 0`$ is strictly below $`-1/\sqrt{2}`$ and strictly increasing in $`Y_0`$, determining a unique smooth positive branch $`Y_0(f) > 0`$ with spatial period $`L_x = \int_0^{2\pi} df/\sqrt{Y_0(f)}`$ (smooth in $`N`$ across the poles; away from poles, regular colour fibres run along $`y`$). Setting $`A(f) := 2 F'_\alpha(D)(1 + Y_0)\sin^2 f`$:

```math
U_z = \frac{\omega}{k}, \qquad q_3 = \omega A, \qquad j_{3,z} = k A, \qquad S_z = k q_3, \qquad
j_{3,z} - U_z q_3 = A\,\frac{k^2 - \omega^2}{k}.
```

Because $`k > 0`$, on the regular domain $`\sin f \neq 0`$ (where $`A(f) > 0`$ and $`U = (B \times E)/\lvert B \rvert^2`$ is well defined), the three transport regimes are separated by comparing $`\lvert \omega \rvert`$ against $`k`$ (explicitly including negative frequency $`\omega = -k`$; at target poles $`\sin f = 0`$, such as $`x = 0`$ where $`f = 0`$, $`A = 0`$, $`U`$ is undefined, and the continuously extended relative current $`A(k^2 - \omega^2)/k`$ vanishes):
- **Subluminal colour speed ($`\lvert \omega \rvert < k`$, $`\lvert U_z \rvert < 1`$):** on the regular domain $`\sin f \neq 0`$, strictly positive relative current $`j_{3,z} - U_z q_3 > 0`$ passes through the moving colours.
- **Luminal / null colour transport ($`\lvert \omega \rvert = k`$, both $`\omega = +k`$ and $`\omega = -k`$):** $`g \equiv 1`$, $`Y_0 \equiv 1`$, $`f(x) = x`$, $`L_x = 2\pi`$, exact straight null colour transport on $`\sin f \neq 0`$ with $`j_{3,z} - U_z q_3 \equiv 0`$.
- **Superluminal pattern speed ($`\lvert \omega \rvert > k`$, $`\lvert U_z \rvert > 1`$):** on the regular domain $`\sin f \neq 0`$, opposite-sign relative current $`j_{3,z} - U_z q_3 < 0`$; pattern speed exceeds unity without superluminal signal transfer.

#### Exact Period-Integrated Quadrature Benchmarks (`n = 16` vs `n = 32` Gauss–Legendre on $`[0, \pi/2]`$, agreement $`< 10^{-8}`$)

| $`\alpha`$ | $`\omega`$ | $`k`$ | $`U_z`$ | $`L_x`$ | $`\int q_3`$ | $`\int j_{3,z}`$ | $`\int (j_{3,z} - U_z q_3)`$ | Sampled $`D_{\min}`$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.000000 | 0.6 | 1.0 | 0.60 | 5.059492 | 1.927346 | 3.212244 | 2.055836 | 2.000012 |
| 0.000000 | 1.0 | 1.0 | 1.00 | 6.283185 | 4.442883 | 4.442883 | 0.000000 | 2.000000 |
| 0.000000 | -1.0 | 1.0 | -1.00 | 6.283185 | -4.442883 | 4.442883 | 0.000000 | 2.000000 |
| 0.000000 | 1.0 | 0.8 | 1.25 | 8.423793 | 6.884993 | 5.507994 | -3.098247 | 0.819204 |
| 0.003095 | 0.6 | 1.0 | 0.60 | 5.087000 | 1.945621 | 3.242702 | 2.075329 | 2.000012 |
| 0.003095 | 1.0 | 1.0 | 1.00 | 6.283185 | 4.454204 | 4.454204 | 0.000000 | 2.000000 |
| 0.003095 | -1.0 | 1.0 | -1.00 | 6.283185 | -4.454204 | 4.454204 | 0.000000 | 2.000000 |
| 0.003095 | 1.0 | 0.8 | 1.25 | 8.385765 | 6.853295 | 5.482636 | -3.083983 | 0.822495 |

*(Values shown at order $`n = 32`$; column 9 reports the minimum over the interior $`n = 32`$ Gauss–Legendre nodes (`sampled_Dmin`), strictly above the exact analytic endpoint minima $`D(0) = 2.000000`$ for $`\omega = 0.6, k = 1.0`$ and $`D(\pi/2) = 0.819200`$ for $`\alpha = 0, \omega = 1.0, k = 0.8`$. All 16 profiles for $`n \in \{16, 32\}`$ are stored unrounded in `s2_pattern_language_data.json` and independently recomputed by `verify_s2_pattern_language.py`.)*

### 6.4 Axisymmetric Ring Reciprocity and Cylinder Integral Obstruction

In cylindrical coordinates $`(\rho, \varphi, z)`$, let $`f = f(\rho, z)`$ and $`\phi = m\varphi + \omega t`$ with $`m\omega \neq 0`$.

**Theorem 6.3 (Axisymmetric Speed–Current Reciprocity and Cylinder Obstruction):**
1. At every regular spatial rank-2 point with $`q_3 \neq 0`$, the transverse azimuthal colour speed and the orthonormal current-to-charge ratio are reciprocals:
   ```math
   U_{\hat{\varphi}} = -\frac{\omega \rho}{m}, \qquad
   \frac{j_{3,\hat{\varphi}}}{q_3} = -\frac{m}{\omega \rho}, \qquad
   U_{\hat{\varphi}} \cdot \frac{j_{3,\hat{\varphi}}}{q_3} = 1.
   ```
   (For example, at $`m = 2, \omega = 0.6, \rho = 1.5`$: $`U_{\hat{\varphi}} = -0.450000`$, $`j_{3,\hat{\varphi}}/q_3 = -2.222222`$, product $`= 1.000000`$, critical cylinder $`\rho_* = \lvert m/\omega \rvert = 3.333333`$.) Charge therefore circulates **through** successive colours while remaining tangent to the toroidal level surfaces; equality of the two speeds holds only on the single cylinder $`\rho = \lvert m/\omega \rvert`$.
2. For a stationary profile $`f(\rho, z)`$, $`D = (1 + \lvert \nabla f \rvert^2)(1 + C\sin^2 f)`$ with $`C(\rho) := m^2/\rho^2 - \omega^2`$. Multiplying the $`f`$ Euler–Lagrange equation by $`f`$ and integrating over space with vanishing boundary term gives
   ```math
   0 = \int F'_\alpha(D)\Bigl[(1 + C\sin^2 f)\lvert \nabla f \rvert^2 + C(1 + \lvert \nabla f \rvert^2)\, f\sin f\cos f\Bigr]\, d^3 x.
   ```
   Because $`F'_\alpha(D) > 0`$ and $`C(\rho) > 0`$ strictly inside the cylinder $`\rho < \lvert m/\omega \rvert`$, no nonzero localized profile with $`\lvert f \rvert < \pi/2`$ and support contained in $`\rho < \lvert m/\omega \rvert`$ can exist.

*Escape channels remaining open (sufficiency not established):* (i) crossing the equator ($`\lvert f \rvert \ge \pi/2`$), (ii) extending a tail outside $`\rho = \lvert m/\omega \rvert`$, (iii) introducing additional phase structure beyond $`m\varphi + \omega t`$, or (iv) time-dependent pattern rearrangement. This obstruction does not exclude rings on a non-flat or non-static background.

---

## 7. Topological Invariants, Symmetry Rules, and Symbol Disambiguation

### 7.1 Target Isometries, Time Reversal, and the 16 Signed-Isometry Combinations

Under a joint target orthogonal transformation $`O \in O(3)`$, full Cauchy data transform together as $`(N, \Pi) \mapsto (O N, O \Pi)`$, so the Noether density triple transforms as a pseudovector:

```math
N' \times \Pi' = \det(O)\, O(N \times \Pi).
```

If $`O^{\mathsf{T}} e_3 = \eta_3 e_3`$ with $`\eta_3 \in \{-1, +1\}`$, time is not reversed, and controls are preserved, then

```math
Q'_3 = \det(O)\,\eta_3\, Q_3.
```

Under time reversal, $`\Pi \mapsto -\Pi`$ (the admissibility of a non-static background must be checked separately). For a contour carrying nonzero measured amplitude, the winding number $`w`$ transforms as

```math
w' = \sigma \tau w,
```

where $`\sigma \in \{-1, +1\}`$ is the orientation sign of the transverse cross-section and $`\tau \in \{-1, +1\}`$ records phase preservation ($`+1`$) or conjugation ($`-1`$) up to a zero-winding factor. Rotating a measurement frame with its own nonzero winding shifts $`w`$ by an integer.

Enumerating all $`2^4 = 16`$ sign tuples $`(\sigma, \tau, \det O, \eta_3) \in \{-1, +1\}^4`$, exactly **4 of 16** combinations yield simultaneous sign reversal $`w'/w = -1`$ and $`Q'_3/Q_3 = -1`$ (permitting an opposite-winding, opposite-charge mirrored pair). A formal algebraic sign rule never guarantees that the corresponding symmetry is dynamically realizable on a given background.

### 7.2 Topological Invariants and Reflection Parities

- **Section degree:** On a closed oriented 2D section $`\Sigma`$, $`c_\Sigma := \int_\Sigma F / (4\pi) \in \mathbb{Z}`$. On an open section, boundary conditions must be stated explicitly.
- **Hopf invariant $`H`$:** On one-point compactified $`S^3`$, or on the 3-torus $`T^3`$ when all three primary section fluxes vanish ($`c_1 = c_2 = c_3 = 0`$),
  ```math
  H := \int \frac{A \wedge dA}{(4\pi)^2}, \qquad dA = F.
  ```
- **Preimage homology and linking on $`T^3`$:** On $`T^3`$, the homology class of the **sum** of oriented components of a regular preimage $`N^{-1}(p)`$ is Poincaré dual to $`[F/(4\pi)]`$. Even when $`c_i = 0`$, individual loops need not bound surfaces; linking numbers must therefore be computed between the **full oriented cycles** of two distinct regular colours (and $`H = 1`$ globally does not require unit linking between every pair of individual components). When primary fluxes are nonzero on $`T^3`$, the secondary invariant is only defined *relative* to a basepoint modulo $`2\mathrm{gcd}(c_1, c_2, c_3)`$.
- **Parity under target vs spatial reflection:**
  - A **target reflection** ($`\det O = -1`$) reverses $`F \mapsto -F`$ (hence $`A \mapsto -A`$) and **preserves $`H`$ together with its sign** whenever integer $`H`$ is defined (since $`(-A) \wedge (-dA) = +A \wedge dA`$).
  - A **spatial reflection** reverses the orientation of the 3D integration manifold and therefore **reverses the sign** of $`H`$.
- **Framing, history, and periodic $`J`$:** Framing twist $`m`$ of a closed curve requires specifying a framing. Spacetime history invariants require specifying time periodicity and endpoint gluing. On periodic domains, reporting angular momentum $`J`$ requires stating whether the corresponding continuous spatial rotation symmetry exists. The orbit loop group, map homotopy class, and current-fibre label are distinct objects.

### 7.3 Canonical Symbol Disambiguation Table

| Symbol | Edition 1.0 Canonical Meaning | Legacy / Conflicting Usage to Translate Explicitly |
|---|---|---|
| $`j_{e,i}, \mathbf{j}_i`$ | Spatial Noether current for axis $`e`$ (and full $`\mathbb{R}^3`$ triple) | Previously used in some notes for the 2D oriented area density — write $`F_{xy}`$ in Edition 1.0. |
| $`U`$ | Transverse colour-fibre velocity $`(B \times E)/\lvert B \rvert^2`$ | Previously used in some notes for a conformality defect — rename explicitly on translation. |
| $`\eta_3`$ vs $`\eta`$ | $`\eta = \mathrm{diag}(-1, 1, 1, 1)`$ is the Minkowski metric; $`\eta_3 \in \{\pm 1\}`$ is the target-axis sign $`O^{\mathsf{T}} e_3 = \eta_3 e_3`$ | Earlier notes occasionally wrote $`\eta`$ for $`\eta_3`$. |
| $`F`$ vs $`\omega`$ | $`F = N^*\Omega_{S^2}`$ is the pullback area 2-form; $`\omega`$ is temporal angular frequency | Earlier notes occasionally denoted $`F`$ by $`\omega`$. |

---

## 8. Eight Canonical Reference Pattern Cards

Ranks in the master comparison table refer to the regular region of each benchmark configuration. In the Gram rank column, the first integer is $`a = \mathrm{rank}(K_N)`$ on the slice and the second is $`b = \mathrm{rank}(K_{N,\Pi})`$ after adjoining $`\Pi`$. The symbol `—` indicates no distinguished carrier locus or insufficient smooth-map specification.

| Card | $`d / l`$ | Spatial / Full Rank | Gram Rank $`K_N / K_{N,\Pi}`$ | Colour Fibres |
|---|---:|---:|---:|---|
| [1. Homogeneous Rotor](#81-card-1--homogeneous-rotor) | 3 / — | 0 / 1 | 1 / 2 | none |
| [2. Small-Circle Wave](#82-card-2--small-circle-wave) | 3 / 2 | 1 / 1 | 3 / 3 | none |
| [3. Periodic Planar Profile](#83-card-3--periodic-planar-profile) | 2 / 0 | 2 / 2 | 3 / 3 | points |
| [4. Periodic Extension of Planar Profile](#84-card-4--periodic-extension-of-planar-profile) | 3 / 1 | 2 / 2 | 3 / 3 | circles |
| [5. Null Colour Transport](#85-card-5--null-colour-transport) | 3 / 1 | 2 / 2 | 3 / 3 | lines |
| [6. Slice Ring Configuration](#86-card-6--slice-ring-configuration) | 3 / 1 | 2 / 2 | 3 / 3 | circles |
| [7. Equatorial Double-Cover Gluing](#87-card-7--equatorial-double-cover-gluing) | 3 / 1 | 2 / 2 | 3 / 3 | circles |
| [8. Coarse-Face Phase Probe](#88-card-8--coarse-face-phase-probe) | 3 / — | — / — | — / — | undefined |

### 8.1 Card 1 — Homogeneous Rotor

- **Map:** $`N = (\cos a t, \sin a t, 0)`$, $`a \neq 0`$, $`\lvert a \rvert < 1`$, on $`d = 3`$.
- **Diagnostic lesson:** Spatially constant colour across the slice ($`r = 0, a = 1`$) with no distinguished locus ($`l = \mathrm{null}`$) and no regular colour fibres. Time evolution lifts full rank to $`u = 1`$ and Cauchy Gram rank to $`b = 2`$, demonstrating that nonzero Noether charge $`q_3`$ can exist with $`B = 0`$.

### 8.2 Card 2 — Small-Circle Wave

- **Map:** $`N = (r\cos\xi, r\sin\xi, h)`$, $`\xi = t - z`$, $`0 < \lvert h \rvert < 1`$, $`r^2 = 1 - h^2`$, on $`d = 3`$.
- **Diagnostic lesson:** Two-dimensional propagating front ($`l = 2`$). Locally both spatial and spacetime differential ranks equal $`1`$ (no regular colour fibres), yet the global image spans all of $`\mathbb{R}^3`$ ($`a = b = 3`$). Three linearly independent target values do not imply three independent derivatives.

### 8.3 Card 3 — Periodic Planar Profile

- **Map:** $`f = f(x)`$, $`\phi = 0.6 t - z`$ from Section 6.3 restricted to the 2D spatial plane $`(x, z)`$ ($`d = 2`$).
- **Diagnostic lesson:** Away from target poles, $`r = u = 2`$ and $`a = b = 3`$; regular preimages on a 2D slice are isolated points ($`l = 0`$).

### 8.4 Card 4 — Periodic Extension of Planar Profile

- **Map:** The same $`N(t, x, z)`$ extended trivially into $`d = 3`$ with periodic $`y`$.
- **Diagnostic lesson:** On the regular domain $`\sin f \neq 0`$, regular preimages become closed circles ($`l = 1`$) running along $`y`$, the $`e_3`$ Noether current runs along $`z`$, the transverse colour speed is subluminal ($`U_z = 0.6`$), and the relative current $`j_{3,z} - U_z q_3`$ is strictly positive (at poles $`\sin f = 0`$, $`A = 0`$, $`U`$ is undefined, and the continued relative current vanishes; Section 6.3).

### 8.5 Card 5 — Null Colour Transport

- **Map:** $`f = x`$, $`\phi = t - z`$, with open $`y \in \mathbb{R}`$ ($`d = 3`$).
- **Diagnostic lesson:** Exact PDE solution for every $`\alpha \ge 0`$ (Section 6.3, $`\omega = k = 1`$). Away from poles, regular preimages are open straight lines ($`l = 1`$) along $`y`$, and $`j_3 = q_3 U`$ with $`U = \hat{z}`$ ($`\lvert U \rvert = 1`$) realizes the sharp luminal boundary of Theorems 4.1 and 6.1.

### 8.6 Card 6 — Slice Ring Configuration

- **Map:** Two-winding toroidal slice Cauchy data ($`h < 1`$, $`m \neq 0`$) at preparation time on $`d = 3`$.
- **Diagnostic lesson:** Regular colours in the bulk form closed circles ($`l = 1`$) wrapping the poloidal cross-section while energy flux circulates azimuthally, with $`H = 0`$. Slice geometry alone does not establish dynamical stability (compare Theorem 6.3).

### 8.7 Card 7 — Equatorial Double-Cover Gluing

- **Map:** Double-cover configuration with transverse section degree $`2`$ and periodic identification along $`z`$ ($`d = 3`$).
- **Diagnostic lesson:** Regular colours form closed circles ($`l = 1`$). Sheet permutation across the period is meaningful only under verified regular continuation with an explicit gluing map. Energy/cost comparisons at fixed conserved budgets do not by themselves identify opposite charges $`\pm Q`$.

### 8.8 Card 8 — Coarse-Face Phase Probe

- **Map:** Discrete probe traversing north pole, equatorial arc, and return sampled on the faces of a coarse cube ($`d = 3`$).
- **Diagnostic lesson:** Sparse discrete samples without an explicit smooth interpolation rule cannot determine differential ranks ($`r, u`$), Gram ranks ($`a, b`$), carrier dimension $`l`$, or colour fibres (all recorded as `null` / `undefined`). Principal-branch angle wrapping yields a spurious $`+1`$ charge on the coarse boundary even when all $`27`$ refined subcubes evaluate to $`0`$.

---

## 9. Scope, Epistemic Boundaries, and Open Ledger

| Tier | Item | Status & Exact Boundary |
|---|---|---|
| **Tier I (Exact Theorems)** | Theorem 1.1 ($`M > 0`$ & ambient–tangent equivalence); Theorem 3.1 (rank hierarchy); Theorems 4.1 & 4.2 (colour-fibre transport & tube-side relative flux); Theorem 5.1 (Universal Colour-Sheet Causality on $`\ker dN`$); Theorems 6.1–6.3 (open-domain null-ray theorem, current-to-colour reconstruction, exact travelling profiles, axisymmetric reciprocity & cylinder integral obstruction). | Proven unconditionally for smooth solutions / jets of unmodified $`\mathcal{L}_\alpha`$ with $`D > 0`$, $`\alpha \ge 0`$, under the explicitly stated regularity hypotheses. |
| **Tier II (Machine Benchmarks)** | 192 deterministic jets across $`\alpha \in \{0, 0.003095, 0.5\}`$ (max residual `1.78e-15`); explicit sign-check & $`B = 0`$ helical slices; 16 signed-isometry rules (4/16 opposite-pair allowed); 16 travelling-wave Gauss–Legendre quadratures (`n = 16, 32`, agreement $`< 10^{-8}`$); 8 canonical card consistency checks. | Independently recomputed from scratch by pure-stdlib `verify_s2_pattern_language.py` under `python3 -B -O` (`0` `ast.Assert`) with `--self-test-tamper`. |
| **Tier III (Explicit Non-Claims & Open)** | (1) Physical particle or gauge-field identifications of "colour" or Noether charge $`q_e`$. (2) Existence or dynamical stability of localized 3D toroidal rings escaping the cylinder obstruction (Theorem 6.3). (3) Whether a physical wavepacket or bicharacteristic signal is dynamically excited along a colour sheet (Theorem 5.1 proves metric coincidence on $`\ker dN`$ only). (4) Global regularity continuation across critical values where $`B = 0`$. | **OPEN / OUT OF SCOPE** for Edition 1.0. Must be established by independent dynamical PDE proofs. |
