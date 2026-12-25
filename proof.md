# PC-3876 — Partial Result: Exact Bifurcation, Non-Equilibrium Quasipotential, (A, w) Dynamical Delay, and Repaired Solver Audit for an Illustrative Dipole–Quadrupole Toy SDE

**Problem:** `PC-3876` (`PC-003876`) — *Earth’s dipole response to rapid freezing after inner-core nucleation* (*Nature Reviews Earth & Environment* 2025; *Nature Communications* 2025).

**Scope notice (honest partial result, revision 1):** This work audits and analyzes the bundled **illustrative** 2-mode dipole–quadrupole toy Langevin SDE (`dynamo()` in `submission/solve_original.cpp`, `pc == 3876`) across all 4,096 archived trajectories, repairs concrete numerical and sampling bugs in `submission/solve_repaired.cpp`, derives exact analytical criteria governing dipole strengthening vs. collapse/trapping **within this toy model**, demonstrates that its takeover boundary depends jointly on `(A, w)` rather than on `w` alone, and notes published Earth-core latent-heat budget numbers purely as decoupled physical context. The coefficients (`0.4`, `0.6`, `1.4`), initial condition `(1, 0.12, 0)`, pulse center `t_p = 6`, and sampled parameter ranges are **illustrative choices**, not derived from dynamo theory, simulations, or Earth’s core. Accordingly, **`u_d = 20/11`, `q_h = 5/7`, `q_c = 5/3`, `q ≤ 0.4`, and `Γ(A, w)` are NOT criteria for Earth’s dipole.** This work does **not** perform a 3D rotating-MHD spherical-shell dynamo simulation; the core open problem `PC-3876` remains **open**.

> **Revision-1 Withdrawal & Scope Correction:** In response to review (`pc-intake:revision-1`), this revision:
> 1. **Withdraws in full** the previous Earth-regime claims in old §6.2 and issue item 5 — namely (a) that a century-long freezing burst sits on the transition between `w = 0.3` and `w = 0.9`, and (b) that it cannot collapse the dipole when time is measured in ohmic units (`w_ohm ∈ [0.0014, 0.0041] ≪ 1`). Both claims suffered from using two inconsistent identifications of the toy model’s single dimensionless time unit, lacked any mapping from physical buoyancy power (`TW`) to dimensionless pulse amplitude `A`, and ignored that the toy model’s collapse boundary depends jointly on `(A, w)` (see §4.2 and §6.2).
> 2. **States explicitly** that `0.4`, `0.6`, `1.4`, `t_p = 6`, `(d_0, m_0, u_0) = (1, 0.12, 0)`, and the sampled ranges (`A ∈ [0.1, 7.1]`, `q ∈ [0.35, 2.15]`, `σ ∈ [0.005, 0.065]`, `w ∈ {0.1, 0.3, 0.9, 2.7}`) are uncalibrated illustrative toy-model choices, restricting the title, summary, and all thresholds (`20/11`, `5/7`, `5/3`, `q ≤ 0.4`) strictly to the toy model.
> 3. **Removes** the previous unverified `Ro_ℓ ∝ p_b^{0.48}` / `p_b^{0.41}` `p_crit / p_0` inversion from §6.1 (retaining only the elementary latent-heat and conduction energy budget as decoupled background context) and adds reproducible C++17 data for the `(A, w)` takeover sweep, small-`w` impulsive asymptotic `Γ_imp(J)`, per-call `std::normal_distribution` replay, and `t = 500` slow-relaxation check.

**Wrapper lineage disclosure:** `submission/solve_original.cpp` (`SHA-256: 1f11d2209e99e9c015407e8d56ea84a0d8c587a582d12235e26563a666be0be0`, `6,373` B) is the shared `fam17` multi-problem wrapper (`MD5: 728136f768250eea38c4b24371fd9538`) also used in `PC-1252` (`climate()`), `PC-1263` (`innercore()`, accepted partial result `#6156`), and `PC-5126` (`clouds()`). Line 149 dispatches `pc == 3876` **exclusively** to `dynamo(idx)` (lines 105–121), not to `innercore(idx)` (line 148).

---

## 1. Illustrative Toy-Model Equations (`dynamo()`, `pc == 3876`)

For each replica `i ∈ {0,…,1023}` on shard `sh ∈ {0,1,2,3}`, `seed = 3876·10⁹ + sh·10⁶ + i` draws `w = 0.1·3^{sh} ∈ {0.1, 0.3, 0.9, 2.7}`, `A ∈ [0.1, 7.1]`, `q ∈ [0.35, 2.15]`, and `σ ∈ [0.005, 0.065]`, and integrates paired control (`mode = 0`, `p(t) ≡ 0`) and pulse (`mode = 1`, `p(t) = A exp[−(t − 6)² / (2 w²)]`) Langevin SDEs with identical initial condition `(d, m, u) = (1, 0.12, 0)` and matched RNG stream:

$$\dot{u} = p(t) - u,$$
$$dd = \bigl(1 + 0.4\,u - d^2 - q\,m^2\bigr)d\,dt + \sigma\,dW_d,$$
$$dm = \bigl(0.6 + u - m^2 - 1.4\,d^2\bigr)m\,dt + \sigma\,dW_m.$$

**Parameter status (illustrative only):** All numerical constants (`0.4`, `0.6`, `1.4`, linear growth rate `1`, lag decay rate `1`, `t_p = 6`, `(d_0, m_0, u_0) = (1, 0.12, 0)`) and sampled ranges (`A ∈ [0.1, 7.1]`, `q ∈ [0.35, 2.15]`, `σ ∈ [0.005, 0.065]`, `w ∈ {0.1, 0.3, 0.9, 2.7}`) are **hard-coded illustrative choices** in `submission/solve_original.cpp`. They are **not** derived from rotating-MHD dynamo theory, 3D spherical-shell simulations, or Earth’s core properties. The model’s qualitative motif of two competing dipole/quadrupole modes is loosely inspired by low-dimensional symmetry-mode models of geomagnetic reversals (e.g., Pétrélis et al., 2009, *Phys. Rev. Lett.* **102**, 144503, which uses a distinct complex amplitude equation with a saddle-node bifurcation — not this real Lotka–Volterra cubic or these numerical coefficients). Because `u`, `d`, and `m` all carry `O(1)` relaxation rates (at `u = 0`: `u` decays at rate `1`, linear `d` perturbations around `±1` decay at rate `2`, and linear `m` perturbations decay at rate `0.8`), the model has a **single** dimensionless time unit and cannot simultaneously represent Earth’s separated convective and ohmic timescales.

---

## 2. Theorem 1 — Exact Phase Portrait & Codimension-2 Partition of the Toy Model

*(Note: The static equilibria of two coupled cubic Landau–Lotka–Volterra modes are classical; we record them in exact closed form strictly for this illustrative toy model’s coefficients `(0.4, 0.6, 1.4)` because they partition all 4,096 archived trajectories. They are **not** stability criteria for Earth’s geodynamo.)*

At frozen forcing `u ≥ 0` and `σ = 0`, the deterministic drift admits four equilibrium families:

1. **Origin** `(0, 0)`: always unstable (eigenvalues `1 + 0.4u > 0`, `0.6 + u > 0`).
2. **Pure `d`-mode** `(±√(1 + 0.4u), 0)`: longitudinal eigenvalue `−2(1 + 0.4u) < 0`, transverse `m`-eigenvalue `0.6 + u − 1.4(1 + 0.4u) = 0.44u − 0.8`. Hence the pure `d`-mode is strengthened (`d* = √(1 + 0.4u) > 1`) and linearly stable iff
   $$u < u_d = \frac{20}{11} \approx 1.8181818182.$$
3. **Pure `m`-mode** `(0, ±√(0.6 + u))`: longitudinal eigenvalue `−2(0.6 + u) < 0`, transverse `d`-eigenvalue `(1 − 0.6q) + (0.4 − q)u`.
   - For `q ≤ 0.4`, the pure `m`-mode is a **saddle for all `u ≥ 0`**.
   - For `0.4 < q < 5/3`, it stabilizes above
     $$u_q(q) = \frac{1 - 0.6q}{q - 0.4}.$$
   - For `q ≥ q_c = 5/3 ≈ 1.6666666667`, it is **locally asymptotically stable even at `u = 0`**, enabling permanent post-pulse `m`-mode trapping.
4. **Mixed mode** `(±d*, ±m*)` (when both right-hand sides are positive), with determinant `Δ = 1 − 1.4q`:
   $$d^{*2}(u) = \frac{1 - 0.6q + (0.4 - q)u}{1 - 1.4q}, \qquad m^{*2}(u) = \frac{0.44u - 0.8}{1 - 1.4q}.$$

The curves `u_q(q)` and `u_d` intersect at the **codimension-2 organizing center** `(q_h, u_d) = (5/7, 20/11) ≈ (0.7142857, 1.8181818)`, partitioning `q` into four exact toy-model dynamical regimes:

| Regime | Condition | Deterministic fate as `u` rises past `u_d = 20/11` | Post-pulse fate (`u → 0`) |
|---|---|---|---|
| **I. Collapse-immune mixed mode** | `q ≤ 0.4` | `d*` strengthens monotonically (`d* ~ √u`); `|m*| > |d*|` for `u > (1.8−0.6q)/(q+0.04)`, but `(0, ±m*)` never stabilizes | Always recovers to `±1`; reversals exponentially suppressed |
| **II. Supercritical reversible collapse** | `0.4 < q < 5/7` | Stable mixed mode for `20/11 < u < u_q(q)`; full collapse (`d* → 0`) only for `u ≥ u_q(q)` | Always recovers to `±1`; reversal possible only if `u_max > u_q(q)` |
| **III. Subcritical hysteresis + transient trap** | `5/7 < q < 5/3` | Bistable window `u_q(q) < u < 20/11` separated by mixed-mode saddle; crossing `u_d` triggers catastrophic collapse | `(0, ±√0.6)` becomes a saddle with recovery rate `λ_d = 1 − 0.6q` (critical slowing down as `q → (5/3)⁻`), relaxing to `±1` (`~50/50`) |
| **IV. Permanent `m`-mode trapping** | `q ≥ 5/3` | Bistable for all `u ∈ [0, 20/11)`; catastrophic collapse past `u_d` | Permanently trapped near `(0, ±√0.6)` (unless noise kicks across the shallow saddle near `q ≈ 5/3`) |

**Verification across all 4,096 archived trajectories (and extended sweep):**
- **Collapse immunity (`q ≤ 0.4`):** `sh = 3` contains `31` replicas with `q ≤ 0.4`: `11/31` enter `|m| > |d|`, yet **`0/31` reverse** (`min d = 0.9159`). Repaired `t_end = 150` yields `0/130` reversals across all shards; the high-`A` sweep (§4.2) likewise yields `0/12` reversals at every single `(w, A)` point tested, including `A = 50` (`w = 0.3`), `A = 100` (`w = 0.1`), and `A = 10,000` (`w = 0.002`).
- **Supercritical reversal criterion (`0.4 < q < 5/7`):** Every single supercritical reversal in the archive (`6/6` in `sh = 3`, `0/211` in `sh = 2`) strictly satisfies `q > 0.4` and `u_max > u_q(q)`.
- **Codimension-2 separation in `sh = 2` (`w = 0.9, A ≤ 7.1`):** `q < 5/7`: **`0/211` `m`-mode takeovers, `0/211` reversals**; `q ≥ 5/7`: **`60/813` takeovers, `35/813` reversals** (subcritical saddle lowering enables collapse at smaller pulse integrals).
- **Permanent trapping at `q_c = 5/3` (`t_end = 150`):** In `sh = 2` repaired (`t_end = 150`), all `19/19` trapped `m`-mode endpoints satisfy `q ≥ 5/3` (`0` with `q < 5/3`). In `sh = 3` repaired, `97/98` satisfy `q ≥ 5/3`; the single remaining `q < 5/3` trajectory (`i = 806`, `seed = 3876003000806`, `q = 1.628200`, `λ_d = 1 − 0.6q = 0.023080`, `A = 6.2075`, `σ = 0.00987`) sits at `(d, m) = (0.1415, 0.7528)` at `t = 150` (`class = 2`) and relaxes cleanly to `(0.9950, 0.0183)` (`class = 0`) by `t = 500`. The `25` (`sh = 3` repaired) / `28` (`orig_t150`) trajectories with `q ≥ 5/3` that finish at `−d` all lie in `q ∈ [5/3, 2.058]` with elevated noise `σ ≥ 0.0184`, escaping the shallow saddle barrier during decay.

---

## 3. Theorem 2 — Weighted Lyapunov Potential & Broken Detailed Balance (Toy Model)

Multiplying the `d`-drift by `1.4` and the `m`-drift by `q > 0` yields the exact gradient flow `1.4 f_d = −∂_d V`, `q f_m = −∂_m V` with polynomial potential

$$V(d, m; u) = -0.7(1 + 0.4u)d^2 + 0.35\,d^4 - 0.5q(0.6 + u)m^2 + 0.25q\,m^4 + 0.7q\,d^2 m^2.$$

Hence the frozen-`u` deterministic flow decreases `V` monotonically and has no limit cycles. However, the **drift curl** in physical `(d, m)` coordinates is

$$\frac{\partial f_d}{\partial m} - \frac{\partial f_m}{\partial d} = 2(1.4 - q)\,d\,m.$$

Under the isotropic additive noise `σ(dW_d, dW_m)`, exact detailed balance (equilibrium Gibbs density `ρ_eq ∝ exp[−2 V / (1.4 σ²)]`) holds **uniquely on the illustrative slice `q = 1.4`**; for all `q ≠ 1.4` the stationary stochastic process is genuinely non-equilibrium (nonzero probability current and Freidlin–Wentzell quasipotential).

At `q = 1.4` and `u = 0`, `U = V/1.4` gives `U(±1, 0) = −0.25` and saddle height `U(0, ±√0.6) = −0.09`, so the exact barrier separating `+1` from `−1` is `ΔU = 0.16` (lower than the origin barrier `0.25`). Even at the largest sampled noise `σ = 0.065`, the Kramers exponent is `−2 ΔU / σ² = −75.74` (`exp(−75.74) ≈ 1.27 × 10⁻³³`). This explains why **`0/4,096` control trajectories reverse or reach `|m| > |d|`** in both the archived and repaired runs.

---

## 4. Theorem 3 — Exact Lag Filter, Joint `(A, w)` Dynamical Delay & Seed-Memory Bias

### 4.1 Exact `erf` solution and archived `A ≤ 7.1` box

The linear response filter `u̇ = p(t) − u` with `u(0) = 0` has the exact closed-form solution

$$u(t; A, w) = A w \sqrt{\frac{\pi}{2}}\,\exp\!\left(\frac{w^2}{2} - (t - t_p)\right)\left[\operatorname{erf}\!\left(\frac{t - t_p - w^2}{\sqrt{2}\,w}\right) - \operatorname{erf}\!\left(\frac{-t_p - w^2}{\sqrt{2}\,w}\right)\right], \quad t_p = 6.$$

Verified against the `dt = 0.002` forward Euler filter across all four archived widths (`max |err| ≤ 7.92 × 10⁻⁴`), this yields at the **archived sampling-box ceiling `A = 7.1`**:

| Shard | `w` | `u_max / A` | `t_peak` | `u_max(A=7.1)` | Supercritical duration (`u > u_d`, `A=7.1`) | `Γ(A=7.1, w)` | Pre-`t=0` truncation `Φ(−6/w)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.1` | `0.20104` | `6.180` | `1.42741` | `0.000` | `0.0000` | `0` |
| `1` | `0.3` | `0.44817` | `6.380` | `3.18201` | `1.184` | `0.4201` | `2.75 × 10⁻⁸⁹` |
| `2` | `0.9` | `0.75842` | `6.670` | `5.38477` | `3.410` | `3.0977` | `1.31 × 10⁻¹¹` |
| `3` | `2.7` | `0.94533` | `6.906` | `6.71186` | `9.192` | `11.4586` | **`1.31 × 10⁻²`** |

This explains three non-obvious features **of the archived `A ≤ 7.1` ensemble** (note: the `sh = 0` and `sh = 1` zeros are strictly conditioned on `A ≤ 7.1` — see §4.2):

1. **Impulsive peak attenuation (`sh = 0`, `w = 0.1`, `A ≤ 7.1`):** For `A ≤ 7.1`, `u_max ≤ 1.4274 < 20/11 = 1.8182`, so **`0/1,024`** archived trajectories cross the static instability threshold.
2. **Dynamical bifurcation delay (`sh = 1`, `w = 0.3`, `A ≤ 7.1`):** Although **`434/1,024` (42.4%)** trajectories truly cross `u_d = 20/11` (`414` visible after `k % 125` output subsampling, which misses `20` narrow peaks around `t_peak = 6.380`), **`0/1,024` reverse and `0/1,024` reach `|m| > |d|`**. Along the quasi-steady `d`-branch `d² ≈ 1 + 0.4u`, the finite-time `m`-mode amplification integral
   $$\Gamma(A, w) = \int_{0.44 u(t) > 0.8} \bigl(0.44\,u(t) - 0.8\bigr)\,dt$$
   reaches at most `0.4201` for `A ≤ 7.1` (amplitude gain `e^{0.42} ≈ 1.52×`), far short of the `~ln(d_pk / σ_eff) ≳ 3` e-foldings needed to grow from the OU noise floor `σ_eff = σ / √1.6` to overtake `d`.
3. **Pre-pulse seed-memory leak (`sh = 3`, `t_0 = 0`):** In the archive (`t_0 = 0`), `m_0 = +0.12` decays as `m_0 e^{−0.8 t}`. In `sh = 2`, instability begins near `t_on ≈ 5.15–5.59` (`m_seed ≈ 0.0014–0.0019 < σ_eff`), preserving exact `±m` symmetry (`+m = 30, −m = 30` subsampled and full-step). In `sh = 3`, the broad pulse starts early (`t_on ≈ 2.40–5.39`, median `2.92`), where `m_seed ≈ 0.012–0.018` beats the noise floor — creating a spurious **`+m = 423, −m = 99` (`81.0%` positive; `425/99` full-step)** symmetry breaking and inflating collapse/reversal rates.

### 4.2 Joint `(A, w)` Takeover Boundary and Small-`w` Impulsive Limit

Because `Γ(A, w)` grows monotonically with `A` at every fixed `w > 0`, **there is no `w`-only collapse boundary**. In the impulsive limit `w ≪ 1`, the Gaussian pulse carries total area `J = A w √(2π)`, producing `u(t) ≈ J exp[−(t − t_p)] H(t − t_p)` for `t − t_p ≫ w`, peak `u_max ≈ J`, supercritical duration `Δt ≈ ln(J / u_d)`, and closed-form amplification integral

$$\Gamma_{\mathrm{imp}}(J) = 0.44\,(J - u_d) - 0.8\,\ln\!\left(\frac{J}{u_d}\right) \qquad \left(J = A w \sqrt{2\pi} > u_d = \frac{20}{11}\right).$$

Thus, even at arbitrarily small `w`, a sufficiently large amplitude `A` (such that `J ≳ 10`) drives `Γ(A, w)` past threshold and triggers `m`-mode takeover.

We verify this directly in `submission/solve_repaired.cpp` (`data/repaired_stats.json`, field `aw_dependence_sweep`, `N = 400` runs per point, `t_0 = min(0, 6 − 6w) = 0`, `t_end = 30`, `q ~ U[0.35, 2.15]`, `σ ~ U[0.005, 0.065]`, `seed = 3876009000000 + i`, `dt = 0.002` for `w ∈ {0.1, 0.3}` and `dt = 0.0002` for `w = 0.002`):

| `w` | `A` | `u_max` | `dur` | `Γ(A, w)` | `Γ_imp(J)` | Takeover `dom / 400` | `rev / 400` | `end_neg` | `end_q` | `q ≤ 0.4` rev |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.3` | `7.1` | `3.182` | `1.184` | `0.420` | — | **`0/400`** | `0/400` | `0` | `0` | `0/12` |
| `0.3` | `10` | `4.482` | `1.632` | `1.048` | — | `0/400` | `0/400` | `0` | `0` | `0/12` |
| `0.3` | `15` | `6.723` | `2.135` | `2.320` | — | **`73/400`** | `44/400` | `4` | `34` | `0/12` |
| `0.3` | `20` | `8.963` | `2.482` | `3.707` | — | `214/400` | `140/400` | `18` | `96` | `0/12` |
| `0.3` | `30` | `13.445` | `2.962` | `6.643` | — | **`388/400`** | `269/400` | `58` | `136` | `0/12` |
| `0.3` | `50` | `22.409` | `3.555` | `12.797` | — | `400/400` | `331/400` | `89` | `147` | `0/12` |
| `0.1` | `7.1` | `1.427` | `0.000` | `0.000` | — | `0/400` | `0/400` | `0` | `0` | `0/12` |
| `0.1` | `15` | `3.016` | `0.725` | `0.207` | — | `0/400` | `0/400` | `0` | `0` | `0/12` |
| `0.1` | `30` | `6.031` | `1.490` | `1.268` | — | `5/400` | `3/400` | `0` | `3` | `0/12` |
| `0.1` | `50` | `10.052` | `2.038` | `3.042` | — | `138/400` | `84/400` | `9` | `61` | `0/12` |
| `0.1` | `100` | `20.104` | `2.772` | `7.975` | — | `395/400` | `290/400` | `68` | `138` | `0/12` |
| `0.002` | `7.1` | `0.035` | `0.000` | `0.000` | `0.000` | `0/400` | `0/400` | `0` | `0` | `0/12` |
| `0.002` | `500` | `2.489` | `0.320` | `0.045` | `0.046` | `0/400` | `0/400` | `0` | `0` | `0/12` |
| `0.002` | `1,000` | `4.978` | `1.015` | `0.593` | `0.594` | `0/400` | `0/400` | `0` | `0` | `0/12` |
| `0.002` | `2,000` | `9.956` | `1.709` | `2.243` | `2.246` | **`53/400`** | `29/400` | `4` | `23` | `0/12` |
| `0.002` | `5,000` | `24.889` | `2.627` | `8.127` | `8.130` | **`392/400`** | `293/400` | `70` | `139` | `0/12` |
| `0.002` | `10,000` | `49.779` | `3.320` | `18.601` | `18.605` | **`400/400`** | `344/400` | `93` | `142` | `0/12` |

At `w = 0.3`, our deterministic sweep reproduces the reviewer’s independent check (`0/400` at `A = 7.1`, `73/400` vs. `79/400` at `A = 15` — within 1 Monte Carlo standard error `≈ 8/400` — and `388/400` at `A = 30`). Across five orders of magnitude in `w` (`0.002` to `0.3`), `Γ(A, w)` collapses the takeover fraction onto a single transition band around `Γ ≈ 1.3–6.6` (e.g., `w = 0.002, A = 2,000` with `Γ = 2.243 → 53/400` vs. `w = 0.3, A = 15` with `Γ = 2.320 → 73/400`; `w = 0.1, A = 100` with `Γ = 7.975 → 395/400` vs. `w = 0.002, A = 5,000` with `Γ = 8.127 → 392/400`), and `Γ_imp(J)` matches exact `Γ(A, w)` at `w = 0.002` to `≤ 0.004`.

---

## 5. Complete Forensic Audit & Repaired Solver (`solve_repaired.cpp`)

**Archive integrity & bit-exact replay:** All 4 gzipped shards (`data/results_0..3.json.gz`, `10,375,627` B compressed / `31,937,586` B raw) match SHA-256 digests in `data/manifest.json` (`0` NaN/Inf, exact sequential seeds, exact `u ≡ 0` controls). Recompiling `submission/solve_original.cpp` with `g++ -O3 -march=native -std=c++17 -fopenmp` reproduces sample replicas (`i = 0, 1`) on all 4 shards with **`max_abs_diff = 0.000e+00`** (bit-exact JSON match).

**Eight concrete bugs/limitations identified in `solve_original.cpp`:**

1. **Pre-`t=0` Gaussian truncation & unrelaxed `m_0 = +0.12` bias (`sh = 3`):** Truncates `1.313%` of pulse area and leaks `m_0 = +0.12` into early onset (`+m/−m = 425/99` archived full-step vs. `229/265` repaired with `t_0 = min(0, 6 − 6w) = −10.2`, eliminating spurious `+m` dominance and reducing `rev` from `391` to `372` and `dom` from `513` to `494` in the reused-`nd` stream; `per_call_nd_replay` in `data/repaired_stats.json` independently verifies `405 → 370`, `524 → 492`, and `+m/−m = 425/99 → 242/250` with per-call `std::normal_distribution`).
2. **Premature cutoff `t_end = 30` (critical slowing down near `q_c = 5/3`):** Under-counts permanent reversals by `>2×` and leaves unstable `q < 5/3` trajectories falsely labeled as `m`-mode-trapped. Extending `t_end: 30 → 150` resolves `sh = 2` from `(+d=977, −d=4, quad=36, trans=7)` to `(+d=987, −d=18, quad=19, trans=0)` and `sh = 3` (`orig_full`) from `(+d=694, −d=87, quad=210, trans=33)` to `(+d=754, −d=166, quad=103, trans=1)`. Extending `i = 806` (`q = 1.628200`) to `t = 500` confirms full recovery `(0.1415, 0.7528) → (0.9950, 0.0183)`.
3. **Output subsampling (`k % 125 == 0`, `Δt_out = 0.25`):** Misses short reversals and peaks (`sh = 2`: `rev 35 vs. 36`; `sh = 3`: `rev 402 vs. 405`, `dom 522 vs. 524`).
4. **Default 6-digit `ostringstream` precision:** Unlike `arr()` (`setprecision(10)`) and `climate()` (`setprecision(9)`), `dynamo()` leaves default 6-digit formatting, masking the step-0 pulse increment `d_pulse − d_ctrl = dt·0.4·u₁ = 7.637 × 10⁻⁷` on seed `3876003000000`.
5. **Post-step timestamp shift:** `o << "[" << t << "," << d << "," << m << "," << u << "]"` prints **after** stepping `(u, d, m)`, so row `t = 0` holds the state at `t = 0.002` (e.g., `u = 0.000954563` for `sh = 3`, seed `3876003000000`).
6. **Fresh `std::normal_distribution` constructed every call:** Line 8 discards the cached second polar deviate on every Gaussian draw (harmless statistically, doubles uniform consumption, and explains the single-seed realization difference between reused `nd` in `solve_repaired.cpp` and per-call `nd` in `solve_original.cpp` — verified identically in `per_call_nd_replay`: `sh = 2: 36/60 (+m=30,−m=30)`, `sh = 3: 405/524 (+m=425,−m=99)`).
7. **`#define REPS 1024` shadows `#ifndef REPS 128`:** Makes `-DREPS=...` unusable.
8. **Missing physical realism & calibration:** Unjustified illustrative coefficients (`0.4, 0.6, 1.4`), single `O(1)` relaxation timescale instead of separated convective and ohmic times, no `p_phys → A` mapping, no `ℓ ≥ 3` multipoles, no Coriolis/MAC balance, no equatorial-symmetry-breaking mechanism, and broken detailed balance for `q ≠ 1.4`.

**Strong convergence audit (`solve_repaired.cpp`, 32 `A > 4` `sh = 3` trajectories, paired Brownian increments vs. stochastic Heun at `dt = 0.0005`):**

| Integrator | `RMS L₂(t = 30)` | `max L₂(t = 30)` | Terminal class diffs |
|---|---:|---:|---:|
| EM `dt = 0.0040` | `1.778 × 10⁻³` | `9.626 × 10⁻³` | `0/32` |
| EM `dt = 0.0020` (archived) | `1.308 × 10⁻³` | `7.262 × 10⁻³` | `0/32` |
| EM `dt = 0.0010` | `7.215 × 10⁻⁴` | `4.039 × 10⁻³` | `0/32` |
| EM `dt = 0.0005` | `2.530 × 10⁻⁴` | `1.378 × 10⁻³` | `0/32` |

Additive noise confers strong order `1.0`; `dt = 0.002` is numerically reliable for ensemble statistics (`orig_t30_em` vs. `orig_t30_heun` agrees to `0–1` classification out of `1,024`).

**Subcritical deep-collapse branching ratio (`q ∈ (5/7, 5/3)`, `min|d| < 0.2`, `t_end = 150`):**
- `orig_t150`: `+d = 129`, `−d = 133`, `quad = 1` → `P(d_∞ < 0 | deep collapse) = 0.5076` (two-sided exact binomial `p = 0.8530` vs. `0.5`).
- `repaired_t150`: `+d = 137`, `−d = 102`, `quad = 1` → `P(d_∞ < 0 | deep collapse) = 0.4268` (two-sided exact binomial `p = 0.0276` vs. `0.5`; finite-sample fluctuation or mild `+d`-side bias from the `min|d| < 0.2` selection threshold).

---

## 6. Decoupled Background Earth-Core Context & Withdrawn Mapping

### 6.1 Elementary latent-heat budget (standalone physical context, NOT mapped to toy model)

Wilson et al. (2025, *Nat. Rev. Earth Environ.*) summarize that a supercooled central region of radius `r₀ ∈ [250, 700] km` (Wilson et al., 2025, *Nat. Commun.* constrain carbon-alloy supercooling to `250–400 K`) could freeze in *"perhaps only a century"* (`τ_f ≈ 100 yr`). Using illustrative constant core properties `ρ_IC = 13,000 kg m⁻³`, `L_H = 750 kJ kg⁻¹`, `k = 70 W m⁻¹ K⁻¹`, `c_p = 750 J kg⁻¹ K⁻¹`, and reference outer-core electrical conductivity `σ_e ∈ [0.5, 1.5] MS m⁻¹` (`τ_η = R_CMB² / (π² η) ∈ [24.4, 73.3] kyr`, `R_CMB = 3,480 km`):

| `r₀` (km) | `V₀ / V_IC,now` | `E_L` (J) | Unbuffered `Q_L(100 yr)` (TW) | `Q_L / 15 TW` | `τ_diff = r₀²/(π²κ)` (Myr) | Buffered `E_L / τ_diff` (TW) |
|---:|---:|---:|---:|---:|---:|---:|
| `250` | `0.0086` | `6.38 × 10²⁶` | `2.02 × 10⁵` | `1.35 × 10⁴` | `28.0` | `0.72` |
| `400` | `0.0352` | `2.61 × 10²⁷` | `8.28 × 10⁵` | `5.52 × 10⁴` | `71.6` | `1.16` |
| `500` | `0.0687` | `5.11 × 10²⁷` | `1.62 × 10⁶` | `1.08 × 10⁵` | `111.8` | `1.45` |
| `700` | `0.1884` | `1.40 × 10²⁸` | `4.44 × 10⁶` | `2.96 × 10⁵` | `219.1` | `2.03` |

Compared against present-day CMB heat loss (`~5–15 TW`, Lay et al., 2008), an unbuffered 100-yr latent-heat release is `1.35 × 10⁴–2.96 × 10⁵×` secular CMB heat loss, whereas solid-state diffusive buffering over `τ_diff ≈ 28.0–219.1 Myr` yields `0.72–2.03 TW` (comparable in order of magnitude to secular core power and to the `~26–35 Myr` Ediacaran–early Cambrian recovery window from Bono et al., 2019 to Zhou et al., 2022). *(Revision-1 note: the previous unverified power-law inversion of Christensen & Aubert 2006 / Aubert et al. 2009 into `p_crit / p_0` ratios has been removed pending direct primary-PDF verification of the `Ro_ℓ` vs. global `Ro` exponent.)* **These physical quantities are NOT mapped to `A`, `w`, `q`, `u_d`, `q_h`, or `q_c` in the toy model of §§1–5.**

### 6.2 Withdrawn Earth timescale-separation verdict (revision 1)

The previous version of §6.2 claimed that:
- *(Withdrawn)* a 100-yr burst has `w_ohm = τ_f / τ_η ∈ [0.0014, 0.0041] ≪ 1`, placing it in the `sh = 0` impulsive-attenuation regime where ohmic diffusion cannot collapse the dipole; and
- *(Withdrawn)* measuring time by `τ_conv ∈ [100, 300] yr` gives `w = τ_f / τ_conv ∈ [0.33, 1.00]`, placing a century-long burst on the dynamical delay transition between `sh = 1` (`w = 0.3`) and `sh = 2` (`w = 0.9`).

**Both claims are withdrawn in full** for three concrete mathematical reasons:
1. **Inconsistent time unit:** The toy model in §1 contains only a single dimensionless time unit (all three linear decay rates are `O(1)`: `1`, `2`, `0.8`). One cannot simultaneously equate that single unit to `τ_η ∈ [24.4, 73.3] kyr` and to `τ_conv ∈ [100, 300] yr`.
2. **Missing buoyancy-to-`A` mapping:** No relation between outer-core buoyancy power (`TW` or `Q_L / 15 TW ~ 10⁴–3 × 10⁵`) and the dimensionless pulse amplitude `A` (which was capped at `7.1` in the archive) has been derived.
3. **Joint `(A, w)` boundary:** As §4.2 demonstrates, `w = 0.3` produces `388/400` takeovers at `A = 30`, and even `w = 0.002` produces `53/400` takeovers at `A = 2,000` and `400/400` at `A = 10,000` (`Γ_imp = 18.605`). Therefore neither `w ∈ [0.33, 1.00]` nor `w_ohm ≪ 1` determines dipole survival without specifying `A`.

### 6.3 Open frontier (`PC-3876` remains open)

Closing `PC-3876` requires time-dependent 3D rotating-MHD spherical-shell dynamo simulations coupling a realistic supercooled freezing boundary condition (mushy-zone latent + compositional buoyancy release; Wilson et al., 2025; Huguet et al., 2018) to low-Ekman dipole–multipole scaling (Clarke et al., 2026; Tassin et al., 2021; Davies et al., 2022; Driscoll, 2016) with resolved `ℓ ≥ 3` multipoles.

---

## 7. Verified References

1. Wilson, A. J., Davies, C. J., Walker, A. M., Pozzo, M., Alfè, D., & Deuss, A. (2025). The formation and evolution of the Earth’s inner core. *Nature Reviews Earth & Environment*, **6**, 140–154. DOI: [10.1038/s43017-024-00639-6](https://doi.org/10.1038/s43017-024-00639-6) (PDF opened directly from UCL mirror).
2. Wilson, A. J., Davies, C. J., Walker, A. M., & Alfè, D. (2025). Constraining Earth’s core composition from inner core nucleation. *Nature Communications*, **16**, 7685. DOI: [10.1038/s41467-025-62841-4](https://doi.org/10.1038/s41467-025-62841-4).
3. Clarke, A. T., Davies, C. J., Mason, S. J., & Naskar, S. (2026). Accessing the dipole–multipole transition in rapidly rotating spherical shell dynamos. *Geophysical Journal International*, **246**, ggag092. DOI: [10.1093/gji/ggag092](https://doi.org/10.1093/gji/ggag092) / [arXiv:2505.06251](https://arxiv.org/abs/2505.06251).
4. Christensen, U. R., & Aubert, J. (2006). Scaling properties of convection-driven dynamos in rotating spherical shells and application to planetary magnetic fields. *Geophysical Journal International*, **166**, 97–114. DOI: [10.1111/j.1365-246X.2006.03009.x](https://doi.org/10.1111/j.1365-246X.2006.03009.x).
5. Aubert, J., Labrosse, S., & Poitou, C. (2009). Modelling the palaeo-evolution of the geodynamo. *Geophysical Journal International*, **179**, 1414–1428. DOI: [10.1111/j.1365-246X.2009.04361.x](https://doi.org/10.1111/j.1365-246X.2009.04361.x).
6. Pétrélis, F., Fauve, S., Dormy, E., & Valet, J.-P. (2009). Simple Mechanism for Reversals of Earth’s Magnetic Field. *Physical Review Letters*, **102**, 144503. DOI: [10.1103/PhysRevLett.102.144503](https://doi.org/10.1103/PhysRevLett.102.144503).
7. Lay, T., Hernlund, J., & Buffett, B. A. (2008). Core–mantle boundary heat flow. *Nature Geoscience*, **1**, 25–32. DOI: [10.1038/ngeo.2007.44](https://doi.org/10.1038/ngeo.2007.44).
8. Driscoll, P. E. (2016). Simulating 2 Ga of geodynamo history. *Geophysical Research Letters*, **43**, 5680–5687. DOI: [10.1002/2016GL068858](https://doi.org/10.1002/2016GL068858).
9. Huguet, L., Van Orman, J. A., Hauck, S. A., & Willard, M. A. (2018). Earth’s inner core nucleation paradox. *Earth and Planetary Science Letters*, **487**, 9–20. DOI: [10.1016/j.epsl.2018.01.018](https://doi.org/10.1016/j.epsl.2018.01.018).
10. Bono, R. K., Tarduno, J. A., Nimmo, F., & Cottrell, R. D. (2019). Young inner core inferred from Ediacaran ultra-low geomagnetic field intensity. *Nature Geoscience*, **12**, 143–147. DOI: [10.1038/s41561-018-0288-0](https://doi.org/10.1038/s41561-018-0288-0).
11. Tassin, T., Gastine, T., & Fournier, A. (2021). Geomagnetic semblance and dipolar–multipolar transition in top-heavy double-diffusive geodynamo models. *Geophysical Journal International*, **226**, 1897–1919. DOI: [10.1093/gji/ggab161](https://doi.org/10.1093/gji/ggab161).
12. Davies, C. J., Bono, R. K., Meduri, D. G., Aubert, J., Greenwood, S., & Biggin, A. J. (2022 [online 2021]). Dynamo constraints on the long-term evolution of Earth’s magnetic field strength. *Geophysical Journal International*, **228**, 316–336. DOI: [10.1093/gji/ggab342](https://doi.org/10.1093/gji/ggab342).
13. Zhou, T., Tarduno, J. A., Nimmo, F., Cottrell, R. D., Bono, R. K., et al. (2022). Early Cambrian renewal of the geodynamo and the origin of inner core structure. *Nature Communications*, **13**, 4161. DOI: [10.1038/s41467-022-31677-7](https://doi.org/10.1038/s41467-022-31677-7).
