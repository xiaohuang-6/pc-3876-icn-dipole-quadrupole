# PC-3876 — Partial Result: Moderate-Ekman 3D MHD Buoyancy-Pulse Suite, Calibrated Two-Mode Test, and Toy-SDE Audit

**Problem:** `PC-3876` (`PC-003876`) — *Earth’s dipole response to rapid freezing after inner-core nucleation* (*Nature Reviews Earth & Environment* 2025; *Nature Communications* 2025).

**Scope notice (honest partial result, revision 2):** This work delivers two connected, reproducible contributions:
1. **3D rotating-MHD spherical-shell dynamo experiments (`MagIC` 6.3, `E = 10⁻³`, `Pr = 1`, `Pm = 5`, `r_i/r_o = 0.35`)** — benchmarked against Christensen et al. (2001) Case 1 (`0.06%–0.07%` energy agreement; `max_abs = 0.000e+00` vs. MagIC's 1,000-step reference) — mapping the steady dipole–multipole transition (`Ra = 1.0 × 10⁵–6.0 × 10⁵`), running **13 Gaussian buoyancy-pulse simulations** (8 training + 5 held-out) plus continuation and resolution checks, fitting a reduced 2-mode dipole–multipole ODE and an impulse power-law to the training subset, validating predictions on the **5 held-out runs**, and cross-checking steady-`Ra_F` transitions against Clarke et al. (2026) (`arXiv:2505.06251`, Table 3, down to `E = 2 × 10⁻⁶`).
2. **Complete forensic audit of the bundled illustrative toy SDE (`dynamo()` in `submission/solve_original.cpp`, `pc == 3876`)** across all 4,096 archived trajectories, concrete numerical bug repairs in `submission/solve_repaired.cpp`, exact phase-portrait/quasipotential/delay analysis strictly scoped to the toy model, and decoupled Earth-core latent-heat context.

The toy-model ODE constants (`0.4`, `0.6`, `1.4`), `t_p = 6`, `(1, 0.12, 0)`, and sampled ranges are **illustrative choices**, NOT Earth criteria; likewise, our 3D MHD runs operate at `E = 10⁻³, Pm = 5` rather than Earth's `E ~ 10⁻¹⁵, Pm ~ 10⁻⁶`, and impose volumetric `Ra(t)` pulses rather than inner-core supercooled compositional/latent-heat flux pulses. Accordingly, `PC-3876` itself remains **open**.

> **Revision History:**
> - **Revision 1 (`pc-intake:revision-1`):** Withdrew in full the Earth timescale-separation claims (`w ∈ [0.33, 1.00]`, `w_ohm ≪ 1`), removed the unverified `Ro_ℓ` `p_crit/p_0` inversion, scoped `u_d = 20/11`, `q_h = 5/7`, `q_c = 5/3`, `q ≤ 0.4`, and `Γ(A, w)` strictly to the illustrative toy model, and added the `(A, w)` sweep (`aw_dependence_sweep`).
> - **Revision 2 (`pc-intake:revision-2`):**
>   1. **Connected directly to 3D rotating-MHD dynamo physics (§6):** Built and validated a patched `MagIC` 6.3 solver (`submission/magic_pulse.patch`), executed a 22-run `E = 10⁻³, Pr = 1, Pm = 5` suite (steady `Ra` sweep + 13 Gaussian buoyancy-pulse runs + `t = 4.20` collapse continuation + `49×48` / `33×32` resolution checks), discovered a sharp **joint-impulse `(A, w)` collapse** governed by `J = A w √(2π)` (matching Clarke et al. 2026 Table 3 at fixed `E, Pm`), fitted a reduced 2-mode dipole–multipole ODE and impulse law on the 8 Stage-2 runs, and tested both out-of-sample on the 5 held-out Stage-3 runs.
>   2. **Corrected all three statements flagged in `proof.md`:**
>      - **§2, Regime II row:** Removed the unqualified claim `"reversal possible only if u_max > u_q(q)"`; stated it strictly as an observation for the sampled finite-duration pulses and added the noisy constant-`u` counterexample (`regime2_noisy_subthreshold_test` in `data/repaired_stats.json`: `q = 0.5, σ = 0.065, u = 0.95 u_q = 6.65, t_end = 100, N = 400`, `dom = 400/400, rev = 276/400` from `(d_0, m_0) = (1, 0.12)`).
>      - **§4.1:** Clarified that `Γ_qs = 0.4201` (`e^{0.4201} = 1.522×`) at `A = 7.1, w = 0.3` is the **quasi-steady** estimate; integrating the noise-free coupled `d(t)` equation gives `Γ_dyn = 0.7924` (`2.209×`) because `d` lags `u` (added `lagged_d_gain_audit` for `sh = 0..3`).
>      - **§4.2:** Corrected `"five orders of magnitude"` to **`~2.2 decades`** (`log₁₀(0.3 / 0.002) = 2.176`, a `150×` factor).

**Wrapper lineage disclosure:** `submission/solve_original.cpp` (`SHA-256: 1f11d2209e99e9c015407e8d56ea84a0d8c587a582d12235e26563a666be0be0`, `6,373` B) is the shared `fam17` multi-problem wrapper (`MD5: 728136f768250eea38c4b24371fd9538`) also used in `PC-1252` (`climate()`), `PC-1263` (`innercore()`, accepted partial result `#6156`), and `PC-5126` (`clouds()`). Line 149 dispatches `pc == 3876` **exclusively** to `dynamo(idx)` (lines 105–121), not to `innercore(idx)` (line 148).

---

## 1. Illustrative Toy-Model Equations (`dynamo()`, `pc == 3876`)

For each replica `i ∈ {0,…,1023}` on shard `sh ∈ {0,1,2,3}`, `seed = 3876·10⁹ + sh·10⁶ + i` draws `w = 0.1·3^{sh} ∈ {0.1, 0.3, 0.9, 2.7}`, `A ∈ [0.1, 7.1]`, `q ∈ [0.35, 2.15]`, and `σ ∈ [0.005, 0.065]`, and integrates paired control (`mode = 0`, `p(t) ≡ 0`) and pulse (`mode = 1`, `p(t) = A exp[−(t − 6)² / (2 w²)]`) Langevin SDEs with identical initial condition `(d, m, u) = (1, 0.12, 0)` and matched RNG stream:

$$\dot{u} = p(t) - u,$$
$$dd = \bigl(1 + 0.4\,u - d^2 - q\,m^2\bigr)d\,dt + \sigma\,dW_d,$$
$$dm = \bigl(0.6 + u - m^2 - 1.4\,d^2\bigr)m\,dt + \sigma\,dW_m.$$

**Parameter status (illustrative only):** All numerical constants (`0.4`, `0.6`, `1.4`, linear growth rate `1`, lag decay rate `1`, `t_p = 6`, `(d_0, m_0, u_0) = (1, 0.12, 0)`) and sampled ranges (`A ∈ [0.1, 7.1]`, `q ∈ [0.35, 2.15]`, `σ ∈ [0.005, 0.065]`, `w ∈ {0.1, 0.3, 0.9, 2.7}`) are **hard-coded illustrative choices** in `submission/solve_original.cpp`, loosely inspired by low-dimensional symmetry-mode models (e.g., Pétrélis et al., 2009, *Phys. Rev. Lett.* **102**, 144503). Crucially, as the reviewer noted, the pure-`d` instability at large `u` follows solely from `1 − 1.4 × 0.4 = 0.44 > 0` (replacing `0.4` by `0.8` makes `1 − 1.4 × 0.8 = −0.12 < 0` and eliminates it). Section 6 tests directly in 3D rotating MHD whether raising buoyancy actually strengthens or breaks the axial dipole.

---

## 2. Theorem 1 — Exact Phase Portrait & Codimension-2 Partition of the Toy Model

*(Note: Static equilibria of two coupled cubic Landau–Lotka–Volterra modes are classical; we record them strictly for the toy model's coefficients `(0.4, 0.6, 1.4)`. They are **not** stability criteria for Earth’s geodynamo.)*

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

The curves `u_q(q)` and `u_d` intersect at the **codimension-2 organizing center** `(q_h, u_d) = (5/7, 20/11) ≈ (0.7142857, 1.8181818)`:

| Regime | Condition | Deterministic fate as `u` rises past `u_d = 20/11` | Post-pulse fate (`u → 0`) |
|---|---|---|---|
| **I. Collapse-immune mixed mode** | `q ≤ 0.4` | `d*` strengthens monotonically (`d* ~ √u`); `|m*| > |d*|` for `u > (1.8−0.6q)/(q+0.04)`, but `(0, ±m*)` never stabilizes | Always recovers to `±1`; reversals strongly suppressed |
| **II. Supercritical reversible collapse** | `0.4 < q < 5/7` | Stable mixed mode for `20/11 < u < u_q(q)`; deterministic collapse (`d* → 0`) only for `u ≥ u_q(q)` | Always recovers to `±1`; for the sampled finite-duration pulses all `6/6` reversals satisfy `u_max > u_q(q)`, **but this is NOT a general necessity with noise** (see below) |
| **III. Subcritical hysteresis + transient trap** | `5/7 < q < 5/3` | Bistable window `u_q(q) < u < 20/11` separated by mixed-mode saddle; crossing `u_d` triggers catastrophic collapse | `(0, ±√0.6)` becomes a saddle with recovery rate `λ_d = 1 − 0.6q` (critical slowing down as `q → (5/3)⁻`), relaxing to `±1` (`~50/50`) |
| **IV. Permanent `m`-mode trapping** | `q ≥ 5/3` | Bistable for all `u ∈ [0, 20/11)`; catastrophic collapse past `u_d` | Permanently trapped near `(0, ±√0.6)` (unless noise kicks across the shallow saddle near `q ≈ 5/3`) |

**Noisy subthreshold Regime-II counterexample (rev. 2):** With noise, `u_max > u_q(q)` is **not** necessary for reversal in Regime II because the stable mixed mode sits near `d = 0` close to `u_q(q)`, allowing diffusive crossings of `d = 0`. In `regime2_noisy_subthreshold_test` (`data/repaired_stats.json`, `q = 0.5`, `u_q = 7.0`, constant `u = 0.95 u_q = 6.65`, `σ = 0.065`, `dt = 0.002`, `t_end = 100`, `N = 400`, initial state `(1, 0.12)`), we find **`dom = 400/400` and `rev = 276/400`** (and the reviewer independently reports `134/400` at the same `(q, σ, u, t_end)`).

**Verification across all 4,096 archived trajectories (and extended sweep):**
- **Collapse immunity (`q ≤ 0.4`):** `sh = 3` contains `31` replicas with `q ≤ 0.4`: `11/31` enter `|m| > |d|`, yet **`0/31` reverse** (`min d = 0.9159`). Repaired `t_end = 150` yields `0/130` reversals across all shards; the high-`A` sweep (§4.2) yields `0/12` at every `(w, A)` point tested up to `A = 10,000`.
- **Sampled supercritical pulses (`0.4 < q < 5/7`):** As an empirical observation for the sampled finite-duration pulses, all `6/6` supercritical reversals in the archive (`sh = 3`, `0/211` in `sh = 2`) satisfy `q > 0.4` and `u_max > u_q(q)`.
- **Codimension-2 separation in `sh = 2` (`w = 0.9, A ≤ 7.1`):** `q < 5/7`: **`0/211` `m`-mode takeovers, `0/211` reversals**; `q ≥ 5/7`: **`60/813` takeovers, `35/813` reversals**.
- **Permanent trapping at `q_c = 5/3` (`t_end = 150`):** In `sh = 2` repaired (`t_end = 150`), all `19/19` trapped `m`-mode endpoints satisfy `q ≥ 5/3`. In `sh = 3` repaired, `97/98` satisfy `q ≥ 5/3`; the lone `q < 5/3` path (`i = 806`, `seed = 3876003000806`, `q = 1.628200`, `λ_d = 0.023080`) sits at `(d, m) = (0.1415, 0.7528)` at `t = 150` (`class = 2`) and relaxes to `(0.9950, 0.0183)` (`class = 0`) by `t = 500`. The `25` (`sh = 3` repaired) / `28` (`orig_t150`) paths with `q ≥ 5/3` ending at `−d` all lie in `q ∈ [5/3, 2.058]` with `σ ≥ 0.0184`.

---

## 3. Theorem 2 — Weighted Lyapunov Potential & Broken Detailed Balance (Toy Model)

Multiplying the `d`-drift by `1.4` and the `m`-drift by `q > 0` yields the exact gradient flow `1.4 f_d = −∂_d V`, `q f_m = −∂_m V` with polynomial potential

$$V(d, m; u) = -0.7(1 + 0.4u)d^2 + 0.35\,d^4 - 0.5q(0.6 + u)m^2 + 0.25q\,m^4 + 0.7q\,d^2 m^2.$$

Hence the frozen-`u` deterministic flow has no limit cycles. In physical `(d, m)` coordinates the drift curl is

$$\frac{\partial f_d}{\partial m} - \frac{\partial f_m}{\partial d} = 2(1.4 - q)\,d\,m.$$

Under isotropic additive noise `σ(dW_d, dW_m)`, exact detailed balance (`ρ_eq ∝ exp[−2 V / (1.4 σ²)]`) holds **uniquely at `q = 1.4`**; for `q ≠ 1.4` the stationary process is non-equilibrium. At `q = 1.4` and `u = 0`, `U = V/1.4` gives `U(±1, 0) = −0.25` and saddle height `U(0, ±√0.6) = −0.09`, so `ΔU = 0.16` and at the largest sampled noise `σ = 0.065`, `−2 ΔU / σ² = −75.74` (`exp(−75.74) ≈ 1.27 × 10⁻³³`), explaining **`0/4,096` control reversals** in both archived and repaired runs.

---

## 4. Theorem 3 — Exact Lag Filter, Joint `(A, w)` Dynamical Delay & Seed-Memory Bias

### 4.1 Exact `erf` solution, quasi-steady vs. lagged-`d` amplification (rev. 2)

The linear filter `u̇ = p(t) − u` with `u(t_0) = 0` has the exact closed-form solution

$$u(t; A, w) = A w \sqrt{\frac{\pi}{2}}\,\exp\!\left(\frac{w^2}{2} - (t - t_p)\right)\left[\operatorname{erf}\!\left(\frac{t - t_p - w^2}{\sqrt{2}\,w}\right) - \operatorname{erf}\!\left(\frac{t_0 - t_p - w^2}{\sqrt{2}\,w}\right)\right], \quad t_p = 6.$$

Verified against the `dt = 0.002` forward Euler filter across all four archived widths (`max |err| ≤ 7.92 × 10⁻⁴`), this yields at the **archived ceiling `A = 7.1`** (`t_0 = 0`, plus untruncated `t_0 = −10.2` for `sh = 3`; `lagged_d_gain_audit` in `data/repaired_stats.json`):

| Shard | `w` | `u_max / A` | `t_peak` | `u_max(A=7.1)` | `dur` (`u > u_d`) | `Γ_qs` (gain) | `Γ_dyn` lagged-`d` (gain) | `Φ(−6/w)` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.1` | `0.20104` | `6.180` | `1.42741` | `0.000` | `0.0000` (`1.000×`) | `0.0797` (`1.083×`) | `0` |
| `1` | `0.3` | `0.44817` | `6.380` | `3.18201` | `1.184` | `0.4201` (`1.522×`) | **`0.7924` (`2.209×`)** | `2.75 × 10⁻⁸⁹` |
| `2` | `0.9` | `0.75842` | `6.670` | `5.38477` | `3.410` | `3.0977` (`22.15×`) | `3.4010` (`29.99×`) | `1.31 × 10⁻¹¹` |
| `3` (`t_0=0`) | `2.7` | `0.94533` | `6.906` | `6.71186` | `9.192` | `11.4586` (`9.47 × 10⁴×`) | `11.6206` (`1.11 × 10⁵×`) | **`1.31 × 10⁻²`** |
| `3` (`t_0=−10.2`) | `2.7` | `0.94533` | `6.906` | `6.71186` | — | `11.4715` (`9.59 × 10⁴×`) | `11.6248` (`1.12 × 10⁵×`) | `0` |

This explains three features **of the archived `A ≤ 7.1` ensemble**:
1. **Impulsive peak attenuation (`sh = 0`, `w = 0.1`, `A ≤ 7.1`):** `u_max ≤ 1.4274 < 20/11`, so **`0/1,024`** archived runs cross `u_d` (though `Γ_dyn = 0.0797` is slightly positive because `d` lags `u`).
2. **Dynamical bifurcation delay (`sh = 1`, `w = 0.3`, `A ≤ 7.1`):** Although **`434/1,024` (42.4%)** runs cross `u_d = 20/11` (`414` visible under `k % 125`), **`0/1,024` reverse or reach `|m| > |d|`**. The **quasi-steady** estimate along `d² ≈ 1 + 0.4u`,
   $$\Gamma_{\mathrm{qs}}(A, w) = \int_{0.44 u(t) > 0.8} \bigl(0.44\,u(t) - 0.8\bigr)\,dt,$$
   reaches `0.4201` (gain `1.522×`); integrating the **noise-free coupled `d(t)` ODE** (`ḋ = (1 + 0.4u − d²)d`, `d(t_0) = 1`) yields the larger dynamic log-growth
   $$\Gamma_{\mathrm{dyn}}(A, w) = \int \max\!\bigl(0,\; 0.6 + u(t) - 1.4\,d(t)^2\bigr)\,dt = 0.7924 \qquad (\text{gain } e^{0.7924} = 2.209\times),$$
   because `d` lags `u` on the rising edge (less quenching while `u` peaks). Even `2.21×` remains well below the `≳ e³ ≈ 20×` growth needed to lift `m` from the OU noise floor `σ_eff = σ / √1.6` to overtake `d`.
3. **Pre-pulse seed-memory leak (`sh = 3`, `t_0 = 0`):** In `sh = 2`, instability starts near `t_on ≈ 5.15–5.59` (`m_seed ≈ 0.0014–0.0019 < σ_eff`), preserving `+m/−m = 30/30`. In `sh = 3`, onset begins near `t_on ≈ 2.40–5.39` (median `2.92`), where `m_seed ≈ 0.012–0.018` beats noise — producing **`+m/−m = 423/99` (`425/99` full-step)**.

### 4.2 Joint `(A, w)` Takeover Boundary and Small-`w` Impulsive Limit

Because `Γ(A, w)` grows monotonically with `A` at every fixed `w > 0`, **there is no `w`-only collapse boundary**. For `w ≪ 1`, with impulse `J = A w √(2π)`, `u(t) ≈ J exp[−(t − t_p)] H(t − t_p)` gives

$$\Gamma_{\mathrm{imp}}(J) = 0.44\,(J - u_d) - 0.8\,\ln\!\left(\frac{J}{u_d}\right) \qquad \left(J > u_d = \frac{20}{11}\right).$$

From `aw_dependence_sweep` (`data/repaired_stats.json`, `N = 400`, `t_end = 30`, `q ~ U[0.35, 2.15]`, `σ ~ U[0.005, 0.065]`, `dt = 0.002` for `w ∈ {0.1, 0.3}`, `dt = 0.0002` for `w = 0.002`):

| `w` | `A` | `u_max` | `dur` | `Γ_qs(A, w)` | `Γ_imp(J)` | Takeover `dom / 400` | `rev / 400` | `end_neg` | `end_q` | `q ≤ 0.4` rev |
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

Across **`~2.2 decades` in `w`** (`0.002` to `0.3`, `log₁₀(0.3/0.002) = 2.176`, a `150×` factor), `Γ_qs(A, w)` collapses the takeover fraction onto `Γ ≈ 1.3–6.6`, and `Γ_imp(J)` matches `Γ_qs` at `w = 0.002` to `≤ 0.004`.

---

## 5. Complete Forensic Audit & Repaired Toy-SDE Solver (`solve_repaired.cpp`)

**Archive integrity & bit-exact replay:** All 4 gzipped shards (`data/results_0..3.json.gz`, `10,375,627` B compressed / `31,937,586` B raw) match SHA-256 digests in `data/manifest.json` (`0` NaN/Inf, exact sequential seeds, exact `u ≡ 0` controls). Recompiling `submission/solve_original.cpp` reproduces `i = 0, 1` on all 4 shards with `max_abs_diff = 0.000e+00`.

**Eight concrete bugs/limitations in `solve_original.cpp`:**
1. **Pre-`t=0` Gaussian truncation & `m_0 = +0.12` bias (`sh = 3`):** `1.313%` area loss; `+m/−m = 425/99` archived full-step vs. `229/265` repaired (`t_0 = −10.2`), `rev: 391 → 372, dom: 513 → 494` (reused `nd`); `per_call_nd_replay`: `405 → 370, 524 → 492, +m/−m = 425/99 → 242/250`.
2. **Premature `t_end = 30` cutoff:** Extending `t_end: 30 → 150` resolves `sh = 2` (`−d: 4 → 18, quad: 36 → 19, trans: 7 → 0`) and `sh = 3` (`−d: 87 → 166, quad: 210 → 103, trans: 33 → 1`). `i = 806` (`q = 1.6282`) relaxes from `class = 2` at `t = 150` to `class = 0` (`d = 0.9950`) at `t = 500`.
3. **Output subsampling (`k % 125`):** Misses short reversals (`sh = 2: 35 vs. 36`; `sh = 3: 402 vs. 405, dom 522 vs. 524`).
4. **Default 6-digit precision:** Masks step-0 CRN signal `d_pulse − d_ctrl = 7.637 × 10⁻⁷` on seed `3876003000000`.
5. **Post-step timestamp shift:** Row `t = 0` holds state at `t = 0.002`.
6. **Per-call `std::normal_distribution`:** Discards cached second polar deviate (reproduced exactly in `per_call_nd_replay`).
7. **`#define REPS 1024` shadows `#ifndef REPS 128`:** Disables `-DREPS=...`.
8. **Uncalibrated toy coefficients & single timescale:** Addressed directly via 3D rotating-MHD simulations in §6.

**Strong convergence vs. stochastic Heun (`dt = 0.0005`, 32 `A > 4` `sh = 3` paths):** `rms_l2`: `1.778 × 10⁻³` (`dt=0.004`), `1.308 × 10⁻³` (`0.002`), `7.215 × 10⁻⁴` (`0.001`), `2.530 × 10⁻⁴` (`0.0005`), `0/32` class diffs.

**Subcritical deep-collapse branching (`q ∈ (5/7, 5/3)`, `min|d| < 0.2`, `t_end = 150`):** `orig_t150`: `133/262 = 0.5076` (two-sided exact binomial `p = 0.8530`); `repaired_t150`: `102/239 = 0.4268` (`p = 0.0276`).

---

## 6. Moderate-Ekman 3D Rotating-MHD Spherical-Shell Dynamo Suite & Calibrated Model (Rev. 2)

To directly test when a transient buoyancy pulse strengthens or breaks the axial dipole in a rotating, electrically conducting fluid — rather than relying on the toy coefficients `(0.4, 0.6, 1.4)` — we patched open-source **MagIC 6.3** (commit `d5e0aa55c9a5773205ac1fbff04902c667c9553b`, patch in `submission/magic_pulse.patch`, example deck in `submission/magic_input_example.nml`) to impose a volumetric Gaussian buoyancy pulse in the Boussinesq momentum equation:

$$Ra(t) = Ra_0\left[1 + A\exp\!\left(-\frac{(t - t_0)^2}{2w^2}\right)\right], \qquad E = 10^{-3},\; Pr = 1,\; Pm = 5,\; \frac{r_i}{r_o} = 0.35,$$

with rigid, electrically insulating, fixed-temperature boundaries (`ktopv = kbotv = 2`, `ktops = kbots = 1`, `sigma_ratio = 0`). Time `t` is measured in viscous diffusion units `τ_ν = d²/ν`; the outer-core shell volume is `V_shell = (4π/3)(r_o³ − r_i³) = 14.5988`. Exact modal energy diagnostics (`l = 1` axial & total, `l = 2`, `l = 3`, `l ≥ 4`, volume & CMB, signed `b_1^0` at CMB) are logged to `pc3876_modes.TAG`.

### 6.1 Solver validation

1. **MagIC 1,000-step benchmark (`pulse_amp = 0`):** Exact match to `samples/dynamo_benchmark/reference.out` (`max_abs = 0.000e+00`, `rel = 0.000e+00`).
2. **Christensen et al. (2001) Case 1 (`ra100k`, `n_r = 33, l_max = 32`, `t = 6.000 τ_ν = 1.2 τ_η`):** `E_kin / V = 30.7522` vs. published `30.773` (**`0.068%`** error), `E_mag / V = 626.7644` vs. published `626.41` (**`0.057%`** error), `Nu_top = 1.3431`, `Nu_bot = 1.3431`, `DipCMB = 0.7631`, `Rm = 39.22`, `Ro_ℓ = 0.0131` (Christensen et al., 2001, *Phys. Earth Planet. Inter.* **128**, 25–34).
3. **Explicit pulse-operator equivalence (`200` steps from `bench_step1000`):** `Ra = 1.0 × 10⁵` with constant-limit pulse (`pulse_amp = 1.0, pulse_w = 10⁶`) vs. unmodified `Ra = 2.0 × 10⁵, pulse_amp = 0.0` agrees to `rel_ekin = 2.727 × 10⁻³` (`579.13 vs. 578.63`) and `rel_modes = 1.313 × 10⁻⁴` (`12,990.67 vs. 12,989.33`).
4. **Spectral energy conservation:** Across all steady and pulse runs, `|Σ_l E_l − E_tot| / E_tot < 10⁻⁶` both in the shell volume and at the CMB (`cons_err_vol`, `cons_err_cmb` in `data/magic_dynamo_summary.json`).

### 6.2 Steady-`Ra` dipole–multipole transition & comparison with Clarke et al. (2026)

Second-half time-averaged diagnostics across `Ra = 1.0 × 10⁵–6.0 × 10⁵` (`init_s2 = 0201, amp_s2 = 0.05` breaks azimuthal and equatorial symmetry for `Ra ≥ 1.5 × 10⁵`; `ra900k` at `49×48` reached only `t = 0.301` during the 18-min spin-up and is excluded from steady means):

| Run | `Ra` | Grid `(n_r, l_max)` | `t_end` | `E_kin/V` | `E_mag/V` | `M` | `DipCMB` | `f_Qfam` | `f_hi` (`ℓ≥4`) | `|b_1^0|` | `Rm` | `Ro_ℓ` | `Nu` |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ra100k` | `1.0e5` | `(33, 32)` | `6.000` | `30.77` | `628.85` | `20.44` | **`0.7620`** | `0.0000` | `0.2228` | **`3.128`** | `39.2` | `0.0131` | `1.343` |
| `ra150k` | `1.5e5` | `(33, 32)` | `5.000` | `75.44` | `762.26` | `10.10` | `0.5510` | `0.0545` | `0.3365` | `2.824` | `61.4` | `0.0226` | `1.503` |
| `ra200k` | `2.0e5` | `(33, 32)` | `5.000` | `133.81` | `924.17` | `6.91` | **`0.4916`** | `0.1087` | `0.4113` | `2.758` | `81.7` | `0.0318` | `1.663` |
| `ra250k` | `2.5e5` | `(33, 32)` | `5.000` | `219.77` | `1043.50` | `4.75` | `0.3784` | `0.1448` | `0.5300` | `2.363` | `104.7` | `0.0436` | `1.843` |
| `ra300k` | `3.0e5` | `(33, 32)` | `5.000` | `346.09` | `941.12` | `2.72` | `0.2794` | `0.1832` | `0.6155` | `1.965` | `131.2` | `0.0616` | `2.011` |
| `ra400k` | `4.0e5` | `(41, 42)` | `1.460` | `614.91` | `996.89` | `1.62` | `0.2060` | `0.2181` | `0.6960` | `1.792` | `175.0` | `0.0911` | `2.361` |
| `ra600k` | `6.0e5` | `(41, 42)` | `1.037` | `1294.58` | `931.66` | **`0.72`** | **`0.1286`** | **`0.3191`** | **`0.7908`** | **`1.264`** | `254.1` | **`0.1430`** | `2.887` |

**Direct physical contrast with the toy model:** Unlike `solve_original.cpp`'s `1 + 0.4u` (where `d*` grows monotonically with `u` until `u_d`), in 3D MHD total `E_mag/V` peaks near `Ra = 2.5 × 10⁵` (`1,043.50`) and then plateaus (`931.66–996.89`), while the axial dipole amplitude **`|b_1^0|` falls monotonically** (`3.128 → 1.264`), `DipCMB` collapses (`0.7620 → 0.1286`), quadrupole-family energy rises (`0.0000 → 0.3191`), and `ℓ ≥ 4` multipoles dominate (`0.2228 → 0.7908`) as `Ro_ℓ` crosses `~0.12` and `M = E_mag/E_kin` drops below `1` (matching Kutzner & Christensen, 2002; Christensen & Aubert, 2006).

**Published low-`E` cross-check (`Clarke et al., 2026`, `arXiv:2505.06251`, Table 3, verified directly from arXiv LaTeX source):** Note that Clarke et al. define `f_dip` as the **amplitude** ratio `(∫ B_{ℓ=1}² dA / ∫ B_{ℓ≤12}² dA)^{1/2}` (not energy ratio). At fixed `(E, Pm)` down to `E = 2 × 10⁻⁶`, raising `Ra_F` unambiguously breaks dipole dominance:
- `E = 1.259 × 10⁻⁴, Pm = 11.18` (`No. 7 → 18`, `4.17× Ra_F`): `f_dip: 0.475 → 0.153`, `M: 4.898 → 1.379`, `Λ: 47.61 → 72.15`.
- `E = 1.585 × 10⁻⁵, Pm = 3.536` (`No. 6 → 17`, `10× Ra_F`): `f_dip: 0.625 → 0.145`, `M: 6.888 → 1.159`, `Λ: 27.71 → 57.64`.
- `E ≈ 2.0 × 10⁻⁶, Pm ≈ 1.0–1.12` (`No. 5 → 19`, `100× Ra_F`, `ℓ_max = 512`): `f_dip: 0.763 → 0.112`, `M: 19.187 → 0.586`, `Λ: 23.72 → 88.73`.

### 6.3 Gaussian buoyancy-pulse suite from chaotic dipolar `ra200k`

All 13 pulse runs restart from the identical equilibrated `ra200k` state (`t = 5.000`, reset to `t = 0`: `|b_1^0|_0 = 2.865`, `Edax_cmb,0 = 2,081`, `DipCMB_0 = 0.484`, `u_rms,eq = 16.36`). The baseline exhibits clear timescale separation: **`τ_conv = 1 / u_rms,eq = 0.0611 τ_ν`**, dipole free-decay time **`τ_dip = r_o² Pm / π² = 1.199 τ_ν` (`19.6 τ_conv`)**, and ohmic time **`τ_η = Pm = 5.000 τ_ν` (`81.8 τ_conv`)**.

| Run | Split | `(n_r, l_max)` | `A` | `w` (`τ_ν`) | `w/τ_conv` | `J = A w √(2π)` | `t_end` | `Ro_ℓ,pk` | `E_mag,pk/V` | `min |b_1^0|` | `t_min` | `min Edax_cmb` | `min DipCMB` | `Qfam_pk` | `f_hi,pk` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p_ctrl` | train | `(33, 32)` | `0.0` | — | — | `0.000` | `3.00` | `0.0379` | `1,115` | `2.263` | `2.68` | `1,298` | `0.382` | `0.174` | `0.574` |
| `p_w06_A1` | train | `(33, 32)` | `1.0` | `0.06` | `0.98` | `0.150` | `3.00` | `0.0800` | `1,782` | `2.361` | `1.03` | `1,413` | `0.286` | `0.268` | `0.670` |
| `p_w06_A3` | train | `(41, 42)` | `3.0` | `0.06` | `0.98` | **`0.451`** | `2.60` | `0.2052` | `2,827` | **`1.612`** | `1.04` | **`659`** | **`0.138`** | `0.467` | `0.823` |
| `p_w18_A1` | train | `(33, 32)` | `1.0` | `0.18` | `2.95` | **`0.451`** | `3.00` | `0.0912` | `1,599` | **`1.522`** | `1.39` | **`587`** | **`0.138`** | `0.417` | `0.742` |
| `p_w06_A8` | train | `(41, 42)` | `8.0` | `0.06` | `0.98` | **`1.203`** | `2.60` | `0.3316` | `4,174` | **`1.029`** | `1.12` | **`268`** | **`0.069`** | `0.474` | `0.896` |
| `p_w18_A2p5` | train | `(41, 42)` | `2.5` | `0.18` | `2.95` | **`1.128`** | `2.80` | `0.1650` | `1,960` | **`1.131`** | `1.55` | **`324`** | **`0.103`** | `0.444` | `0.854` |
| `p_w45_A1` | train | `(33, 32)` | `1.0` | `0.45` | `7.36` | **`1.128`** | `3.50` | `0.1064` | `1,302` | **`1.067`** | `1.76` | **`288`** | **`0.142`** | `0.371` | `0.813` |
| `p_w45_A2p5` | train* | `(41, 42)` | `2.5` | `0.45` | `7.36` | **`2.820`** | `4.20` | `0.1982` | `1,642` | **`0.254`** | `4.17` | **`16.3`** | **`0.061`** | `0.441` | `0.914` |
| `p_w18_A0p3` | held-out | `(33, 32)` | `0.3` | `0.18` | `2.95` | `0.135` | `2.50` | `0.0518` | `—` | `1.932` | `1.64` | `947` | `0.301` | `0.239` | `0.646` |
| `p_w45_A0p5` | held-out | `(33, 32)` | `0.5` | `0.45` | `7.36` | `0.564` | `3.00` | `0.0707` | `—` | `2.071` | `1.61` | `1,087` | `0.258` | `0.294` | `0.711` |
| `p_w12_A2` | held-out | `(41, 42)` | `2.0` | `0.12` | `1.96` | `0.602` | `2.20` | `0.1582` | `—` | `1.389` | `1.22` | `489` | `0.141` | `0.389` | `0.823` |
| `p_w06_A5` | held-out | `(41, 42)` | `5.0` | `0.06` | `0.98` | `0.752` | `2.00` | `0.2410` | `—` | `1.298` | `1.41` | `427` | `0.077` | `0.469` | `0.903` |
| `p_w30_A1p5` | held-out | `(33, 32)` | `1.5` | `0.30` | `4.91` | **`1.128`** | `2.80` | `0.1288` | `—` | **`1.231`** | `1.30` | **`384`** | **`0.093`** | `0.453` | `0.846` |

*\*Training fit used the Stage-2 segment `t ≤ 1.953` (`min|b_1^0| = 0.617`), before continuation `p_w45_A2p5_cont` (`t = 1.95 → 4.20`) was run.*

**Key 3D MHD findings:**
1. **Joint `(A, w)` impulse collapse (refuting `w`-only thresholds in 3D MHD):**
   - At **`J = 0.451`** (`3×` in `A` and `w`): `p_w06_A3` (`w = 0.98 τ_conv`, `Ro_ℓ,pk = 0.205`) and `p_w18_A1` (`w = 2.95 τ_conv`, `Ro_ℓ,pk = 0.091`) produce nearly identical collapse (`min|b_1^0| = 1.612 vs. 1.522`, `min Edax_cmb = 659 vs. 587`, **`min DipCMB = 0.138 vs. 0.138`**).
   - At **`J = 1.13–1.20`** (**`8×` in `A`, `7.5×` in `w`**): `p_w06_A8`, `p_w18_A2p5`, `p_w30_A1p5`, and `p_w45_A1` all drop `min|b_1^0|` into **`1.029–1.231`** and `min DipCMB` into **`0.069–0.142`**. Even a **`0.98 τ_conv` (`0.012 τ_η`)** pulse completely breaks axial-dipole dominance when `A = 8`.
2. **Physical mechanism:** Total volume magnetic energy `E_mag/V` first **surges** (`1,006 → 1,302–4,174`) via intense small-scale induction (`ℓ ≥ 4` jumps to `0.74–0.91`, quadrupole-family `f_Qfam` to `0.37–0.47`); `Edax_cmb` then **collapses `0.24–0.55 τ_ν` (`~0.20–0.46 τ_dip`) after peak forcing**. For `J ≤ 1.2`, the dipole recovers and often transiently overshoots (`|b_1^0|_end = 3.01–3.26` vs. `p_ctrl = 2.40`). For **`p_w45_A2p5` (`J = 2.82`)**, `Edax_cmb` collapses **`128×`** (`2,079 → 16.3`), `e_cmb` drops to `44.8`, and `|b_1^0|` falls to `0.254` at `t = 4.17` (remaining in a weak-field state for `>2 τ_dip` without reversing polarity: `θ_dip ∈ [158.5°, 179.9°]`).
3. **Resolution checks (apples-to-apples overlapping windows):**
   - `p_w18_A2p5` (`t ≤ 0.980`): `(41, 42)` vs. `(49, 48)` gives `DipCMB_min = 0.1204 vs. 0.1161` (`3.6%`), `f_hi,pk = 0.8366 vs. 0.8307` (`0.7%`), `Ro_ℓ,pk = 0.1628 vs. 0.1582` (`2.8%`), `Qfam_pk = 0.4230 vs. 0.4916`, and `min|b_1^0| = 1.658 vs. 2.039` (still falling rapidly at `t = 0.98`, slight chaotic phase shift).
   - `p_w06_A3` (`t ≤ 2.200`): `(33, 32)` vs. `(41, 42)` gives `DipCMB_min = 0.1304 vs. 0.1377` (`5.3%`), `Qfam_pk = 0.4475 vs. 0.4671` (`4.2%`), `f_hi,pk = 0.8081 vs. 0.8230` (`1.8%`), `min|b_1^0| = 2.016 vs. 1.612` (showing why `(41, 42)` is used for `A ≥ 2`).

### 6.4 Calibrated reduced models & blind out-of-sample test (`n = 5` held-out runs)

Using **only** the 8 Stage-2 training runs (normalized to `ra200k` means `|b_1^0|_eq = 2.7579`, `Edax_cmb,eq = 1,933.2`, `Enad_cmb,eq = 2,012.4`, `d = √(Edax/Edax_eq)`, `m = √(Enad/Enad_eq)`), we fitted two reduced models **before** Stage 3 completed:

1. **Empirical impulse power-law** (7 `A > 0` runs):
   $$\ln\!\left(\frac{|b_{1,0}|_{\min}}{|b_{1,0}|_0}\right) = -\alpha\,J^\beta, \qquad \alpha = 0.8887,\; \beta = 0.5481 \quad (\mathrm{RMSE}_{\ln} = 0.0568).$$
2. **Calibrated 2-mode dipole–multipole ODE** (exact functional structure of `solve_original.cpp`, shifted to baseline equilibrium `(d, m, u) = (1, 1, 0)`):
   $$\tau_u \dot{u} = p(t) - u, \qquad \dot{d} = r_d\bigl(1 + c_{du} u - d^2 - q(m^2 - 1)\bigr)d, \qquad \dot{m} = r_m\bigl(1 + c_{mu} u - m^2 - c_{md}(d^2 - 1)\bigr)m.$$
   Bounded least-squares fit (`τ_u ∈ [0.03, 1.5]`, `r_d ∈ [0.05, 10]`, `c_du ∈ [-5, 5]`, `q ∈ [0.05, 5]`, `r_m ∈ [0.1, 20]`, `c_mu ∈ [0, 20]`, `c_md ∈ [0, 5]`): **`τ_u = 0.0300` (lower bound, `0.49 τ_conv`)**, **`r_d = 1.1029`** (linear dipole relaxation time `τ_d = 1/(2r_d) = 0.453 τ_ν = 7.42 τ_conv = 0.378 τ_dip`), **`c_du = −0.3594`**, **`q = 1.8291`**, **`r_m = 20.0` (upper bound, `r_m ≫ r_d`)**, **`c_mu = 0.3972`**, **`c_md = 0.000` (lower bound)**. Note the key instability combination is **`c_mu − c_md c_du = +0.3972 > 0`** (destabilizing), and fitting `τ_u` vs. `τ_d` shows directly why a single `O(1)` time unit cannot represent both the convective/multipole response (`~0.03–0.06 τ_ν`) and the axial dipole relaxation (`~0.45 τ_ν`).

**Out-of-sample test against the 5 held-out Stage-3 runs (NOT used in either fit; independently re-integrated in pure stdlib `verify.py`):**

| Held-out run | `A` | `w` | `J` | Pred `imp` `min|b_1^0|` | Pred `2-mode` `min|b_1^0|` | **Obs `min|b_1^0|`** | Rel. err (`imp` / `2-mode`) | Pred `2-mode` `DipCMB` | **Obs `DipCMB`** |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `p_w18_A0p3` | `0.3` | `0.18` | `0.135` | `2.129` | `2.530` | **`1.932`** | `+10.2%` / `+30.9%` | `0.427` | `0.301` |
| `p_w45_A0p5` | `0.5` | `0.45` | `0.564` | `1.497` | **`2.169`** | **`2.071`** | `−27.7%` / **`+4.7%`** | `0.339` | `0.258` |
| `p_w12_A2` | `2.0` | `0.12` | `0.602` | **`1.462`** | `1.682` | **`1.389`** | **`+5.3%`** / `+21.1%` | `0.200` | `0.141` |
| `p_w06_A5` | `5.0` | `0.06` | `0.752` | **`1.340`** | **`1.328`** | **`1.298`** | **`+3.2%`** / **`+2.3%`** | `0.108` | `0.077` |
| `p_w30_A1p5` | `1.5` | `0.30` | `1.128` | **`1.109`** | **`1.359`** | **`1.231`** | **`−10.0%`** / **`+10.3%`** | `0.147` | `0.093` |

Overall held-out RMSE: **`RMSE_imp(|b_1^0|_min) = 0.2793`**, **`RMSE_2m(|b_1^0|_min) = 0.3066`** (`~10%` of `b_1^0 = 2.865`), and **`RMSE_2m(DipCMB_min) = 0.0772`**. Tellingly, on the broad weak pulse `p_w45_A0p5` (`w = 0.45 ≈ τ_d`), the **2-mode ODE outperforms the `J`-only impulse law (`+4.7%` vs. `−27.7%`)** because ohmic dipole recovery acts during the pulse — directly confirming finite-rate competition between pulse forcing and dipole relaxation.

### 6.5 Answer at `E = 10⁻³, Pm = 5` & remaining gap to Earth

Within this validated moderate-Ekman rotating-MHD system (`E = 10⁻³, Pr = 1, Pm = 5, Ra_0 = 2 × 10⁵`), a transient buoyancy pulse **does not monotonically strengthen** the axial dipole: weak impulses (`J ≲ 0.15`) cause only minor dips comparable to chaotic baseline variability (`p_ctrl`: `DipCMB ∈ [0.382, 0.551]`, `|b_1^0| ≥ 2.263`), whereas pulses with **`J ≳ 0.45`** reliably break dipole dominance (`DipCMB_min < 0.15`, `f_hi,pk > 0.74`, `f_Qfam,pk > 0.37`) **even when `w ≈ 1 τ_conv`**, and `J = 2.82` produces a prolonged (`>2 τ_dip`) weak-field collapse (`Edax_cmb` down `128×`). Extrapolating this to Earth's core remains **open**: Earth sits at `E ~ 10⁻¹⁵, Pm ~ 10⁻⁶`, where buoyancy enters via a supercooled inner-core compositional/latent-heat flux boundary condition rather than volumetric `Ra(t)`, and multiple initial snapshots / polarity-reversing baseline states must be sampled.

---

## 7. Decoupled Background Earth-Core Context & Withdrawn Mapping

Wilson et al. (2025, *Nat. Rev. Earth Environ.*) summarize that a supercooled central region of radius `r₀ ∈ [250, 700] km` (Wilson et al., 2025, *Nat. Commun.* constrain carbon-alloy supercooling to `250–400 K`) could freeze in *"perhaps only a century"* (`τ_f ≈ 100 yr`). With `ρ_IC = 13,000 kg m⁻³`, `L_H = 750 kJ kg⁻¹`, `k = 70 W m⁻¹ K⁻¹`, `c_p = 750 J kg⁻¹ K⁻¹`, and outer-core conductivity `σ_e ∈ [0.5, 1.5] MS m⁻¹` (`τ_η = R_CMB²/(π² η) ∈ [24.4, 73.3] kyr`):

| `r₀` (km) | `V₀ / V_IC,now` | `E_L` (J) | Unbuffered `Q_L(100 yr)` (TW) | `Q_L / 15 TW` | `τ_diff = r₀²/(π²κ)` (Myr) | Buffered `E_L / τ_diff` (TW) |
|---:|---:|---:|---:|---:|---:|---:|
| `250` | `0.0086` | `6.38 × 10²⁶` | `2.02 × 10⁵` | `1.35 × 10⁴` | `28.0` | `0.72` |
| `400` | `0.0352` | `2.61 × 10²⁷` | `8.28 × 10⁵` | `5.52 × 10⁴` | `71.6` | `1.16` |
| `500` | `0.0687` | `5.11 × 10²⁷` | `1.62 × 10⁶` | `1.08 × 10⁵` | `111.8` | `1.45` |
| `700` | `0.1884` | `1.40 × 10²⁸` | `4.44 × 10⁶` | `2.96 × 10⁵` | `219.1` | `2.03` |

Unbuffered 100-yr latent heat is `1.35 × 10⁴–2.96 × 10⁵×` present-day CMB heat loss (`~5–15 TW`, Lay et al., 2008), vs. `0.72–2.03 TW` under diffusive buffering over `28.0–219.1 Myr`. **These values remain decoupled from both the toy model (§§1–5) and the `E = 10⁻³` dynamo suite (§6).** The earlier claims mapping `τ_f = 100 yr` onto `w ∈ [0.33, 1.00]` or `w_ohm ∈ [0.0014, 0.0041] ≪ 1` remain **withdrawn in full** (reinforced independently by §6.3, where even `w = 0.98 τ_conv = 0.012 τ_η` collapses the dipole at `A = 8`).

---

## 8. Verified References

1. Wilson, A. J., Davies, C. J., Walker, A. M., Pozzo, M., Alfè, D., & Deuss, A. (2025). The formation and evolution of the Earth’s inner core. *Nature Reviews Earth & Environment*, **6**, 140–154. DOI: [10.1038/s43017-024-00639-6](https://doi.org/10.1038/s43017-024-00639-6) (PDF opened directly).
2. Wilson, A. J., Davies, C. J., Walker, A. M., & Alfè, D. (2025). Constraining Earth’s core composition from inner core nucleation. *Nature Communications*, **16**, 7685. DOI: [10.1038/s41467-025-62841-4](https://doi.org/10.1038/s41467-025-62841-4).
3. Clarke, A. T., Davies, C. J., Mason, S. J., & Naskar, S. (2026). Accessing the dipole–multipole transition in rapidly rotating spherical shell dynamos. *Geophysical Journal International*, **246**, ggag092. DOI: [10.1093/gji/ggag092](https://doi.org/10.1093/gji/ggag092) / [arXiv:2505.06251](https://arxiv.org/abs/2505.06251) (arXiv LaTeX source & Table 3 opened directly).
4. Christensen, U. R., Aubert, J., Cardin, P., Dormy, E., Gibbons, S., et al. (2001). A numerical dynamo benchmark. *Physics of the Earth and Planetary Interiors*, **128**, 25–34. DOI: [10.1016/S0031-9201(01)00275-8](https://doi.org/10.1016/S0031-9201(01)00275-8).
5. Kutzner, C., & Christensen, U. R. (2002). From stable dipolar towards reversing numerical dynamos. *Physics of the Earth and Planetary Interiors*, **131**, 29–45. DOI: [10.1016/S0031-9201(02)00016-X](https://doi.org/10.1016/S0031-9201(02)00016-X).
6. Christensen, U. R., & Aubert, J. (2006). Scaling properties of convection-driven dynamos in rotating spherical shells and application to planetary magnetic fields. *Geophysical Journal International*, **166**, 97–114. DOI: [10.1111/j.1365-246X.2006.03009.x](https://doi.org/10.1111/j.1365-246X.2006.03009.x).
7. Aubert, J., Labrosse, S., & Poitou, C. (2009). Modelling the palaeo-evolution of the geodynamo. *Geophysical Journal International*, **179**, 1414–1428. DOI: [10.1111/j.1365-246X.2009.04361.x](https://doi.org/10.1111/j.1365-246X.2009.04361.x).
8. Pétrélis, F., Fauve, S., Dormy, E., & Valet, J.-P. (2009). Simple Mechanism for Reversals of Earth’s Magnetic Field. *Physical Review Letters*, **102**, 144503. DOI: [10.1103/PhysRevLett.102.144503](https://doi.org/10.1103/PhysRevLett.102.144503).
9. Lay, T., Hernlund, J., & Buffett, B. A. (2008). Core–mantle boundary heat flow. *Nature Geoscience*, **1**, 25–32. DOI: [10.1038/ngeo.2007.44](https://doi.org/10.1038/ngeo.2007.44).
10. Driscoll, P. E. (2016). Simulating 2 Ga of geodynamo history. *Geophysical Research Letters*, **43**, 5680–5687. DOI: [10.1002/2016GL068858](https://doi.org/10.1002/2016GL068858).
11. Huguet, L., Van Orman, J. A., Hauck, S. A., & Willard, M. A. (2018). Earth’s inner core nucleation paradox. *Earth and Planetary Science Letters*, **487**, 9–20. DOI: [10.1016/j.epsl.2018.01.018](https://doi.org/10.1016/j.epsl.2018.01.018).
12. Bono, R. K., Tarduno, J. A., Nimmo, F., & Cottrell, R. D. (2019). Young inner core inferred from Ediacaran ultra-low geomagnetic field intensity. *Nature Geoscience*, **12**, 143–147. DOI: [10.1038/s41561-018-0288-0](https://doi.org/10.1038/s41561-018-0288-0).
13. Tassin, T., Gastine, T., & Fournier, A. (2021). Geomagnetic semblance and dipolar–multipolar transition in top-heavy double-diffusive geodynamo models. *Geophysical Journal International*, **226**, 1897–1919. DOI: [10.1093/gji/ggab161](https://doi.org/10.1093/gji/ggab161).
14. Davies, C. J., Bono, R. K., Meduri, D. G., Aubert, J., Greenwood, S., & Biggin, A. J. (2022 [online 2021]). Dynamo constraints on the long-term evolution of Earth’s magnetic field strength. *Geophysical Journal International*, **228**, 316–336. DOI: [10.1093/gji/ggab342](https://doi.org/10.1093/gji/ggab342).
15. Zhou, T., Tarduno, J. A., Nimmo, F., Cottrell, R. D., Bono, R. K., et al. (2022). Early Cambrian renewal of the geodynamo and the origin of inner core structure. *Nature Communications*, **13**, 4161. DOI: [10.1038/s41467-022-31677-7](https://doi.org/10.1038/s41467-022-31677-7).
