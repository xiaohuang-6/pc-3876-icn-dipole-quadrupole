# PC-3876 — Partial Result: Exact Bifurcation, Non-Equilibrium Quasipotential, Dynamical Delay, Repaired Solver Audit, and Earth Inner-Core Nucleation Scaling

**Problem:** `PC-3876` (`PC-003876`) — *Earth’s dipole response to rapid freezing after inner-core nucleation* (*Nature Reviews Earth & Environment* 2025; *Nature Communications* 2025).

**Scope notice (honest partial result):** This work audits and analyzes the bundled reduced dipole–quadrupole normal-form Langevin SDE (`dynamo()` in `submission/solve_original.cpp`, `pc == 3876`) across all 4,096 archived trajectories, repairs concrete numerical and sampling bugs in `submission/solve_repaired.cpp`, derives exact analytical criteria governing dipole strengthening vs. collapse/trapping in the normal form, and connects the resulting thresholds and timescales directly to published Earth inner-core nucleation parameters. It does **not** perform a 3D rotating-MHD spherical-shell dynamo simulation at Earth-like Ekman number, Prandtl numbers, or resolved mushy-zone freezing kinetics; the core open problem `PC-3876` remains **open**.

**Wrapper lineage disclosure:** `submission/solve_original.cpp` (`SHA-256: 1f11d2209e99e9c015407e8d56ea84a0d8c587a582d12235e26563a666be0be0`, `6,373` B) is the shared `fam17` multi-problem wrapper (`MD5: 728136f768250eea38c4b24371fd9538`) also used in `PC-1252` (`climate()`), `PC-1263` (`innercore()`, accepted partial result `#6156`), and `PC-5126` (`clouds()`). Line 149 dispatches `pc == 3876` **exclusively** to `dynamo(idx)` (lines 105–121), not to `innercore(idx)` (line 148).

---

## 1. Model Equations (`dynamo()`, `pc == 3876`)

For each replica `i ∈ {0,…,1023}` on shard `sh ∈ {0,1,2,3}`, `seed = 3876·10⁹ + sh·10⁶ + i` draws `w = 0.1·3^{sh} ∈ {0.1, 0.3, 0.9, 2.7}`, `A ∈ [0.1, 7.1]`, `q ∈ [0.35, 2.15]`, and `σ ∈ [0.005, 0.065]`, and integrates paired control (`mode = 0`, `p(t) ≡ 0`) and pulse (`mode = 1`, `p(t) = A exp[−(t − 6)² / (2 w²)]`) Langevin SDEs with identical initial condition `(d, m, u) = (1, 0.12, 0)` and matched RNG stream:

$$\dot{u} = p(t) - u,$$
$$dd = \bigl(1 + 0.4\,u - d^2 - q\,m^2\bigr)d\,dt + \sigma\,dW_d,$$
$$dm = \bigl(0.6 + u - m^2 - 1.4\,d^2\bigr)m\,dt + \sigma\,dW_m.$$

Because the quadrupole buoyancy sensitivity (`1.0`) is `2.5×` larger than the axial dipole sensitivity (`0.4`), transient buoyancy pulses initially strengthen `d` yet eventually favor the quadrupole `m`. This coupled-mode structure is inspired by low-dimensional dipole–quadrupole normal forms of geomagnetic reversals (Pétrélis et al., 2009, *Phys. Rev. Lett.* **102**, 144503).

---

## 2. Theorem 1 — Exact Phase Portrait & Codimension-2 Partition in `(q, u)`

*(Note: The static equilibria of two coupled cubic Landau–Lotka–Volterra modes are classical; we record them here in exact closed form for this model’s coefficients because they partition all 4,096 trajectories and define the model-level answer to when a pulse strengthens vs. collapses the axial dipole.)*

At frozen forcing `u ≥ 0` and `σ = 0`, the deterministic drift admits four equilibrium families:

1. **Origin** `(0, 0)`: always unstable (eigenvalues `1 + 0.4u > 0`, `0.6 + u > 0`).
2. **Pure axial dipole** `(±√(1 + 0.4u), 0)`: longitudinal eigenvalue `−2(1 + 0.4u) < 0`, transverse `m`-eigenvalue `0.6 + u − 1.4(1 + 0.4u) = 0.44u − 0.8`. Hence the axial dipole is strengthened (`d* = √(1 + 0.4u) > 1`) and linearly stable iff
   $$u < u_d = \frac{20}{11} \approx 1.8181818182.$$
3. **Pure quadrupole** `(0, ±√(0.6 + u))`: longitudinal eigenvalue `−2(0.6 + u) < 0`, transverse `d`-eigenvalue `(1 − 0.6q) + (0.4 − q)u`.
   - For `q ≤ 0.4`, the pure quadrupole is a **saddle for all `u ≥ 0`**.
   - For `0.4 < q < 5/3`, it stabilizes above
     $$u_q(q) = \frac{1 - 0.6q}{q - 0.4}.$$
   - For `q ≥ q_c = 5/3 ≈ 1.6666666667`, it is **locally asymptotically stable even at `u = 0`**, enabling permanent post-pulse quadrupole trapping.
4. **Mixed mode** `(±d*, ±m*)` (when both right-hand sides are positive), with determinant `Δ = 1 − 1.4q`:
   $$d^{*2}(u) = \frac{1 - 0.6q + (0.4 - q)u}{1 - 1.4q}, \qquad m^{*2}(u) = \frac{0.44u - 0.8}{1 - 1.4q}.$$

The curves `u_q(q)` and `u_d` intersect at the **codimension-2 organizing center** `(q_h, u_d) = (5/7, 20/11) ≈ (0.7142857, 1.8181818)`, partitioning `q` into four exact dynamical regimes:

| Regime | Condition | Deterministic fate as `u` rises past `u_d = 20/11` | Post-pulse fate (`u → 0`) |
|---|---|---|---|
| **I. Collapse-immune mixed mode** | `q ≤ 0.4` | Dipole strengthens monotonically (`d* ~ √u`); `|m*| > |d*|` for `u > (1.8−0.6q)/(q+0.04)`, but `(0, ±m*)` never stabilizes | Always recovers to `±1`; reversals exponentially suppressed |
| **II. Supercritical reversible collapse** | `0.4 < q < 5/7` | Stable mixed mode for `20/11 < u < u_q(q)`; full collapse (`d* → 0`) only for `u ≥ u_q(q)` | Always recovers to `±1`; reversal possible only if `u_max > u_q(q)` |
| **III. Subcritical hysteresis + transient trap** | `5/7 < q < 5/3` | Bistable window `u_q(q) < u < 20/11` separated by mixed-mode saddle; crossing `u_d` triggers catastrophic collapse | `(0, ±√0.6)` becomes a saddle with recovery rate `λ_d = 1 − 0.6q` (critical slowing down as `q → (5/3)⁻`), relaxing to `±1` (`~50/50`) |
| **IV. Permanent quadrupole trapping** | `q ≥ 5/3` | Bistable for all `u ∈ [0, 20/11)`; catastrophic collapse past `u_d` | Permanently trapped near `(0, ±√0.6)` (unless noise kicks across the shallow saddle near `q ≈ 5/3`) |

**Verification across all 4,096 archived trajectories:**
- **Collapse immunity (`q ≤ 0.4`):** `sh = 3` contains `31` replicas with `q ≤ 0.4`: `11/31` enter `|m| > |d|`, yet **`0/31` reverse** (`min d = 0.9159`). Repaired `t_end = 150` likewise yields **`0/31` reversals** across all shards (`0/130` total).
- **Supercritical reversal criterion (`0.4 < q < 5/7`):** Every single supercritical reversal in the archive (`6/6` in `sh = 3`, `0/211` in `sh = 2`) strictly satisfies `q > 0.4` and `u_max > u_q(q)`.
- **Codimension-2 separation in `sh = 2` (`w = 0.9`):** `q < 5/7`: **`0/211` quadrupole takeovers, `0/211` reversals**; `q ≥ 5/7`: **`60/813` takeovers, `35/813` reversals** (subcritical saddle lowering enables collapse at smaller pulse integrals).
- **Permanent trapping at `q_c = 5/3` (`t_end = 150`):** In `sh = 2` repaired (`t_end = 150`), all `19/19` trapped quadrupole endpoints satisfy `q ≥ 5/3` (`0` with `q < 5/3`); in `sh = 3` repaired, `97/98` satisfy `q ≥ 5/3` and only `1` remains relaxing just below `5/3`. The `25` (`sh = 3` repaired) / `28` (`orig_t150`) trajectories with `q ≥ 5/3` that finish at `−d` all lie in `q ∈ [5/3, 2.058]` with elevated noise `σ ≥ 0.0184`, escaping the shallow saddle barrier during decay.

---

## 3. Theorem 2 — Weighted Lyapunov Potential & Broken Detailed Balance

Multiplying the `d`-drift by `1.4` and the `m`-drift by `q > 0` yields the exact gradient flow `1.4 f_d = −∂_d V`, `q f_m = −∂_m V` with polynomial potential

$$V(d, m; u) = -0.7(1 + 0.4u)d^2 + 0.35\,d^4 - 0.5q(0.6 + u)m^2 + 0.25q\,m^4 + 0.7q\,d^2 m^2.$$

Hence the frozen-`u` deterministic flow decreases `V` monotonically and has no limit cycles. However, the **drift curl** in physical `(d, m)` coordinates is

$$\frac{\partial f_d}{\partial m} - \frac{\partial f_m}{\partial d} = 2(1.4 - q)\,d\,m.$$

Under the isotropic additive noise `σ(dW_d, dW_m)`, exact detailed balance (equilibrium Gibbs density `ρ_eq ∝ exp[−2 V / (1.4 σ²)]`) holds **uniquely on the slice `q = 1.4`**; for all `q ≠ 1.4` the stationary stochastic process is genuinely non-equilibrium (nonzero probability current and Freidlin–Wentzell quasipotential).

At `q = 1.4` and `u = 0`, `U = V/1.4` gives `U(±1, 0) = −0.25` and saddle height `U(0, ±√0.6) = −0.09`, so the exact barrier separating `+1` from `−1` is `ΔU = 0.16` (lower than the origin barrier `0.25`). Even at the largest sampled noise `σ = 0.065`, the Kramers exponent is `−2 ΔU / σ² = −75.74` (`exp(−75.74) ≈ 1.27 × 10⁻³³`). This explains why **`0/4,096` control trajectories reverse or reach `|m| > |d|`** in both the archived and repaired runs.

---

## 4. Theorem 3 — Exact Lag Filter, Dynamical Bifurcation Delay & Seed-Memory Bias

The linear response filter `u̇ = p(t) − u` with `u(0) = 0` has the exact closed-form solution

$$u(t; A, w) = A w \sqrt{\frac{\pi}{2}}\,\exp\!\left(\frac{w^2}{2} - (t - t_p)\right)\left[\operatorname{erf}\!\left(\frac{t - t_p - w^2}{\sqrt{2}\,w}\right) - \operatorname{erf}\!\left(\frac{-t_p - w^2}{\sqrt{2}\,w}\right)\right], \quad t_p = 6.$$

Verified against the `dt = 0.002` forward Euler filter across all four widths (`max |err| ≤ 7.92 × 10⁻⁴`), this yields:

| Shard | `w` | `u_max / A` | `t_peak` | `u_max(A=7.1)` | Supercritical duration (`u > u_d`) | `Γ(A=7.1, w)` | Pre-`t=0` truncation `Φ(−6/w)` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.1` | `0.20104` | `6.180` | `1.42741` | `0.000` | `0.0000` | `0` |
| `1` | `0.3` | `0.44817` | `6.380` | `3.18201` | `1.184` | `0.4201` | `2.75 × 10⁻⁸⁹` |
| `2` | `0.9` | `0.75842` | `6.670` | `5.38477` | `3.410` | `3.0977` | `1.31 × 10⁻¹¹` |
| `3` | `2.7` | `0.94533` | `6.906` | `6.71186` | `9.192` | `11.4586` | **`1.31 × 10⁻²`** |

This explains two non-obvious features of the archive:

1. **Impulsive peak attenuation (`sh = 0`):** Even at maximum amplitude `A = 7.1`, `u_max = 1.4274 < 20/11 = 1.8182`, so **`0/1,024`** trajectories cross the static instability threshold.
2. **Dynamical bifurcation delay (`sh = 1`):** Although **`434/1,024` (42.4%)** trajectories truly cross `u_d = 20/11` (`414` visible after `k % 125` output subsampling, which misses `20` narrow peaks around `t_peak = 6.380`), **`0/1,024` reverse and `0/1,024` reach `|m| > |d|`**. Along the quasi-steady dipole branch `d² ≈ 1 + 0.4u`, the finite-time quadrupole amplification integral
   $$\Gamma(A, w) = \int_{0.44 u(t) > 0.8} \bigl(0.44\,u(t) - 0.8\bigr)\,dt$$
   reaches at most `0.4201` (an amplitude gain of only `e^{0.42} ≈ 1.52×`), far short of the `~ln(d_pk / σ_eff) ≳ 3` e-foldings needed to grow from the OU noise floor `σ_eff = σ / √1.6` to overtake the dipole.
3. **Pre-pulse seed-memory leak (`sh = 3`):** In the archive (`t_0 = 0`), `m_0 = +0.12` decays as `m_0 e^{−0.8 t}`. In `sh = 2`, instability begins near `t_on ≈ 5.15–5.59` (`m_seed ≈ 0.0014–0.0019 < σ_eff`), preserving exact `±m` symmetry (`+m = 30, −m = 30` subsampled and full-step). In `sh = 3`, the broad pulse starts early (`t_on ≈ 2.40–5.39`, median `2.92`), where `m_seed ≈ 0.012–0.018` beats the noise floor — creating a spurious **`+m = 423, −m = 99` (`81.0%` positive; `425/99` full-step)** symmetry breaking and inflating collapse/reversal rates.

---

## 5. Complete Forensic Audit & Repaired Solver (`solve_repaired.cpp`)

**Archive integrity & bit-exact replay:** All 4 gzipped shards (`data/results_0..3.json.gz`, `10,375,627` B compressed / `31,937,586` B raw) match SHA-256 digests in `data/manifest.json` (`0` NaN/Inf, exact sequential seeds, exact `u ≡ 0` controls). Recompiling `submission/solve_original.cpp` with `g++ -O3 -march=native -std=c++17 -fopenmp` reproduces sample replicas (`i = 0, 1`) on all 4 shards with **`max_abs_diff = 0.000e+00`** (bit-exact JSON match).

**Eight concrete bugs/limitations identified in `solve_original.cpp`:**

1. **Pre-`t=0` Gaussian truncation & unrelaxed `m_0 = +0.12` bias (`sh = 3`):** Truncates `1.313%` of pulse area and leaks `m_0 = +0.12` into early onset (`+m/−m = 425/99` archived full-step vs. `229/265` repaired with `t_0 = min(0, 6 − 6w) = −10.2`, eliminating spurious `+m` dominance and reducing `rev` from `391` to `372` and `dom` from `513` to `494` in the repaired stream; `405 → 370` and `524 → 492` when matching per-call `normal_distribution`).
2. **Premature cutoff `t_end = 30` (critical slowing down near `q_c = 5/3`):** Under-counts permanent reversals by `>2×` and leaves unstable `q < 5/3` trajectories falsely labeled as quadrupole-trapped. Extending `t_end: 30 → 150` resolves `sh = 2` from `(+d=977, −d=4, quad=36, trans=7)` to `(+d=987, −d=18, quad=19, trans=0)` and `sh = 3` (`orig_full`) from `(+d=694, −d=87, quad=210, trans=33)` to `(+d=754, −d=166, quad=103, trans=1)`.
3. **Output subsampling (`k % 125 == 0`, `Δt_out = 0.25`):** Misses short reversals and peaks (`sh = 2`: `rev 35 vs. 36`; `sh = 3`: `rev 402 vs. 405`, `dom 522 vs. 524`).
4. **Default 6-digit `ostringstream` precision:** Unlike `arr()` (`setprecision(10)`) and `climate()` (`setprecision(9)`), `dynamo()` leaves default 6-digit formatting, masking the step-0 pulse increment `d_pulse − d_ctrl = dt·0.4·u₁ = 7.637 × 10⁻⁷` on seed `3876003000000`.
5. **Post-step timestamp shift:** `o << "[" << t << "," << d << "," << m << "," << u << "]"` prints **after** stepping `(u, d, m)`, so row `t = 0` holds the state at `t = 0.002` (e.g., `u = 0.000954563` for `sh = 3`, seed `3876003000000`).
6. **Fresh `std::normal_distribution` constructed every call:** Line 8 discards the cached second polar deviate on every Gaussian draw (harmless statistically, doubles uniform consumption, and explains the single-seed realization difference between reused `nd` in `solve_repaired.cpp` and per-call `nd` in `solve_original.cpp` — confirmed identically: per-call `nd` gives `sh = 2: 36/60 (+m=30,−m=30)`, `sh = 3: 405/524 (+m=425,−m=99)`).
7. **`#define REPS 1024` shadows `#ifndef REPS 128`:** Makes `-DREPS=...` unusable.
8. **Missing physical realism:** Equal `O(1)` dipole/quadrupole decay timescales, no `ℓ ≥ 3` multipoles, no Coriolis/MAC balance, no equatorial-symmetry-breaking mechanism (Pétrélis et al., 2009), and broken detailed balance for `q ≠ 1.4`.

**Strong convergence audit (`solve_repaired.cpp`, 32 `A > 4` `sh = 3` trajectories, paired Brownian increments vs. stochastic Heun at `dt = 0.0005`):**

| Integrator | `RMS L₂(t = 30)` | `max L₂(t = 30)` | Terminal class diffs |
|---|---:|---:|---:|
| EM `dt = 0.0040` | `1.778 × 10⁻³` | `9.626 × 10⁻³` | `0/32` |
| EM `dt = 0.0020` (archived) | `1.308 × 10⁻³` | `7.262 × 10⁻³` | `0/32` |
| EM `dt = 0.0010` | `7.215 × 10⁻⁴` | `4.039 × 10⁻³` | `0/32` |
| EM `dt = 0.0005` | `2.530 × 10⁻⁴` | `1.378 × 10⁻³` | `0/32` |

Additive noise confers strong order `1.0`; `dt = 0.002` is numerically reliable for ensemble statistics (and `orig_t30_em` vs. `orig_t30_heun` agrees to `0–1` classification out of `1,024`).

**Subcritical deep-collapse branching ratio (`q ∈ (5/7, 5/3)`, `min|d| < 0.2`, `t_end = 150`):**
- `orig_t150`: `+d = 129`, `−d = 133`, `quad = 1` → `P(d_∞ < 0 | deep collapse) = 0.5076`.
- `repaired_t150`: `+d = 137`, `−d = 102`, `quad = 1` → `P(d_∞ < 0 | deep collapse) = 0.4268` (consistent with `50/50` symmetry breaking upon recovery from the quadrupole saddle).

---

## 6. Connection to Earth Inner-Core Nucleation & Paleomagnetism

We carry published Earth-core parameters directly through the regime boundaries of Theorems 1 and 3:

1. **Supercooled rapid-freezing latent heat burst:** Wilson et al. (2025, *Nat. Rev. Earth Environ.*) summarize that a supercooled central region of radius `r₀ ∈ [250, 700] km` (consistent with the innermost inner core; Wilson et al., 2025, *Nat. Commun.* constrain carbon-alloy supercooling to `250–400 K`) could freeze in *"perhaps only a century"* (`τ_f ≈ 100 yr`). With `ρ_IC = 13,000 kg m⁻³`, `L_H = 750 kJ kg⁻¹`, `k = 70 W m⁻¹ K⁻¹`, and `c_p = 750 J kg⁻¹ K⁻¹`:

   | `r₀` (km) | `V₀ / V_IC,now` | `E_L` (J) | Unbuffered `Q_L(100 yr)` (TW) | `Q_L / 15 TW` | `τ_diff = r₀²/(π²κ)` (Myr) | Buffered `E_L / τ_diff` (TW) |
   |---:|---:|---:|---:|---:|---:|---:|
   | `250` | `0.0086` | `6.38 × 10²⁶` | `2.02 × 10⁵` | `1.35 × 10⁴` | `28.0` | `0.72` |
   | `400` | `0.0352` | `2.61 × 10²⁷` | `8.28 × 10⁵` | `5.52 × 10⁴` | `71.6` | `1.16` |
   | `500` | `0.0687` | `5.11 × 10²⁷` | `1.62 × 10⁶` | `1.08 × 10⁵` | `111.8` | `1.45` |
   | `700` | `0.1884` | `1.40 × 10²⁸` | `4.44 × 10⁶` | `2.96 × 10⁵` | `219.1` | `2.03` |

   Compared against present-day CMB heat loss (`~5–15 TW`, Lay et al., 2008), an **unbuffered** 100-yr burst exceeds secular heat loss by `10⁴–3 × 10⁵×` (driving the outer core far past the local Rossby transition `Ro_ℓ ≈ 0.12` of Christensen & Aubert, 2006; under `Ro_ℓ ∝ p_b^{0.48}` of Aubert et al., 2009, crossing `Ro_ℓ = 0.12` from `Ro_ℓ,0 ∈ [0.02, 0.08]` needs only `p_crit / p₀ ≈ 2.3–41.8`, or `2.7–79.1` for exponent `0.41`). Conversely, **solid-state diffusive buffering** spreads the same latent heat over `τ_diff ≈ 28–219 Myr` at only `0.72–2.03 TW` — comparable to secular core power and comparable to the `~26–35 Myr` Ediacaran–early Cambrian ultra-low-intensity recovery window from `~0.7 × 10²² A m²` (~565 Ma, Bono et al., 2019) to `~3.5 × 10²² A m²` (~532 Ma, Zhou et al., 2022).

2. **Timescale-separation verdict (why `w = τ_f / τ_conv` vs. `w_ohm = τ_f / τ_η` matters):**
   - Relative to the **free dipole ohmic decay time** `τ_η = R_CMB² / (π² η) ∈ [24.4, 73.3] kyr` (`σ_e ∈ [0.5, 1.5] MS m⁻¹`), a `100 yr` burst has `w_ohm ∈ [0.0014, 0.0041] ≪ 1` — deep inside the impulsive-attenuation regime of Theorem 3 (`sh = 0`), where pure ohmic diffusion cannot collapse the dipole during the burst.
   - Relative to the **outer-core circulation time** `τ_conv ∈ [100, 300] yr`, a `100 yr` burst has **`w = τ_f / τ_conv ∈ [0.33, 1.00]`**, straddling the exact dynamical bifurcation-delay transition between `sh = 1` (`w = 0.3`: `0/1,024` collapses despite `434` exact crossings of `u_d`) and `sh = 2` (`w = 0.9`: `60/813` collapses for `q ≥ 5/7`). Thus, on circulation timescales, **integrated driving (`Γ(A, w)`), not instantaneous peak buoyancy alone**, controls whether the pulse strengthens the dipole or triggers multipolar collapse.

3. **Open frontier (`PC-3876` remains open):** Closing `PC-3876` requires time-dependent 3D rotating-MHD spherical-shell dynamo simulations coupling a realistic supercooled freezing boundary condition (mushy-zone latent + compositional buoyancy release; Wilson et al., 2025; Huguet et al., 2018) to low-Ekman dipole–multipole scaling (Clarke et al., 2026; Tassin et al., 2021; Davies et al., 2022; Driscoll, 2016) with resolved `ℓ ≥ 3` multipoles.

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
