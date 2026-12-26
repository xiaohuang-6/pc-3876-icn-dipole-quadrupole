# PC-3876 — Moderate-Ekman 3D MHD Buoyancy-Pulse Suite, Calibrated Two-Mode Test, and Toy-SDE Audit (Partial Result)

Validated 3D rotating-MHD spherical-shell dynamo experiments (`MagIC` 6.3, `E = 10⁻³`, `Pr = 1`, `Pm = 5`), calibrated 2-mode dipole–multipole ODE & impulse-law out-of-sample test, Clarke et al. (2026) Table 3 comparison, audited 4,096-trajectory archive of the bundled illustrative toy SDE (`dynamo()`), repaired C++17 SDE solver, and decoupled Earth-core energy-budget context for Physics Commons **PC-3876** (`PC-003876`: *Earth’s dipole response to rapid freezing after inner-core nucleation*).

> **Status & Scope (rev. 2):** Partial result — `PC-3876` itself remains **open** (Earth's core sits at `E ~ 10⁻¹⁵, Pm ~ 10⁻⁶` with a supercooled inner-core flux boundary condition, far beyond our `E = 10⁻³, Pm = 5` volumetric `Ra(t)` pulse runs). The bundled toy-SDE constants (`0.4, 0.6, 1.4`) and thresholds (`20/11, 5/7, 5/3, q ≤ 0.4`) apply strictly to the toy model, not to Earth. Earlier Earth timescale-separation claims remain withdrawn in full.
>
> **Lineage disclosure:** `submission/solve_original.cpp` is the shared `fam17` wrapper (`MD5: 728136f768250eea38c4b24371fd9538`) also used by `PC-1252`, `PC-1263` (`innercore()`, accepted `#6156`), and `PC-5126`. Line 149 dispatches `pc == 3876` solely to `dynamo(idx)`.

## Key Results

- **3D rotating-MHD buoyancy-pulse suite (`MagIC` 6.3, `submission/magic_pulse.patch`):**
  - Validated against `samples/dynamo_benchmark/reference.out` (`max_abs = 0.000e+00`), **Christensen et al. (2001) Case 1** (`E_kin/V = 30.7522` vs. `30.773` [`0.068%`], `E_mag/V = 626.7644` vs. `626.41` [`0.057%`]), and constant-pulse equivalence (`rel_ekin = 2.727e-3`, `rel_modes = 1.313e-4`).
  - Steady `Ra` sweep (`1.0e5–6.0e5`): axial dipole `|b_1^0|` falls monotonically (`3.128 → 1.264`), `DipCMB` collapses (`0.7620 → 0.1286`), `f_Qfam` rises (`0.0000 → 0.3191`), `f_hi (ℓ ≥ 4)` rises (`0.2228 → 0.7908`) as `Ro_ℓ: 0.0131 → 0.1430` and `M: 20.44 → 0.72` — matching fixed-`(E, Pm)` `Ra_F` jumps in **Clarke et al. (2026) Table 3** down to `E = 2 × 10⁻⁶`.
  - **Joint `(A, w)` impulse collapse (`J = A w √(2π)`):** Across `13` Gaussian pulse runs from chaotic dipolar `ra200k` (`τ_conv = 0.0611 τ_ν`, `τ_dip = 1.199 τ_ν`, `τ_η = 5.0 τ_ν`), `J = 0.451` gives `DipCMB_min = 0.138 vs. 0.138` (`3×` in `A, w`), `J = 1.13–1.20` (4 runs spanning `8×` in `A`, `7.5×` in `w`, down to `w = 0.98 τ_conv`) collapses `min|b_1^0|` to `1.029–1.231` and `DipCMB_min` to `0.069–0.142`, and `J = 2.82` (`p_w45_A2p5`) collapses `Edax_cmb` `128×` (`2,079 → 16.3`, `|b_1^0|: 2.865 → 0.254`).
  - **Blind out-of-sample test (`n = 5` held-out runs):** Impulse power-law `ln(|b_1^0|_min/|b_1^0|_0) = −0.8887 J^{0.5481}` gives `RMSE = 0.2793`; calibrated 2-mode dipole–multipole ODE (`τ_u = 0.030`, `r_d = 1.103`, `c_du = −0.359`, `q = 1.829`, `r_m = 20.0`, `c_mu = 0.397`, `c_md = 0.0`, `c_mu − c_md c_du = +0.397 > 0`) gives `RMSE = 0.3066` (`RMSE_DipCMB = 0.0772`) and beats the `J`-only law on the broad pulse `p_w45_A0p5` (`+4.7%` vs. `−27.7%`).
- **Revision-2 toy-SDE corrections:** Noisy subthreshold Regime-II test (`q = 0.5, σ = 0.065, u = 0.95 u_q = 6.65, t_end = 100, N = 400`: `dom = 400/400, rev = 276/400`); lagged-`d` transient gain (`w = 0.3, A = 7.1`: `Γ_qs = 0.4201 → 1.522×` vs. `Γ_dyn = 0.7924 → 2.209×`); fixed `w = 0.002 → 0.3` span to `~2.2 decades`.
- **Complete 4,096-trajectory audit & 8 repaired bugs:** Same bit-exact replay, `t_0 = −10.2` bias fix, `t_end = 150/500` resolution, strong convergence vs. stochastic Heun, and decoupled Earth-core latent-heat budget.

## Reproduce

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh --tamper-check
```

`verify.py` uses pure Python 3 standard library only, independently re-integrates the calibrated 2-mode ODE and lagged-`d` `Γ_dyn`, checks all 4,096 archived trajectories, and passes `20/20` fail-closed tamper tests. To reproduce the 3D MHD runs, apply `submission/magic_pulse.patch` to `MagIC` commit `d5e0aa55c9a5773205ac1fbff04902c667c9553b` and run decks matching `submission/magic_input_example.nml`.

## Repository Contents

- `proof.md` — full derivations, 3D MHD tables, blind out-of-sample test, toy-SDE audit, rev. 1–2 corrections, and verified references
- `verify.py`, `verify.sh`, `check_output.txt` — deterministic pure-stdlib verifier (`20/20` fail-closed tamper tests)
- `submission/magic_pulse.patch`, `submission/magic_input_example.nml` — exact 4-file MagIC 6.3 buoyancy-pulse patch and example deck
- `submission/solve_original.cpp`, `submission/solve_repaired.cpp`, `submission/problem.json`
- `data/magic_dynamo_summary.json` — compact deterministic summary + `Δt = 0.02` time series for all 22 MagIC runs & Clarke et al. (2026) Table 3
- `data/results_0.json.gz`–`data/results_3.json.gz` — all 4 archived toy-SDE shards (`4,096` trajectories)
- `data/repaired_stats.json`, `data/manifest.json`, `log.md`, `LICENSE`
