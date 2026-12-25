# PC-3876 — Illustrative Dipole–Quadrupole Toy SDE: Bifurcation, (A, w) Delay Law, and Repaired Audit (Partial Result)

Audited archive, exact toy-model bifurcation/quasipotential/delay theorems, `(A, w)` takeover-boundary sweep, repaired C++17 SDE solver, and decoupled background Earth-core energy-budget context for Physics Commons **PC-3876** (`PC-003876`: *Earth’s dipole response to rapid freezing after inner-core nucleation*).

> **Status & Scope (rev. 1):** Partial result — `PC-3876` itself remains **open** (requires 3D rotating-MHD spherical-shell dynamo runs coupled to a supercooled freezing boundary condition with resolved `ℓ ≥ 3` multipoles). All ODE coefficients (`0.4`, `0.6`, `1.4`), initial conditions `(1, 0.12, 0)`, pulse center `t_p = 6`, and sampled ranges (`A ∈ [0.1, 7.1]`, `q ∈ [0.35, 2.15]`, `σ ∈ [0.005, 0.065]`, `w ∈ {0.1, 0.3, 0.9, 2.7}`) in `dynamo()` are **illustrative toy-model choices**, not derived from dynamo theory or simulations. Accordingly, **`u_d = 20/11`, `q_h = 5/7`, `q_c = 5/3`, `q ≤ 0.4`, and `Γ(A, w)` apply solely to this toy model and are NOT criteria for Earth’s dipole.**
>
> **Revision-1 withdrawal:** Previous claims mapping a 100-yr freezing burst onto `w ∈ [0.33, 1.00]` (`sh = 1` to `sh = 2`) or claiming it cannot collapse the dipole in ohmic units (`w_ohm ∈ [0.0014, 0.0041] ≪ 1`) are **withdrawn in full** (no physical-to-`A` mapping, two inconsistent time units, and the collapse boundary depends jointly on `(A, w)` via `Γ(A, w)` — see `proof.md` §6).
>
> **Lineage disclosure:** `submission/solve_original.cpp` is the shared `fam17` multi-problem wrapper (`MD5: 728136f768250eea38c4b24371fd9538`) also used by `PC-1252`, `PC-1263` (`innercore()`, accepted partial result `#6156`), and `PC-5126`. Line 149 dispatches `pc == 3876` solely to `dynamo(idx)` (lines 105–121).

## Key Results (Illustrative Toy Model)

- **Exact phase-portrait partition (toy model only):** `u_d = 20/11`, codimension-2 point `(q_h, u_d) = (5/7, 20/11)`, permanent post-pulse quadrupole trapping boundary `q_c = 5/3`, and collapse-immune mixed-mode regime `q ≤ 0.4` (`0/31` archived reversals; `0/130` repaired; `0/12` across every point in the high-`A` sweep up to `A = 10,000`).
- **Non-equilibrium structure & Kramers barrier (toy model only):** Exact weighted potential `V(d, m; u)` with drift curl `2(1.4 − q) d m` — detailed balance holds uniquely at `q = 1.4` (`ΔU = 0.16`, `exp(−2ΔU/σ²) ≤ 1.27 × 10⁻³³` at `σ ≤ 0.065`, explaining `0/4,096` control reversals).
- **Exact lag filter & joint `(A, w)` dynamical delay (toy model only):** Closed-form `erf` solution explains the archived `A ≤ 7.1` box — `sh = 0` (`w = 0.1, A ≤ 7.1`: `u_max ≤ 1.4274 < 20/11`, `0/1,024` crossings) and `sh = 1` (`w = 0.3, A ≤ 7.1`: `434/1,024` exact crossings of `u_d`, `414` visible under `k%125` subsampling, yet `0/1,024` reverse because `Γ ≤ 0.4201`). **Beyond `A = 7.1`**, raising `A` triggers takeover at *every* tested width: `w = 0.3` gives `0/400` (`A = 7.1`), `73/400` (`A = 15`), `388/400` (`A = 30`), `400/400` (`A = 50`); `w = 0.002` gives `0/400` (`A ≤ 1,000`), `53/400` (`A = 2,000`), `392/400` (`A = 5,000`), `400/400` (`A = 10,000`), matching the impulsive asymptotic `Γ_imp(J) = 0.44(J − u_d) − 0.8 ln(J/u_d)` with `J = A w √(2π)`.
- **8 concrete bugs/limitations audited & repaired:** Including `t_0 = 0` Gaussian truncation + `m_0 = +0.12` memory leak in `sh = 3` (`+m/−m = 425/99 → 229/265` repaired; `425/99 → 242/250` with per-call `normal_distribution`), `t_end = 30` cutoff hiding `>2×` permanent reversals (and leaving `sh = 3, i = 806` at `q = 1.6282` still relaxing until `t = 500`), `k%125` subsampling, 6-digit default precision, post-step timestamp shift, per-call `std::normal_distribution`, `#define REPS` shadowing, and strong-convergence audit vs. stochastic Heun (`dt = 0.0005`).
- **Decoupled background Earth-core energy budget:** Published-parameter latent heat of `r₀ ∈ [250, 700] km` gives `Q_L(100 yr) = 2.02 × 10⁵–4.44 × 10⁶ TW` (unbuffered) vs. `0.72–2.03 TW` over `τ_diff = 28.0–219.1 Myr` (solid-state diffusion). Provided solely as physical context — **not** mapped into the toy model.

## Reproduce

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh --tamper-check
```

`verify.py` uses pure Python 3 standard library only, writes no `.pyc` files, and matches `check_output.txt` byte-for-byte (`15/15` fail-closed tamper tests).

## Repository Contents

- `proof.md` — toy-model derivations, full audit tables, `(A, w)` sweep, revision-1 withdrawal, decoupled Earth-core energy budget, and API-verified references
- `verify.py`, `verify.sh`, `check_output.txt` — deterministic pure-stdlib verifier (`15/15` fail-closed tamper tests)
- `submission/solve_original.cpp` — unmodified archived `fam17` source (`pc == 3876 → dynamo()`)
- `submission/solve_repaired.cpp` — repaired C++17 solver (17-digit precision, pre-step timestamps, `t_0 = min(0, 6−6w)`, `t_end = 150`, Heun mode, per-call `nd` replay, slow-relaxation check, `(A, w)` sweep)
- `submission/problem.json` — archived problem specification
- `data/results_0.json.gz`–`data/results_3.json.gz` — all 4 deterministic `gzip -9 -n` archived production shards (`4,096` trajectories)
- `data/repaired_stats.json` — repaired full-step ensemble, Heun, strong-convergence, per-call `nd` replay, slow-relaxation, and `(A, w)` sweep outputs
- `data/manifest.json` — SHA-256 digests of raw/compressed shards and code artifacts
- `log.md` — dated audit log
- `LICENSE` — Apache-2.0 (text and data under CC BY 4.0)
