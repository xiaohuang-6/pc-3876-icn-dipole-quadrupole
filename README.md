# PC-3876 — Dipole–Quadrupole Response to Rapid Inner-Core Freezing (Partial Result)

Audited archive, exact bifurcation/quasipotential/delay theorems, repaired C++17 SDE solver, and Earth-core scaling analysis for Physics Commons **PC-3876** (`PC-003876`: *Earth’s dipole response to rapid freezing after inner-core nucleation*).

> **Status:** Partial result — `PC-3876` itself remains **open** (requires 3D rotating-MHD spherical-shell dynamo runs coupled to a supercooled freezing boundary condition).
>
> **Lineage disclosure:** `submission/solve_original.cpp` is the shared `fam17` multi-problem wrapper (`MD5: 728136f768250eea38c4b24371fd9538`) also used by `PC-1252`, `PC-1263` (`innercore()`, accepted partial result `#6156`), and `PC-5126`. Line 149 dispatches `pc == 3876` solely to `dynamo(idx)` (lines 105–121).

## Key Results

- **Exact phase-portrait partition:** `u_d = 20/11`, codimension-2 point `(q_h, u_d) = (5/7, 20/11)`, permanent post-pulse quadrupole trapping boundary `q_c = 5/3`, and collapse-immune mixed-mode regime `q ≤ 0.4` (`0/31` archived reversals; `0/130` repaired).
- **Non-equilibrium structure & Kramers barrier:** Exact weighted potential `V(d, m; u)` with drift curl `2(1.4 − q) d m` — detailed balance holds uniquely at `q = 1.4` (`ΔU = 0.16`, `exp(−2ΔU/σ²) ≤ 1.27 × 10⁻³³` at `σ ≤ 0.065`, explaining `0/4,096` control reversals).
- **Exact lag filter & dynamical delay:** Closed-form `erf` solution explains both `sh = 0` (`w = 0.1`: `u_max ≤ 1.4274 < 20/11`, `0/1,024` crossings) and `sh = 1` (`w = 0.3`: `434/1,024` exact crossings of `u_d`, `414` visible under `k%125` subsampling, yet `0/1,024` reverse because `Γ ≤ 0.4201`).
- **8 concrete bugs/limitations audited & repaired:** Including `t_0 = 0` Gaussian truncation + `m_0 = +0.12` memory leak in `sh = 3` (`+m/−m = 425/99` → `229/265` repaired), `t_end = 30` cutoff hiding `>2×` permanent reversals, `k%125` subsampling, 6-digit default precision, post-step timestamp shift, per-call `std::normal_distribution`, `#define REPS` shadowing, and strong-convergence audit vs. stochastic Heun (`dt = 0.0005`).
- **Earth-core bridge:** Unbuffered 100-yr freezing of `r₀ ∈ [250, 700] km` releases `2.0 × 10⁵–4.4 × 10⁶ TW` (`10⁴–3 × 10⁵×` secular CMB heat loss, far above `Ro_ℓ = 0.12`), whereas solid-state diffusion spreads it over `28–219 Myr` at `0.72–2.03 TW`; `w_ohm ∈ [0.0014, 0.0041]` vs. `w = τ_f/τ_conv ∈ [0.33, 1.00]`.

## Reproduce

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh --tamper-check
```

`verify.py` uses pure Python 3 standard library only (tested on Python 3.6.15), writes no `.pyc` files, and matches `check_output.txt` byte-for-byte.

## Repository Contents

- `proof.md` — derivations, full audit tables, Earth-core scaling, and API-verified references
- `verify.py`, `verify.sh`, `check_output.txt` — deterministic pure-stdlib verifier (`10/10` fail-closed tamper tests)
- `submission/solve_original.cpp` — unmodified archived `fam17` source (`pc == 3876 → dynamo()`)
- `submission/solve_repaired.cpp` — repaired C++17 solver (17-digit precision, pre-step timestamps, `t_0 = min(0, 6−6w)`, `t_end = 150`, Heun mode)
- `submission/problem.json` — archived problem specification
- `data/results_0.json.gz`–`data/results_3.json.gz` — all 4 deterministic `gzip -9 -n` archived production shards (`4,096` trajectories)
- `data/repaired_stats.json` — repaired full-step ensemble, Heun, and strong-convergence outputs
- `data/manifest.json` — SHA-256 digests of raw/compressed shards and code artifacts
- `log.md` — dated audit log
- `LICENSE` — Apache-2.0 (text and data under CC BY 4.0)
