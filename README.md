# PC-2632 — Forensic Audit, Rigorous Bounds, Hartmann MHD & Stability Analysis for Liquid-Metal Divertor Screening

**Problem:** [PC-002632 · Stable liquid-metal divertor operation at fusion-plant heat loads](https://openrsi.foundation/openrsi-physics/#commons/p/PC-002632)  
**Claim type:** **Partial result** (does **not** establish a reactor-qualified liquid-metal divertor operating window, substrate corrosion lifetime, plasma contamination tolerance, or tritium inventory balance; the full open problem remains unresolved).

## Summary of Key Findings

Auditing all **8,192 archived realizations** (`archive/results_0..3.json.gz`, 4 shards × 2,048 runs, `failed = 0`, 18.87 billion cell-steps) against an exact C++17 replay (`src/solve_fixed.cpp`), grid/scheme convergence, physics ablations (21 variants × 8,192 runs including isolated one-change-at-a-time controls and unrescaled Hartmann MHD runs), and four SymPy / 80-dps `python-flint` (Arb) / `mpmath` certified theorems (`proof.md`) reveals **five concrete defects/omissions and one important $B$-dependent inlet modeling choice** in `archive/solve.cpp` (`film()`):

| Defect / Finding | Quantitative Evidence | Impact on Screening Interpretation |
|---|---|---|
| **Artificial `0.1*h` evaporation clamp forbids dry-out** (Thm. 1.2–1.3) | $x_{\mathrm{dry}}(2.1, 0.7, 0.1) = 2.724521 > 1 \implies h(x,t) \ge 0.597439$ (cont.) / $0.598456$ (disc. $N=96$); `0 / 8,192` violations (min margin `+0.085824`) | Guarantees $h \ge 0.597$ (ruling out dry-out), though it does **not** force the larger archived `minFilm >= 0.831865`; separately, removing the cap lowers `c=7` `minFilm_min` to `0.576261` |
| **Clamp-induced $31/11$ thermal slope jump** (Thm. 2.2) | `818 / 8,192` runs (`165,547,443` cell-steps; `439 / 1,024 = 42.9%` of `c=7`) hit `0.1*h`; `0` hit `exp(8)` (`T = 2.6`) | Removing the cap (`c=7`) drops `peakT_max` `2.495551 -> 2.053358` (−17.7%) while deepening `minFilm_min` `0.831827 -> 0.576261` (2.52× thinner) |
| **Missing vapor shielding** (Thm. 2.4) | Adding $Q_{\mathrm{net}} = Q/(1 + \gamma_s \mathcal{E})$ (`c=7`, $\gamma_s = 20$, unclamped, cell-centered) cuts `peakT_max` to `1.548654` and restores `minFilm_min` to `0.935313` | Fixed-$Q$ runs omit the dominant self-regulating shield observed in EAST (`10.1088/2058-6272/ac6650`) and SOLPS-ITER (`arXiv:2103.14135`) |
| **$B$-dependent inlet modeling choice & simplified MHD flux** (Thm. 3) | `f[0] = d/(1+B^2)` equals the model's own flux $dh^2/(h+B^2)$ at $h = 1$ (a consistent inlet condition, **not** a bug, though it makes supply depend on $B$, up to `5.41x`, driving `corr(B, peakT) = +0.9557` and `corr(f0, peakT) = -0.9389`). Fixing **only** `f0` at $B=1.1$ (`const_f0_only_left`) creates an inlet/bulk transport mismatch and cuts `c=7` `peakT_max` `2.495966 -> 2.035717` (−18.4%) while dropping `minFilm_min` `0.831865 -> 0.434130` (mean `peakT` rises `+4.4%`); also setting bulk `B=1.1` gives `1.705108` (−31.7%) clamped / `1.694715` (−32.1%) in multi-change `const_flux` | `f = dh^2/(h+B^2)` misses both insulating ($h^2/B$) and conducting ($h/B^2$ large-$\mathrm{Ha}$; $h^3$ as $h\to 0$) Hartmann laws and 2D MIFILM thinning (`arXiv:2505.08512`) |
| **Snapshot hides transient depletion troughs & negative-$T$ pathology** (Thm. 1.4) | `1,839 / 8,192` (`22.45%`) final `depth` vectors are non-monotone; `1,749 / 8,192` (`21.35%`) have `argmin(depth) != 95`; `max(h[95] - minFilm) = 0.060024`; at $Q=0, T_{\mathrm{in}}=0$, $T$ hits `-8.1689e-5` | End-of-run `depth` snapshot understates maximum thinning; non-vanishing $\mathcal{E}(0) = 3.37\times 10^{-5}$ breaks $T \ge 0$ |
| **Unexploited exact Common Random Numbers (CRN)** | `seed = 1000003*2632 + rep` shared identically across `c=0..7` (`max|dB| = 0`, `max|dd| = 0`) | Paired pulse contrasts (`b=1` vs. `b=0`) achieve up to **10.83× SE reduction (117.2× variance reduction)** on `peakT` ($a=2$) |

## Exact Archive Reproduction & Convergence

- **Row-by-row replay (`data/replay_rows.tsv.gz`):** All `8,192 / 8,192` archived rows agree with `src/solve_fixed.cpp` to `max_rel = 4.942e-09` (exact `setprecision(9)` rounding), with discrete conservation `max|mass_err| = 1.423e-11` and `max|energy_err| = 4.778e-12`.
- **Refinement study (`data/convergence.json`, `c=7, rep=448`):** Spatial upwind error dominates at $O(\Delta x)$ (`evaporated` ratio `1.989`, order `0.992` on `N = 192, 384, 768`; `peakT` shifts from `2.495966` at `N=96` to `2.517575` at `N=768`, `+0.02161`). Left-face `i*dx` vs. cell-center `(i+0.5)*dx` shifts `peakT` by `4.15e-4` at `N=96`; SSPRK2 vs. Forward Euler shifts `peakT` by only `8.09e-5`.

## Physics Ablation Table (`case 7`, $a=3, b=1$, 1,024 CRN replicates; changes vs. `archive/solve.cpp` listed explicitly)

| Variant | Changes vs. `archive/solve.cpp` | $\gamma_s$ | `minFilm` mean | `minFilm` min | `peakT` mean | `peakT` max | `evap` mean | Dry-outs |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `orig_left_face` | None (exact archive baseline) | 0 | 0.955577 | 0.831865 | 1.546819 | 2.495966 | 0.302690 | 0 |
| `orig_cell_center` | Cell-center `x` only | 0 | 0.955517 | 0.831827 | 1.547208 | 2.495551 | 0.303345 | 0 |
| `const_f0_only_left` | **`f0` fixed at $B=1.1$ only** | 0 | 0.828931 | 0.434130 | 1.614947 | 2.035717 | 0.204258 | 0 |
| `bulk_B1p1_only_left` | **Bulk $B=1.1$ only** | 0 | 0.851820 | 0.505171 | 1.609165 | 2.669542 | 0.258788 | 0 |
| `const_f0_bulk_B1p1_left` | `f0` + bulk $B=1.1$ (clamped, left-face) | 0 | 0.972417 | 0.940186 | 1.493608 | 1.705108 | 0.197833 | 0 |
| `unclamped_only_left` | **No cap only** (implicit source split) | 0 | 0.930260 | 0.576453 | 1.508834 | 2.053042 | 0.381608 | 0 |
| `unclamped_exp` | No cap + cell-center | 0 | 0.930173 | 0.576261 | 1.509172 | 2.053358 | 0.382382 | 0 |
| `const_f0_only_unclamped_cc` | `f0` fixed at $B=1.1$ + no cap + cell-center | 0 | 0.822633 | 0.391488 | 1.601368 | 1.915130 | 0.211772 | 0 |
| `const_flux` *(multi-change)* | `f0` + bulk $B=1.1$ + no cap + cell-center | 0 | 0.972060 | 0.934400 | 1.493351 | 1.694715 | 0.198892 | 0 |
| `shield_exp` | No cap + cell-center + shielding | 1 | 0.948180 | 0.730201 | 1.470840 | 1.911433 | 0.311286 | 0 |
| `shield_exp` | No cap + cell-center + shielding | 5 | 0.968018 | 0.858559 | 1.402768 | 1.740547 | 0.213742 | 0 |
| `shield_exp` | No cap + cell-center + shielding | 10 | 0.976123 | 0.902325 | 1.357491 | 1.648492 | 0.168170 | 0 |
| `shield_exp` | No cap + cell-center + shielding | 20 | 0.982900 | 0.935313 | 1.301941 | 1.548654 | 0.127116 | 0 |
| `arrhenius` ($B_v = 5.5$) | Arrhenius + no cap + cell-center | 0 | 0.975446 | 0.885705 | 1.567332 | 2.533341 | 0.174206 | 0 |
| `arrhenius` ($B_v = 5.5$) | Arrhenius + no cap + cell-center + shielding | 5 | 0.980193 | 0.917844 | 1.480502 | 2.155246 | 0.145863 | 0 |
| `hartmann_insul` ($c_w=0$) | `f0`($B=1.1$) + **$\mathrm{Ha}=2Bh$** + **`drive_h` reset** ($f_{\mathrm{MHD}}(1)=f_0$) + no cap + cc | 0 | 0.982293 | 0.953698 | 1.493192 | 1.694087 | 0.198886 | 0 |
| `hartmann_cond` ($c_w=\infty$) | `f0`($B=1.1$) + **$\mathrm{Ha}=2Bh$** + **`drive_h` reset** ($f_{\mathrm{MHD}}(1)=f_0$) + no cap + cc | 0 | 0.975199 | 0.927422 | 1.493306 | 1.694242 | 0.198891 | 0 |
| `hartmann_insul_unrescaled_f0B1p1` | `f0`($B=1.1$) + $\mathrm{Ha}=2Bh$, **no `drive_h` reset** (`drive_h=d`) + no cap + cc | 0 | 0.808839 | 0.737391 | 1.532721 | 1.736004 | 0.205666 | 0 |
| `hartmann_cond_unrescaled_f0B1p1` | `f0`($B=1.1$) + $\mathrm{Ha}=2Bh$, **no `drive_h` reset** (`drive_h=d`) + no cap + cc | 0 | 0.851100 | 0.367224 | 1.655602 | 2.077955 | 0.224389 | 0 |
| `hartmann_insul_self_f0` | Own $f_{\mathrm{MHD}}(1,B,d)$ + $\mathrm{Ha}=2Bh$, **no `drive_h` reset** + no cap + cc | 0 | 0.996660 | 0.978850 | 1.178220 | 1.533670 | 0.052034 | 0 |
| `hartmann_cond_self_f0` | Own $f_{\mathrm{MHD}}(1,B,d)$ + $\mathrm{Ha}=2Bh$, **no `drive_h` reset** + no cap + cc | 0 | 0.849539 | 0.067524 | 1.628103 | 2.105064 | 0.610525 | 0 |

## CRN Paired Pulse Contrasts ($b=1$ minus $b=0$, $n = 1{,}024$ pairs)

| $a$ | $Q_0$ | $\Delta$`minFilm` (paired SE) | $\Delta$`peakT` (paired SE) | `peakT` SE red. | `peakT` var. red. | $\Delta$`evap` (paired SE) |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0.50 | −0.000190 (±0.000006) | +0.097569 (±0.000630) | 7.41× | 54.9× | +0.001415 (±0.000030) |
| 1 | 0.85 | −0.001896 (±0.000082) | +0.163294 (±0.001026) | 8.62× | 74.3× | +0.011143 (±0.000371) |
| 2 | 1.20 | −0.011691 (±0.000471) | +0.222025 (±0.001151) | **10.83×** | **117.2×** | +0.066352 (±0.002439) |
| 3 | 1.55 | −0.018982 (±0.000456) | +0.288397 (±0.001956) | 8.09× | 65.4× | +0.156932 (±0.004171) |

## Four Certified Theorems (`proof.md`, `src/certify_theorems.py`)

1. **Theorem 1:** Strict flux monotonicity/convexity, wave-speed ratio $c/u \in (1, 2)$, exact dry-out potential $\Phi_B(h) = \ln(h+B^2) - B^2/(h+B^2)$ and finite-distance $x_{\mathrm{dry}} \ge 2.724521 > 1$, discrete monotone comparison lower bound $h_i^n \ge h_{95}^{\mathrm{sat}} \ge 0.598456$, global telescoping balances, and negative-$T$ pathology witness.
2. **Theorem 2:** Exact Lambert-$W_0$ equilibrium (residual $\le 2.11\times 10^{-81}$), exact $31/11$ slope-jump runaway at $T_{\mathrm{clamp}}(1) = 1.599146$, strict unclamped wet-coverage lower bound $Q_{\mathrm{dry}}^{\mathrm{eq}}$ (confirmed 5/5 against bisected 1D dry-out thresholds), and exact vapor-shielding fixed-point uniqueness, attenuation, and logarithmic clamping ($T_* / T_{\mathrm{asym}} = 0.999999999016$ at $Q_0 = 10^{16}$), plus Hertz–Knudsen Arrhenius monotonicity domain $T < 2B_v$.
3. **Theorem 3:** Exact open-channel Hartmann MHD velocity and flux law $f_{\mathrm{MHD}}(h; B, c_w)$ verified identically in SymPy (ODE, BCs, mean velocity, circuit closure), exact $\mathrm{Ha} \to 0$ expansion $1 - \frac{6c_w+1}{15(c_w+1)}\mathrm{Ha}^2$, exact flux ratio $\mathrm{Ha}\coth\mathrm{Ha}$, exact finite-distance dry-out for all finite $B$ and $c_w \in [0,\infty]$ (since $\mathrm{Ha} \propto h \implies f_{\mathrm{MHD}} \sim h^3$ as $h \to 0$; exponential decay holds only in the large-$\mathrm{Ha}$ approximation), and direct comparison with `arXiv:2505.08512` GaInSn parameters.
4. **Theorem 4:** Exact MHD-damped Rayleigh–Taylor dispersion and capillary pore stabilization (`OLMAT` 30 µm pore vs. `MIFILM` 500 µm spacing vs. 10 mm unpinned slot), Kelvin–Helmholtz shear threshold, exact closed-form hydrostatic Marangoni dry-patch law $\Delta T_{\mathrm{dry}}^{\mathrm{Ma}} = \rho g h_0^2/(3|\gamma_T|)$ verified against full nonlinear capillary-Marangoni BVP (`solve_bvp`), and Cassie–Baxter check plus three editorial typos noted in `arXiv:2505.08512`.

## Repository Layout & Reproduction

- `archive/` — Lossless `gzip -9 -n` copies of `results_0..3.json` plus original `solve.cpp`, `README.md`, and `problem.json` (original batch submission script omitted to avoid cluster account/path metadata; production run parameters were `128` OpenMP threads, `RUNS=2048` per shard, array `0-3`, deadline `3300 s`, compiled with `g++ -O3 -march=znver3 -std=c++17 -fopenmp`).
- `src/solve_fixed.cpp` — Upgraded C++17 + OpenMP solver (cell-centered optional, exact audit replay, SSPRK2, positivity-preserving implicit source split for unclamped/shielded/Arrhenius evaporation, exact Hartmann MHD flux, negative-$T$ and dry-out witnesses).
- `src/analyze_archive.py` — Standalone audit of `archive/results_0..3.json.gz`.
- `src/certify_theorems.py` — Live SymPy + 80-dps `python-flint` (Arb) / `mpmath` + `solve_bvp` certification for Theorems 1–4.
- `data/` — `archive_manifest.json`, `archive_audit.json`, `replay_audit.json`, `replay_rows.tsv.gz`, `convergence.json`, `ablation.json`, `witnesses.json`, `theorem_certs.json`.
- `proof.md`, `log.md`, `summary.json`, `manifest.json`, `check_output.txt`, `trace/events.jsonl`.

Reproduce all verification gates (requires Python 3 with `numpy`, `scipy`, `mpmath`, `sympy`, `python-flint`, and `g++` with OpenMP):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh | diff -u check_output.txt -
```

## License

Text and data: CC BY 4.0. Code: Apache-2.0.
