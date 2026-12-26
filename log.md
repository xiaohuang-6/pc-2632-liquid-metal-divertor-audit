# Research and Verification Log — PC-2632

All timestamps are UTC on 2026-12-25/26. Cluster-private identifiers (accounts, absolute scratch paths, hostnames, usernames) are omitted.

## 1. Intake and Duplicate Check
- Inspected precomputed 4-shard archive (`results_0..3.json`, 2,048 rows each, `failed = 0`, 8,192 total rows), `problem.json`, `README.md`, and `solve.cpp` (lines 73–91, `film()`).
- Verified zero existing solution issues authored by `xiaohuang-6` for `PC-2632` / `PC-002632` on `OpenRSI-Foundation/physics-commons` (`--state all`; issue `#2632` is an unrelated review of `PC-273`).

## 2. Primary-Source Verification
- Downloaded and checked HTTP 200 for both DOE Fusion Science and Technology Roadmap PDFs (Oct 2025, 11.6 MB; June 2026, 3.6 MB).
- Queried Crossref API directly for `10.1016/j.nme.2017.01.017`, `10.1088/2058-6272/ac6650`, `10.1007/s10894-023-00373-9`, and `10.1007/s10894-025-00474-7`, and OSTI API for `10.1088/2058-6272/ac6650`.
- Downloaded and read directly the full LaTeX sources of `arXiv:2505.08512` (Wang et al. 2025, MIFILM GaInSn experiments up to 1.61 T) and `arXiv:2103.14135` (Emdee et al. 2021, NSTX-U SOLPS-ITER lithium vapor box). Noted exact verified figures and minor upstream editorial typos transparently.

## 3. HPC Replay, Convergence, Ablation & Witness Runs
- Compiled `src/solve_fixed.cpp` cleanly with `g++ 14.3.0 -O3 -march=znver3 -std=c++17 -fopenmp -Wall -Wextra` (zero warnings).
- Ran `solve_fixed all` on a single 128-core CPU compute allocation (interactive CPU queue, ~4 min walltime, 128 OpenMP threads):
  - Full 8,192-row exact replay (`replay_audit.json`, `replay_rows.tsv.gz`): `max_rel = 4.942e-09` vs. archive, `max|mass_err| = 1.423e-11`, `max|energy_err| = 4.778e-12`, `165,547,443` cell-steps and `818` runs hitting the `0.1*h` clamp, `0` hitting `exp(8)`, `0` dry-out lower-bound violations.
  - Grid/time refinement (`convergence.json`): 4 probe runs × 5 levels (`N = 48..768`), comparing original left-face Forward Euler, cell-centered Forward Euler, and cell-centered SSPRK2 (`N <= 384`).
  - Controlled single-change ablation (`ablation.json`): 11 variants × 8,192 CRN runs (positivity-preserving implicit source split for unclamped exponential, vapor shielding $\gamma_s \in \{1,5,10,20\}$, Hertz–Knudsen Arrhenius $B_v = 5.5$ with $\gamma_s \in \{0,5\}$, decoupled constant inlet flux, and exact Theorem 3 insulating/conducting Hartmann fluxes).
  - Witnesses (`witnesses.json`): confirmed exact negative-$T$ pathology (`-8.1689e-5` at $Q=0, T_{\mathrm{in}}=0$) and verified `Q_dry_num > Q_dry_eq` on 5 `(B, d)` pairs via bisection at `N = 192`.
- Cancelled one redundant queued batch job so zero duplicate allocations ran.

## 4. Analytical Corrections Caught During Certification
1. **Hertz–Knudsen Arrhenius turning point:** Initial bisection over $T \in [0.1, 20]$ caught that $\mathcal{E}_{\mathrm{HK}}(T) = A T^{-1/2} e^{-B_v/T}$ peaks at $T = 2B_v = 11.0$ ($Q_0^{\max} = 13.766$ at $\gamma_s = 5$), so Theorem 2.4 now cleanly separates unbounded exponential logarithmic clamping ($Q_0 \to 10^{16}$, ratio `0.999999999016`) from the monotone physical Arrhenius interval $(0, 2B_v)$.
2. **Insulating-to-conducting Hartmann ratio:** Initial draft checked $\mathrm{Ha}\tanh\mathrm{Ha} - 1$; Arb 80-dps verification immediately confirmed the exact ratio is $1/G(\mathrm{Ha}) = \mathrm{Ha}\coth\mathrm{Ha}$ (exact identity verified in SymPy and Arb across $\mathrm{Ha} = 0.1..130$).
3. **Uniform-heat dry-out threshold:** Distinguished the strict zero-advection equilibrium lower bound $Q_{\mathrm{dry}}^{\mathrm{eq}} = \kappa T_{\mathrm{dry}}^{\mathrm{eq}} + L f_0$ from the full 1D convective threshold $Q_{\mathrm{dry}}^{\mathrm{num}} > Q_{\mathrm{dry}}^{\mathrm{eq}}$ (since cold inlet fluid at $T_{\mathrm{in}} = 0.2$ adds sensible cooling).
4. **Unused SymPy unpack typo:** Fixed `Tfun` unpack typo in the final portable `src/certify_theorems.py`; all 4 theorems now certify cleanly in ~12 s single-core.

## 5. Verification Gates
- `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` × 2: byte-identical to `check_output.txt` (recorded pre-commit).
- Tamper suite: 14 isolated corruption tests executed pre-commit; all 14/14 rejected (see submission issue for live summary).
- Privacy & cleanliness checks: `PYC_COUNT=0`, `LEAK_HITS=0` (plain + decompressed `.gz`), balanced `$` delimiters across all `.md` files.
- Remote clean-clone replay of `verify.sh` at the pinned commit SHA is executed post-push and reported in the submission issue.

## 6. Revision 1 (Addressing Reviewer Comments `pc-intake:revision-1` on Issue #8159)
- Added 6 isolated ablation controls (`orig_left_face`, `const_f0_only_left`, `bulk_B1p1_only_left`, `const_f0_bulk_B1p1_left`, `unclamped_only_left`, `const_f0_only_unclamped_cc`) to `src/solve_fixed.cpp` and re-ran `ablation` across all 17 variants × 8,192 CRN runs on a Slurm CPU node. Confirmed fixing **only** `f[0]` (`const_f0_only_left`) gives `case 7` `peakT_max = 2.495966 -> 2.035717` (−18.4%) and `minFilm_min = 0.831865 -> 0.434130`, while `const_flux` is explicitly relabeled multi-change (`f0` + bulk `B=1.1` + no cap + cell-center).
- Restated Theorem 1 (`README.md`, `proof.md`) so it claims only what the `0.1*h` bound proves ($h \ge 0.597439$ cont. / $0.598456$ disc. $N=96$, ruling out dry-out), not that `minFilm >= 0.831865` is forced by the cap; separately notes removing the cap lowers `case 7` `minFilm_min` to `0.576261`.
- Corrected Theorem 3.3 (`proof.md`, `README.md`, `src/certify_theorems.py`): because $\mathrm{Ha}(h) \propto h$, exact finite-$B$ Hartmann films scale as $f_{\mathrm{MHD}} \sim f_0 h^3/(3\mu)$ as $h \to 0$ for all $c_w \in [0,\infty]$ and always dry out at a finite distance $x_{\mathrm{dry}} < \infty$ (exact integral verified in SymPy/mpmath); exponential decay belongs only to the large-$\mathrm{Ha}$ approximation.

## 7. Revision 2 (Addressing Reviewer Comments `pc-intake:revision-2` on Issue #8159)
- Explicitly documented `Ha = 2*B*h` (`ha_scale = 2.0`) and the per-sample `drive_h` reset (`flux_hartmann(1, B, drive_h) == f0 = d/(1+1.1^2)`) on `hartmann_insul`/`hartmann_cond` across `README.md`, `proof.md` (Theorem 3.4), `src/solve_fixed.cpp`, and the live issue body.
- Added 4 unrescaled Hartmann MHD variants (`drive_h = d`, `Ha = 2*B*h`) to `src/solve_fixed.cpp` and ran all 4 across 8 cases × 1,024 CRN replicates on a 128-core Slurm CPU node (`1m08.3s`; merged into `data/ablation.json`, total 21 variants): at `case 7`, common fixed inlet `f0 = d/(1+1.1^2)` gives `minFilm_min = 0.737391` (insulating) and `0.367224` (conducting); own flux at `h = 1` gives `0.978850` (insulating) and `0.067524` (conducting, `dryouts = 0`).
- Stopped presenting `f[0] = d/(1+B^2)` as a defect of `archive/solve.cpp`: explicitly labeled it as the model's own flux at initial depth `h = 1` (a consistent $B$-dependent inlet boundary condition / modeling choice, not a bug). Updated `verify.py` (`assert len(ab) == 21` and bounds on all 4 new unrescaled Hartmann rows), `summary.json`, `manifest.json`, and `check_output.txt`.
