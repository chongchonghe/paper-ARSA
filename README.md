# Scripts and data for "An Adaptive Reduced Speed of Light Approximation"

This repository makes every figure, Table 1 and the key numbers of C.-C. He, M. R. Krumholz and B. D. Wibking, "An Adaptive Reduced Speed of Light Approximation" (submitted to the Journal of Computational Physics; preprint [arXiv:2611.21353](https://arxiv.org/abs/2611.21353)). The commit tagged `arxiv-v1` is the one that matches arXiv v1. The simulations use [Honghu.jl](https://github.com/chongchonghe/Honghu.jl) v0.1.0 ([doi:10.5281/zenodo.23569082](https://doi.org/10.5281/zenodo.23569082)), pinned in `Manifest.toml`.

## Quick start

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'   # Julia 1.12; installs Honghu.jl v0.1.0 and its dependencies
python3 -m pip install -r requirements.txt            # Python 3.13
./run_all.sh figures    # the figures and Table 1, from the data in this repository: about 20 s
./run_all.sh            # everything, the simulations first: about 25 min with 14 threads
```

`./run_all.sh <step>` runs one step (the steps are in `step_cmd` of `run_all.sh`); the longest are `pulse_rest` (12 min) and `mf_shocks` (10 min). Each step writes its printout to `data/<step>.txt`, after a header with the date, the commit of this repository (`-dirty`: uncommitted changes in `src/` or `Manifest.toml`) and the Honghu.jl version; the data in git were made with the commit that their header names. `PY=<python> ./run_all.sh` picks another Python. The figures set matplotlib's `text.usetex`, so they need a LaTeX installation. Every script runs from any directory.

## Layout

```
run_all.sh                        the single entry point
src/sim_*.jl                      simulations with Honghu.jl; write data/ (sim_diffusion_pulse.jl: the pulse set-up that sim_pulse_drift.jl reads)
src/calc_*.py                     calculations (linear theory, scans); write data/
src/make_*.py                     figures and Table 1, from data/ (or linear theory); write figures/, tables/
src/pdars.py rhd_waves.py waves.py paper_style.py    modules the scripts import
checks/                           scripts that check statements in the text; no output files, except checks/m1/
lean/                             Lean 4 proofs of the stability results (B. Wibking)
data/  figures/  tables/          generated, in git
copy_to_paper.sh                  for the authors: copies figures/ and tables/ into the paper's source
```

## Which script makes what

| Paper | Output | Script | Data (step) |
|---|---|---|---|
| Table 1 | `tables/tab_media.tex` | `make_table_media.py` | estimates in the script; `media_parameters.md`, `convective_layers.txt` |
| Fig. 1 | `rsla_accuracy.pdf` | `make_rsla_accuracy.py` | `rsla_accuracy_systems.csv` (`rsla_accuracy`) |
| Fig. 2 | `waves_RSLA.pdf` | `make_waves_rsla.py` | linear theory |
| Fig. 3 | `waves_ARSA.pdf` | `make_waves_arsa.py` | linear theory |
| Fig. 4 | `linear_waves_code.pdf` | `make_linear_waves.py` | `linear_waves_rhd.csv` (`linear_waves_rhd`) |
| Fig. 5 | `pulse_drift.pdf` | `make_pulse_drift.py` | `pulse_drift.json` (`pulse_drift`), `pulse_rest.json` (`pulse_rest`, bottom row) |
| Fig. 6 | `expanding_sphere.pdf` | `make_expanding_sphere.py` | `expanding_sphere.csv` (`expanding_sphere`) |
| Figs. 7, 8 | `shocks_Tgas.pdf`, `shocks_Trad.pdf` | `make_mf_shocks.py` | `mf_shocks*.csv` (`mf_shocks`) |
| Fig. 9 | `marshak_vaytet.pdf` | `make_marshak_vaytet.py` | `marshak_vaytet_*.csv` (`marshak_vaytet`) |
| Fig. (closed test, OJA revision) | `cyclic_pattern.pdf` | `make_cyclic_pattern.py` | `cyclic_pattern.csv` (`cyclic_pattern`) |
| Fig. A.10, Table A.2 | `theta_scan.pdf`; Table A.2 typed in | `make_theta_scan.py` | `theta_curves.csv`, `theta_scan.csv` (`theta_scan`) |

Figures are in `figures/`. `make_waves_rsla.py` also writes `waves_RSLA_P0.1.pdf` (Fig. 2 at $\mathcal{P} = 0.1$, $\phi = 3\times10^{-3}$), which the paper does not show.

## Data files

All files are in `data/`. Units are cgs, temperatures in K, errors are fractions (the paper gives percent). Each `.txt` is the printout of its step.

- **`linear_waves_rhd.csv`**: `tau` (optical depth per radian), `scheme` (`exact`, `rsla`, `irsla` = ARSA), `mode`, `phi`, measured and theoretical `Re`, `Im` of the frequency.
- **`pulse_drift.json`**: the advected pulse, $\phi_0 = 0.01$, $\mathcal{D} = 14.4$. Top level: `phi0`, `D`, `w`, `L`, `v0`, `t_out`, `x`. `runs` (one per $\phi_0/\mathcal{P}$ at the peak, 3 and 300): `T_lo`, `P_peak`, `h_peak`, `arsa_phi_min`, `widths` (0–256), the centroid lags `lag_rsla_w`, `lag_arsa_w` [widths], the relative change of the total energy in the box `dEtot_rsla`, `dEtot_arsa`, and the profiles `T_exact`, `T_rsla`, `T_arsa`.
- **`pulse_rest.json`**: the weak pulse at rest: `phi0`, `phi0_P`, `amp`, `kappa`, `w`, `L`, `T_lo`, `t_w` ($3\kappa\rho_0 w^2/c$), `t`, `x`, and `T_exact`, `T_rsla`, `T_arsa` per output, and `dEtot_rsla`, `dEtot_arsa` (relative change of the total energy).
- **`expanding_sphere.csv`**: box means at 13 radii: `phi0`, `method`, `r_out_R0`, `t_s`, `Tg_mean_K`, `Tg_min_K`, `Tg_max_K`, `Tr_mean_K`, `phi_min`, `phi_max`, `T_exact_K` (eq:sphere_adiabat).
- **`mf_shocks.csv`**: one row per test (1 subcritical; 3 supercritical at $\phi_0 = 0.03$; 2 supercritical at the equal-accuracy $\phi_0$): `phi0`, `h_max`, `tau_c_min`, `tau_c_max`, `L1_rsla`, `L1_arsa`, `L1_arsa_fluxform`, `cells_phi1`, and the total energy in the box [erg] at the start (`Etot0`) and at $t_{\rm end}$ (`Etot_ref`, `Etot_rsla`, `Etot_arsa`). `_profiles.csv`: $T$, $T_{\rm rad}$ and `phi_arsa` at $t_{\rm end}$. `_match.csv`: the equal-accuracy $\phi_0$ and `speedup_substeps`.
- **`marshak_vaytet_scores.csv`**: `phi0`, `L1_rsla`, `L1_arsa`, and the RSLA of equal accuracy (`phi0_rsla_matched`, `speedup`). `_profiles.csv`: $T$, $T_{{\rm rad},g}$, $\phi_g$ at $\phi_0 = 0.01$. `_groups.csv`: `kappa`, `tau_c` per group. `_budget.csv`: share [%] of each group in the flux and the heating. `_attribution.csv`: $\hat c$ reduced in some groups only.
- **`cyclic_pattern.csv`**: the closed periodic test ($\phi_0 = 0.03$, 256 cells, 200 wavelengths traveled), one row per run and wavelength traveled: `hr` ($\hat h/\phi_0$ at the hot peak), `tau_cold` ($\tau_{\rm c}$ of the cold gas), `run` (`rsla`, `arsa`), `step` (radiation step / RSLA step), `cycle`, `l1` (relative $L_1$ error of $T$ against $\hat c = c$), `dmean` (mean $T$ minus the reference's, in $T_{\rm lo}$), `amp`, `phase` (the $m = 4$ Fourier mode of $T$, in $T_{\rm lo}$ and cells, phase relative to the reference), `dW_th`, `dQ_th` (change of the total energy $W$ and of the scheme's $Q = \sum(\rho e + E/\phi)$ since the first step, in units of the initial thermal energy), `dW_rad`, `dQ_rad` (the same in units of the initial radiation energy), `dP` (relative change of $\sum(\rho v + F/c^2)$), `nphi1` (cells at $\phi = 1$ of 256), `phimin`, `phimax`. `cyclic_pattern_profiles.csv`: $T/T_{\rm lo}$ of every run, the references included, at the end.
- **`rsla_accuracy_systems.csv`**: per system of Table 1: `tau`, `tau_v_c` ($\mathcal{D}$), `h`, `slowdown` (eq:slowdown), `region`.
- **`theta_scan.csv`**: per case, `nu_pi`, `active`, `max_g_below`, `theta_star`, `nu_formula` (eq:numax) and the parameters. `theta_curves.csv`: $\nu_{\rm crit}(\theta)$ for Fig. A.10.
- **`media_parameters.md`**: derivation and sources of the star-formation, disk and stellar rows of Table 1 (input).

## Conventions and caveats

- **Time step.** Honghu.jl's `cfl_radiation` is $C_r = \hat c\,\Delta t\sum_d \Delta x_d^{-1}$, i.e. $C_r = D\nu_0$ for cubic cells. The 3D runs (the pulse, shocks and Marshak wave as $N\times2\times2$ slabs, the sphere as a $32^3$ box) use $C_r = 0.9\sqrt{3}$ for the RSLA and the ARSA ($\nu_0 = 0.9/\sqrt{3}$) and $C_r = 1.2$ for the $\hat c = c$ references ($\nu = 0.4$); the 1D linear waves ($P_1$) use $C_r = \nu_0 = 0.9\sqrt{3}$.
- **Thresholds.** The printouts give $\phi_*$ and $\tau_{\rm thresh}$ both at the bound, $\beta = 1$ and $\nu_0\sum_d\sigma_d = 1$ (labelled `Table 3` or `beta = 1`), which the paper quotes, and at the values of the runs, $\beta = \nu_0\sum_d\sigma_d = 0.9$ (labelled `beta`), which are slightly smaller.
- **Sphere.** In a uniform flow the test checks the heat capacity of the reduced radiation and the work on it, not transport across gradients.
- **Fig. 1.** The positions inherit the uncertainties of Table 1, a factor of 2–3.
- **Marshak wave.** The regular steps in $T_{{\rm rad},4}$, about 4 cells apart, appear in the $\hat c = c$ reference too; they come from the transport of the free-streaming group, not from the ARSA, and their cause has not been checked.

## Key numbers and their sources

| Claim in the paper | Source |
|---|---|
| Pulse (Sec. 5.2): RSLA lags 13 and 0.28 widths after 256 widths traveled; ARSA within $0.04\,w$ | `pulse_drift.txt` (lines `256 w traveled`) |
| Weak pulse at rest: $L_1$ RSLA $15\%$, ARSA $0.064\%$; RSLA peak $19\%$ too high; $t = 8.9\,t_{\rm diff}$; $\tau_{\rm c} = 65$–$72$ | `pulse_rest.txt` (line `t =  1000 t_w`, and its header lines) |
| Pulse runs: total energy $E_{\rm gas} + E_{\rm rad}$ in the periodic box, relative change RSLA $6.2\times10^{-4}$, $7.8\times10^{-8}$, $3.2\times10^{-4}$, ARSA below $2\times10^{-9}$; in the first run 23 times the radiation energy | `pulse_drift.txt`, `pulse_rest.txt` (lines `total energy`); `dEtot_rsla`, `dEtot_arsa` in the JSON files |
| Sphere (Sec. 5.3): RSLA $+270\%$ and $+6.2\%$, ARSA $0.35\%$ and $0.067\%$; $\phi_* = 2.6\times10^{-4}$, $\tau_{\rm thresh} = 23$ and $3.8$; $\tau_{\rm c}$, $\mathcal{D} = 63$ | `expanding_sphere.txt` |
| Shocks (Sec. 5.4): $L_1$ $0.78\%$/$0.62\%$ (subcritical), $14\%$/$3.8\%$ (supercritical); 53 of 64 cells can reach $\phi = 1$ | `mf_shocks.csv` (`L1_rsla`, `L1_arsa`); `mf_shocks.txt` (lines `isotropic`) |
| Shocks: total energy at $t_{\rm end}$ against the reference, as a fraction of the energy the box gains: RSLA $-7.9\%$, ARSA $-2.3\%$ ($\phi_0 = 0.03$) | `mf_shocks.txt` (lines `total energy`); `mf_shocks.csv` (`Etot0`, `Etot_ref`, `Etot_rsla`, `Etot_arsa`) |
| Shocks: equal accuracy at $\phi_0 = 0.011$, speedup 2.6 | `mf_shocks_match.csv` |
| Sec. 4: the flux form is worse ($52\%$); $\phi$ jumps by up to 65 times between cells and stays stable | `mf_shocks.csv` (`L1_arsa_fluxform`); `mf_shocks_profiles.csv` (`phi_arsa`), printed by `checks/check_phi_jumps.py` |
| Marshak (Sec. 5.5): RSLA $29\%$, $13\%$, $5.3\%$; ARSA $25\%$, $9.5\%$, $3.3\%$; speedups 1.4, 1.5, 1.6 | `marshak_vaytet_scores.csv` |
| Marshak: group 4 carries $96\%$ of the flux; $\hat c$ reduced in group 4 only $9.3\%$, in groups 1–3 only $5.9\%$ | `marshak_vaytet_budget.csv`, `marshak_vaytet_attribution.csv` |
| Table 1 and Fig. 1: $\hat{h}$, $\mathcal{D}$, $\phi/\phi_0$ of each system | `table_media.txt`, `rsla_accuracy.txt` |
| Sec. 2.3: RSLA phase speed 1.13 at high $\tau$ | `waves_rsla.txt` |
| Sec. 3.1.7: the stable limit at most $0.6\%$ below the bound (moving background, up to $6\times10^{-3}$ at $\mathcal{M} = 3$); matter transport shifts it by up to $2.4\%$ | `checks/check_mach_worst.py`; `checks/check_mach.py` (`hydro=True`) |
| App. A.2: absorbing anisotropic cells stable in all 300, 1197 and 1365 cases (1D flux along the axis, 2D in the plane, 3D any direction), also at the bound itself | `m1/absorbing_scan.json` (rules `gap` and `actual`); `m1_checks.txt` |
| App. A.2: thin anisotropic M1 cells stable in 1–3D up to $\lvert\vec F\rvert/cE = 0.999$; Jacobian speed up to 1.7 times $T_{dd}^{1/2}$ | `m1_stability.txt` |
| Table A.2 | `theta_scan.csv` |
| Closed test: largest $L_1$ error over 200 wavelengths, ARSA $0.3$–$17\%$ against RSLA $21$–$35\%$ in all 12 cases; largest $\lvert W - W_0\rvert$ up to $3.5$ times the RSLA's at $\hat h/\phi_0 = 0.03$, smaller at $\hat h/\phi_0 \geq 0.3$; both fall with the step | `cyclic_pattern.txt`, `cyclic_pattern.csv` |
| Sec. 3.1.4: dropping $K_F$ shifts the condition by $0.40$ at $\nu\tau_F = 1.8\times10^4$ | `m1/dropped_momentum_counterexample.json` |
| Sec. 3.1.9: wave-speed correction unstable in 110 of 936 cases | `checks/check_wavespeed.py` |
| Sec. 3.3: multigroup checkerboard stable in 4000 random cases | `checks/check_multigroup.py` |
| App. C: no step condition suffices for $f > 2\sqrt{3}/5$ in thick cells | `m1/finite_flux_obstruction.json`; Lean: `lean/RSLA/M1Full.lean`, `M1UnequalFull.lean` |

## Checks

The scripts in `checks/` check statements in the text; each says in its header what it checks, and only `checks/m1/` writes files (`data/m1/*.json`, by the step `m1_checks`). Run them with `python3 checks/<script>` or `julia --project=. -t 4 checks/<script>`. They cover the closed-form bound against the full von Neumann analysis (`check_formula.py`, `check_mach*.py`, `check_md.py`, `check_checkerboard_*.py`, `sym_energy.py`), the alternative schemes and variants (`check_schemes.py`, `check_multigroup.py`, `check_two_temp.py`, `check_wavespeed.py`), the drift of Sec. 2.2 (`check_entropy_drift.py`), checkerboard runs in Honghu.jl (`checkerboard.jl`, `cb_*.jl`), and the M1 analysis of App. C by B. Wibking (`checks/m1/`).

## Lean proofs

`lean/` holds B. Wibking's Lean 4 formalization of Propositions 1, A.1 and B.1, their lemmas, and the full-M1 theorems of App. C; `lean/README.md` says what is proved and under which hypotheses. With [elan](https://github.com/leanprover/elan) installed, `lean/scripts/check.sh` builds it (Lean 4.19.0, about 4 minutes) and audits every theorem for extra axioms. It is not part of `./run_all.sh`.

## Citation and license

If you use these scripts or data, please cite the paper and Honghu.jl; `CITATION.cff` has both. The code is under the MIT license (`LICENSE`).
