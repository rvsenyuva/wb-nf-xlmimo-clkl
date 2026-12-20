# wb-nf-xlmimo-clkl

**Wideband Near-Field Channel Estimation under Hybrid Compression:
Cross-Subcarrier KL Covariance Fitting with OFDM Fresnel Model**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20356436.svg)](https://doi.org/10.5281/zenodo.20356436)

MATLAB simulation code, production CSV results and figure scripts for the
manuscript "Compressed-Domain Cramer-Rao Bound for Wideband Near-Field
XL-MIMO Under Hybrid Compression, With a Cross-Subcarrier KL
Covariance-Fitting Estimator".

---

## Citation

If you use this code or data, please cite:

```bibtex
@unpublished{senyuva2026wbnf,
  author  = {{\c{S}}enyuva, R. Volkan},
  title   = {Compressed-Domain {C}ram\'{e}r--{R}ao Bound for Wideband Near-Field
             {XL-MIMO} Under Hybrid Compression, With a Cross-Subcarrier {KL}
             Covariance-Fitting Estimator},
  note    = {Zenodo: \url{https://doi.org/10.5281/zenodo.20356436}},
  year    = {2026}
}
```

Also cite the companion GLOBECOM 2026 paper for the CRB derivation:

```bibtex
@inproceedings{senyuva2026globecom,
  author    = {R. V. {\c{S}}enyuva},
  title     = {Wideband Compressed-Domain {Cram\'er--Rao} Bounds for
               Near-Field {XL-MIMO}: Data and Geometric Diversity
               Decomposition},
  booktitle = {Proc.\ {IEEE} {GLOBECOM} 2026},
  year      = {2026},
  note      = {accepted for publication; arXiv:2604.08531v4}
}
```

---

## Prerequisites

- MATLAB R2023b or later (tested on R2025b)
- Signal Processing Toolbox
- Parallel Computing Toolbox (required for `run_monte_carlo_paperC.m`; 6 workers recommended)

No additional toolboxes are required. All near-field steering vector computations
use closed-form Fresnel approximations implemented in `src/wb_nf_fresnel_steer.m`.

---

## Quick start

```matlab
% 1. Clone the repo and navigate to it
% 2. Add src/ to the MATLAB path (run from repo root)
addpath('src')

% 3. Verify all modules pass their unit tests
cd tests
wb_clkl_toy_test_v2           % Expected: T1-T5 all PASS
wb_clkl_driver_toy_test_v2    % Expected: T1-T6 all PASS
wb_crb_compressed_toy_test    % Expected: T1-T4 all PASS
wb_psomp_toy_test              % Expected: T1-T4 all PASS
wb_dl_omp_toy_test             % Expected: T1-T4 all PASS
wb_channel_gen_toy_test        % Expected: smoke test passes
bpd_toy_test                   % Expected: smoke test passes
mc_toy_test                    % Expected: smoke test passes (5 MC trials)
cd ..

% 4. Redraw the figures of the manuscript from the committed CSVs
%    (each function takes the folder of its bound tables and a run stamp;
%    it writes its PDF into that folder)
addpath('plotting')
out = fullfile('results', 'paperC_NEW5P_plot');
new4_plot_m1(out, '20261018_105319')   % range RMSE vs SNR
new4_plot_m2(out, '20261018_105319')   % range NMSE vs bandwidth
new4_plot_m3(out, '20261018_105319')   % angle RMSE vs SNR
new4_plot_m6(out, '20261018_105319')   % compressed-domain bound vs SNR, d = 2
```

The four functions above find the sweep and E3 CSVs of `results/` from their
own folder. `new4_plot_m1.m` and `new4_plot_m3.m` read their bound table
(`new4_bound_m1_*.csv`, `new4_bound_m3_*.csv`) and the CT-A summary
(`ctA_summary_*.csv`) from the folder given as the first argument. To call a
function from a folder other than the root of this repository, give the first
argument as a full path. The scripts `plotting/fig*.m` drew the figures of
earlier versions of the manuscript and are kept as their record.

To run the full Monte Carlo from scratch (SNR sweep, ~8 min on 6 parfor workers):

```matlab
addpath('src')
% Run from repo root (not from inside src/)
run_monte_carlo_paperC
```

The Monte Carlo driver reads parameters from `setup_production_P_v4.m`.

The set-up field `use_quadriga_channel` (default false, `run_monte_carlo_paperC.m`
L127-128) selects a branch that calls `wb_channel_gen_exact_sphere_nf`, a
function this repository does not hold; that branch is not runnable from this
repository. The default does not call it.

---

## Repository structure

```
wb-nf-xlmimo-clkl/
|
+-- README.md
+-- LICENSE
+-- .gitignore
|
+-- src/                              12 canonical MATLAB source files
|   +-- wb_clkl_estimator.m           Proposed WB-CL-KL estimator (v2; SNR-adaptive loading)
|   +-- wb_clkl_driver.m              Driver: WB-BPD warm start; returns the Phase D candidate of least KL objective
|   +-- setup_production_P_v4.m       Production parameter struct (r_hi_fac=0.20)
|   +-- run_monte_carlo_paperC.m      Master Monte Carlo driver (parfor, N_MC=600)
|   +-- wb_crb_compressed.m           Wideband compressed-domain CRB
|   +-- bpd_baseline.m                BPD baseline estimator (B1: WB-BPD full-array)
|   +-- wb_psomp.m                    WB-P-SOMP baseline (B2: compressed)
|   +-- wb_dl_omp.m                   WB-DL-OMP baseline (B5: full-array)
|   +-- wb_nf_fresnel_steer.m         Shared Fresnel/USW steering vector utility
|   +-- wb_channel_gen_ofdm_nf.m      Wideband near-field OFDM channel generator
|   +-- nf_usw_steer.m                USW steering vector (dependency of wb_channel_gen_ofdm_nf)
|   +-- riviello_snr_axis.m           3GPP UMi per-UT SNR distribution (Fig 8 robustness)
|
+-- tests/                            8 unit test / toy test scripts
|   +-- wb_clkl_toy_test_v2.m
|   +-- wb_clkl_driver_toy_test_v2.m
|   +-- wb_crb_compressed_toy_test.m
|   +-- wb_psomp_toy_test.m
|   +-- wb_dl_omp_toy_test.m
|   +-- wb_channel_gen_toy_test.m
|   +-- bpd_toy_test.m
|   +-- mc_toy_test.m
|
+-- diagnostics/                      1 forensic diagnostic script
|   +-- wb_clkl_forensic_single.m     Single-realisation KL trajectory diagnostic
|
+-- plotting/                         8 publication figure scripts
|   +-- fig8a_rmse_r_snr.m            Fig 1: RMSE_r vs SNR, all methods
|   +-- fig8b_nmse_r_bw.m             Fig 2: NMSE_r vs bandwidth, all methods
|   +-- fig9a_rmse_theta_snr.m        Fig 3: RMSE_theta vs SNR, all methods
|   +-- fig9b_convpct_snr_b4.m        Fig 4: WB-CL-KL convergence rate vs SNR
|   +-- fig10_kl_convergence.m        Fig 5: KL objective delta_L vs iteration
|   +-- fig6_crb_d2_snr.m             Fig 6: sqrt-CRB_r vs SNR, N_RF in {8,16,32,64}, d=2
|   +-- fig7_crb_r_bw_m.m             Fig 7 of earlier versions: sqrt-CRB_r vs bandwidth, M in {32,64,128}
|   +-- fig11_riviello_snr_axis.m     Fig 8: Robustness, 3GPP UMi SNR distribution
|
+-- results/                          Production CSV files
    +-- regime_probe_rhi020/
    |   +-- mc_snr_sweep_20260528_204613.csv             (65 rows x 24 cols; Figs 1,3,4)
    |
    +-- paperC_phase35_fig8b_bw_r020_N600/
    |   +-- mc_bandwidth_sweep_20260529_210446.csv       (40 rows x 24 cols; Fig 2)
    |
    +-- paperC_sprint_a_fig10_convergence_r3m/
    |   +-- mc_convergence_sweep_20260531_215757.csv     (20 rows x 24 cols; Fig 5)
    |   +-- mc_convergence_Lhist_SNR+0dB_20260531_215757.csv   (9431 rows x 4 cols)
    |   +-- mc_convergence_Lhist_SNR+5dB_20260531_215757.csv   (9642 rows x 4 cols)
    |   +-- mc_convergence_Lhist_SNR+10dB_20260531_215757.csv  (9621 rows x 4 cols)
    |   +-- mc_convergence_Lhist_SNR+15dB_20260531_215757.csv  (9663 rows x 4 cols)
    |
    +-- paperC_phase35_fig6_crb_d2_v2/
    |   +-- wb_crb_d2_sweep_20260526_225015_v3.csv       (52 rows x 10 cols; Fig 6)
    |
    +-- paperC_phase3_fig7_crb_r_bw_m_v1/
    |   +-- wb_crb_r_bw_m_sweep_20260520_184631.csv      (18 rows x 7 cols; Fig 7 of earlier versions)
    |
    +-- paperC_E3_C4/
    |   +-- wb_crb_d2_e3_perpoint_20261016_101741.csv
    |
    +-- paperC_A5_t53/
    |   +-- t53_summary_20260928_102949.csv
    |   +-- t53_summary_20260928_103330.csv
    |   +-- t53_summary_20260928_103406.csv
    |
    +-- paperC_NEW4/
    |   +-- new4_quantiles_20261018_105319.csv
    |
    +-- paperC_NEW5P_plot/
    |   +-- new4_bound_m1_20261018_105319.csv
    |   +-- new4_bound_m3_20261018_105319.csv
    |   +-- ctA_summary_20261031_131304.csv
    |
    +-- paperC_T63_phaseD/
    |   +-- mc_snr_sweep_20261014_093138.csv
    |
    +-- riviello_snr/
        +-- mc_snr_sweep_20260610_203626.csv             (50 rows x 24 cols; Fig 8 top)
        +-- riviello_snr_distribution_2000.csv           (2000 rows x 1 col; Fig 8 bottom)
```

---

## Reproducing the paper figures

The table below maps each figure and each results table of the manuscript to
the script that drew or computed it and to its committed CSVs.

| Manuscript | Script | CSVs |
|------------|--------|------|
| Figure: range RMSE vs SNR | `plotting/new4_plot_m1.m` | `results/regime_probe_rhi020/mc_snr_sweep_20260528_204613.csv`; `results/paperC_NEW5P_plot/new4_bound_m1_20261018_105319.csv`; `results/paperC_NEW5P_plot/ctA_summary_20261031_131304.csv` |
| Figure: range NMSE vs bandwidth | `plotting/new4_plot_m2.m` | `results/paperC_phase35_fig8b_bw_r020_N600/mc_bandwidth_sweep_20260529_210446.csv` |
| Figure: angle RMSE vs SNR | `plotting/new4_plot_m3.m` | `results/regime_probe_rhi020/mc_snr_sweep_20260528_204613.csv`; `results/paperC_NEW5P_plot/new4_bound_m3_20261018_105319.csv`; `results/paperC_NEW5P_plot/ctA_summary_20261031_131304.csv` |
| Figure and table: two-path bound | `plotting/new4_plot_m6.m`; computed by `src/wb_crb_d2_e3.m` | `results/paperC_E3_C4/wb_crb_d2_e3_perpoint_20261016_101741.csv` |
| Table: compressed residual | computed by `diagnostics/t53_randw_residual.m` | `results/paperC_A5_t53/t53_summary_20260928_102949.csv`, `_103330.csv`, `_103406.csv` |
| Per-trial bound percentiles at 10 dB | computed by `src/new4_bounds.m` | `results/paperC_NEW4/new4_quantiles_20261018_105319.csv` |
| Phase D selection re-run of the SNR sweep | `src/run_monte_carlo_paperC.m` at commit f64dcb0 | `results/paperC_T63_phaseD/mc_snr_sweep_20261014_093138.csv` |

---

## Numerical results

The data behind the figures and results tables of the manuscript are in the
CSVs listed under "Reproducing the paper figures"; this README states no
result.

---

## Method labels

| Label | Method | Architecture | Original source |
|-------|--------|--------------|-----------------|
| B1 | WB-BPD | Full-array (M RF chains) | Cui & Dai, Sci. China Inf. Sci. 2023 |
| B2 | WB-P-SOMP | Hybrid compressed (N_RF RF chains) | Cui & Dai, IEEE Trans. Commun. 2022 |
| B4 | WB-CL-KL (proposed) | Compressed sample covariances, with the full-array WB-BPD estimate as warm start | This work |
| B5 | WB-DL-OMP | Full-array (M RF chains) | Zhang et al., IEEE Trans. Commun. 2024 |

The label B3 is not used in the manuscript; its entries in the CSVs are NaN
placeholders.

---

## System parameters (production run)

| Parameter | Value | Description |
|-----------|-------|-------------|
| f_c | 28 GHz | Carrier frequency |
| M | 64 | Number of ULA antenna elements |
| N_RF | 8 | Number of RF chains (compressed) |
| N | 64 | Number of pilot snapshots |
| d | 1 | Path count (single-path default) |
| r_hi_fac | 0.20 | Range window upper factor (r_hi = 0.20 × r_RD) |
| r_lo_fac | 0.05 | Range window lower factor (r_lo = 0.05 × r_RD) |
| r_RD | 21.26 m | Rayleigh distance (M=64, f_c=28 GHz) |
| r range | [1.0631, 4.2525] m | Scene range window (strong near-field) |
| B | 400 MHz | Bandwidth (SNR sweep default) |
| K_s | 16 | Number of OFDM subcarriers (at B=400 MHz) |
| SNR range | -5 to 25 dB | 13 points (2.5 dB step) |
| N_MC | 600 | Monte Carlo trials per point (estimator figures) |
| N_MC | 200 | Monte Carlo trials per point (Fig 8 of earlier versions) |

---

## Operating regime note

All estimator results are for the simulated range box r in [r_lo, r_hi],
r_hi = 0.20 r_RD = 4.25 m, and apply within this box. WB-CL-KL is
warm-started from the full-array WB-BPD estimate.

---

## Corrections

**2026-09 (date of posting).** The following items in earlier versions of
this repository's README and in the manuscript drafts it accompanies have
been withdrawn or corrected:

- The reported CRB-attainment ratio (RMSE / sqrt(CRB)) has been withdrawn.
- The earlier decomposition of the wideband bound into two named gains, and
  its associated figures, have been withdrawn. The underlying full-array
  wideband invariance result is retained in corrected form; see
  arXiv:2604.08531 for the current statement.
- The range-box row has been corrected: the lower factor is r_lo_fac = 0.05
  (r range [1.0631, 4.2525] m at r_RD = 21.2625 m), not r_lo_fac = 0.01 as
  previously stated.

No mechanism or derivation for these corrections is given here; see the
manuscript for the full technical treatment.

---

## Related repositories

- **Paper B** (narrowband near-field, KL covariance fitting):
  https://github.com/rvsenyuva/nearfield-clkl

- **GLOBECOM 2026** (wideband compressed-domain CRB derivation):
  https://github.com/rvsenyuva/wb-nf-crb-globecom26
  DOI: 10.5281/zenodo.19487208

- **Paper A** (beamspace ESPRIT, mmWave sensor arrays):
  https://github.com/rvsenyuva/CovGuided-ESPRIT
  DOI: 10.5281/zenodo.19553631

---

## License

MIT License. See [LICENSE](LICENSE).

This code is for academic research only. If you use it, please cite the paper above.
