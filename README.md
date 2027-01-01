# PINN_minerals

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25848164.svg)](https://doi.org/10.5281/zenodo.25848164)

Code, trained networks and reference simulations for the paper

> Yang, C. A physics-informed neural network approach for simulating multicomponent reactive transport coupled with
> mineral reactions. Submitted to *Journal of Hydrology*.

Physics-informed neural networks (PINNs) are trained for 1-D and 2-D multicomponent reactive transport with
equilibrium and kinetic mineral reactions and compared with the reactive transport code CORE2D V4 and, for the 2-D
equilibrium cases, a semi-analytical solution. The comparison uses error metrics at the observation nodes (NRMSE, NSE,
breakthrough time) and over the model domain (relative L2 error, integral and sign of the mineral change, error ratio
against the equilibrium solution). The repository holds everything needed to recompute every table and
figure of the paper from the trained networks, and the scripts and settings to retrain them.

## Contents

| Folder | Contents |
|---|---|
| `analysis/` | Error metrics (`acceptance.py`; the saved reports also keep the pass/fail thresholds of an earlier draft in `CRITERIA`, which the paper no longer uses), the collection of node series, relative L2 errors and mineral integrals (`collect_pinn_outputs.py`), the metric tables (`metric_summary.py`), readers for the CORE2D decks and outputs, scoring drivers, the semi-analytical 2-D equilibrium reference, figure scripts, the supplement builder and the checks described below |
| `analysis/results/` | Saved scoring reports (`acceptance_*.csv` / `.md`, one row per metric), the collected outputs (`pinn_outputs_*`) and metric tables (`metric_summary.csv`, `metric_tables.json`), reference comparisons and the additional analyses of the review (`review/`) |
| `mineralreaction_kin/` | 1-D kinetic PINNs (Cases 1–3): training scripts, trained networks, and the CORE2D runs in `harmonized/` (Case 1 at Da = 0.1, 1, 10; Cases 2 and 3; discretization runs `*_disc_t`, `*_disc_x`) |
| `mineralreactions_equ/` | 1-D equilibrium PINNs (E1–E3, mixing-ratio formulation): training scripts, trained networks, CORE2D runs |
| `2Dcases/kin/` | 2-D kinetic PINNs (Cases 1–3): training scripts, `exact_transport.py` (exact conservative transport used as the baseline), trained networks with the baseline (three runs) and without it (two runs) |
| `2Dcases/Equ/` | 2-D equilibrium PINN (one network for the mixing ratio, used by E1–E3), its second training run and the earlier configurations compared in the paper, and the CORE2D runs |
| `2Dcases/harmonized/` | CORE2D runs of the 2-D kinetic cases, their equilibrium twins (`E*_ref`) and discretization runs |

Network files: `models_*_causal_then_plain_120k/` are the final networks (80,000 epochs with causal weighting followed
by 40,000 plain epochs); the training logs `train_*.log` next to them record the options used. In 2-D, the tag
`ebtie` marks the networks with the exact-transport baseline (seed 42), `ebties7` and `ebties13` their repeats,
`lt1r025` and `lt1r025s7` the networks without the baseline (two runs), and `eb` the untied baseline correction.

CORE2D run folders contain the input files (`test*.inp`, `caso_*.inp`, `MASTER25.DAT`, `Masterte.DAT`,
`kinetics.dat`) and the outputs used for scoring (`OUTspt.out`, `OUTmit.out`: series at the observation nodes;
`OUTspx.out`, `OUTmix.out`: snapshots of solutes and minerals every 5 d). The CORE2D V4 code itself is not part of
this repository.

## Environment

Python 3.9 with PyTorch 2.5 (CUDA), NumPy 1.26, SciPy 1.13, pandas 2.3 and Matplotlib 3.9; see `environment.yml`.
The networks were trained on one NVIDIA RTX 4000 Ada GPU; scoring also runs on a CPU, more slowly.
`analysis/make_supplement.py` additionally needs `python-docx`.

```
conda env create -f environment.yml
conda activate pinn_minerals
```

All commands below are run from the repository root unless stated otherwise.

## Recomputing the results

| Paper item | Command | Output |
|---|---|---|
| Kinetic PINNs, 1-D and 2-D (Tables 4, 5, S1, S3) | `python analysis/rescore_kinetic.py` | `analysis/results/acceptance_kinetic.*` |
| 1-D equilibrium PINNs (Section 5.1) | `python analysis/run_acceptance_equ1d.py` | `analysis/results/acceptance_equ1d.*` |
| 2-D equilibrium PINN and semi-analytical reference (Section 5.3, Table S6) | `python analysis/equ2d_exact_reference.py --obs centre` | `analysis/results/acceptance_equ2d_mineral_centre.*`, `equ2d_*_centre.*` |
| Repeated runs and variants of a 2-D kinetic PINN (Table S4) | `python analysis/run_acceptance.py --case K1-2D-Da0.1 --ckpt 2Dcases/kin/Case1/models_K1_k1e-3_ebties7_causal_then_plain_120k/phase2_model.pth --out analysis/results/acceptance_K1-2D-Da0.1_ebties7_ctp120k` | as given |
| CORE2D discretization error (Table S5) | `python analysis/run_acceptance.py --core2d-error` | `analysis/results/core2d_discretization.*` |
| Node series, relative L2 errors and mineral integrals of all PINNs (Table S2, Figures 9 and 10) | `python analysis/collect_pinn_outputs.py --only kinetic` (then `direct`, `control`, `equ1d`, `equ2d`, and finally `--only merge`) | `analysis/results/pinn_outputs_*` |
| Metric tables (Tables 4, 5 and 7) | `python analysis/metric_summary.py` | `analysis/results/metric_summary.csv`, `metric_tables.json` |
| Computing times (Table 6) | `analysis/results/review/scripts/repro/params_timing.py` | `analysis/results/review/timing*.csv` |
| Figures 1–10 and graphical abstract | `python analysis/fig1_schematic.py`, `fig2_domains.py`, `fig_results_1d.py`, `fig6_equ2d.py`, `fig78_kin2d.py`, `fig9_10_summary.py`, `graphical_abstract.py` | `figures/` |
| Supplementary tables | `python analysis/make_supplement.py` | `analysis/results/supplementary_material.docx` |

Case names: `K1-1D-Da0.1`, `K1-1D-Da1`, `K1-1D-Da10`, `K2-1D`, `K3-1D`, `K1-2D-Da0.1`, `K1-2D-Da1`, `K1-2D-Da10`,
`K2-2D`, `K3-2D` (kinetic); `E1`–`E3` (equilibrium).

## Checks

Two scripts check the code and the published numbers:

- `python analysis/check_consistency.py` compares every input of every training script (domain, velocity,
  dispersion, waters, equilibrium constants, rate constants, stoichiometry, plume band, inlet ramp) with its
  CORE2D deck and fails on any mismatch. Report: `analysis/results/consistency_report.md`.
- `python analysis/check_reproduction.py` rescores every network reported in the paper from the files in this
  repository and compares each value with the saved report, row by row (relative tolerance 1e-4, because GPU
  arithmetic is not bit-for-bit deterministic); any difference is listed. It leaves the
  saved reports unchanged. `--quick` runs one case per group in about ten minutes. Report:
  `analysis/results/check_reproduction.md`.

- `python analysis/trace_numbers.py` recomputes the numbers in the text of the paper that do not come from a
  scoring report (values read from figures, interval integrals, timings, parity statistics) and compares each with
  the stated value (about one minute on a CPU). Report: `analysis/results/trace_numbers.md`.
- `analysis/results/review/` holds the additional analyses of the review (gradients and mass balance of the 2-D
  equilibrium network, convergence of the reference, the near-inlet integral, timings), each with its script in
  `review/scripts/`.

## Retraining

Training is stochastic (random initialization, collocation points redrawn every epoch, non-deterministic GPU
kernels), so a retrained network differs slightly from the published one; the paper reports repeated runs.

1-D kinetic (run in `mineralreaction_kin/`; Case 1 at Da = 0.1, 1, 10 uses `--k-react 0.001`, `0.01`, `0.1`, and at
Da = 10 additionally `--width 128 --n-hidden 5 --fourier-x 16`; Cases 2 and 3 use `Case2_…` and `Case3_…` without
`--k-react`):

```
R="--inlet-ramp 1 --batch-col 6000 --batch-ic 2000 --batch-bc 2000 --w-bc 3 --skip-lbfgs"
python Case1_pinn_mineralKin.py --k-react 0.001 --train --epochs 80000 --lr 1e-3 $R --causal-eps 1 --no-plot --model-dir ./models_K1_k1e-3_causal_80k
python Case1_pinn_mineralKin.py --k-react 0.001 --train --epochs 40000 --lr 2e-4 $R --init-ckpt ./models_K1_k1e-3_causal_80k/model_final.pt --model-dir ./models_K1_k1e-3_causal_then_plain_120k
```

1-D equilibrium (run in `mineralreactions_equ/CaseN/`, with that folder's script):

```
python case1_PINN_EQ_v1.py --train --epochs 40000 --lr 1e-3 --cosine
```

2-D kinetic with the exact-transport baseline (run in `2Dcases/kin/CaseN/`; Case 1 adds `--deck K1_k1e-3`,
`K1_k1e-2` or `K1_k1e-1` and `--lr 1e-3` in the first stage; `--seed 7` or `13` for the repeats, default 42):

```
R="--inlet-ramp 0 --log-time-tau 1 --exact-baseline --tie-correction"
python Case2_pinn2D_mineralKin.py --epochs 80000 $R --causal-eps 1.0 --model-dir ./models_K2_k1e-3_ebtie_causal_80k
python Case2_pinn2D_mineralKin.py --epochs 40000 --lr 2e-4 $R --init-ckpt ./models_K2_k1e-3_ebtie_causal_80k/phase2_model.pth --model-dir ./models_K2_k1e-3_ebtie_causal_then_plain_120k
```

Without the baseline, replace `R` by `--inlet-ramp 0.25 --log-time-tau 1`; for the untied correction, drop
`--tie-correction`.

2-D equilibrium (run in `2Dcases/Equ/case1/`; the network serves E1–E3, and `case2/model`, `case3/model` hold
copies of it; seed 1 for the second run). The network output is the fraction of the ambient water, i.e. one minus
the plume fraction used in the paper:

```
A="--seed 2 --inlet-ramp 1 --hard-walls --bc-weight 300 --ic-weight 150 --n-col 6000 --n-bc 6000 --n-ic 2000 --n-neu 1000 --n-out 1000"
python pinn_2D_DeSimoni_V4.py $A --epochs 80000 --causal-eps 0.02 --model-dir ./model_inletbc300_s2_causal80k
python pinn_2D_DeSimoni_V4.py $A --epochs 40000 --lr 2e-4 --init-ckpt ./model_inletbc300_s2_causal80k/pinn_desimoni_v4_final.pth --model-dir ./model_inletbc300_s2_120k
```

## How to cite

The code, trained networks and CORE2D runs of this repository are archived at Zenodo. To cite them, please use:

> Yang, C., 2026. PINN_minerals, release v1.1.1 [software]. Zenodo. https://doi.org/10.5281/zenodo.25848164

This DOI always resolves to the latest release. Release v1.1.1 holds the exact code, networks and analysis scripts
behind the paper; its own DOI is listed on the Zenodo record. Earlier releases: v1.1.0
(https://doi.org/10.5281/zenodo.25855983), and v1.0.0 (https://doi.org/10.5281/zenodo.25848165), the version of the
initial submission. Please also cite the paper:

> Yang, C. A physics-informed neural network approach for simulating multicomponent reactive transport coupled with
> mineral reactions. Submitted to *Journal of Hydrology*.

## License

MIT (see `LICENSE`).
