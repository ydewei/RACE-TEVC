# RACE: A Relation-Aware Cooperative Evolutionary Algorithm for Constrained Multi-Objective Optimization

Official MATLAB (PlatEMO) implementation, experiment scripts, and raw experimental results for the paper accepted for publication in *IEEE Transactions on Evolutionary Computation* (IEEE TEVC):

> **Dewei Yang** (Student Member, IEEE) and **Qinwei Fan**,  
> *"RACE: A Relation-Aware Cooperative Evolutionary Algorithm for Constrained Multi-Objective Optimization,"*  
> *IEEE Transactions on Evolutionary Computation*, 2026 (Accepted, Paper ID: `TEVC-00746-2026`).

---

## Repository Structure

```text
RACE-TEVC/
├── Algorithms/
│   └── RACE/                        # Core RACE algorithm & ablation variants (PlatEMO-compatible)
│       ├── RACE.m                   # Main implementation matching Section III, Eqs. (III.1)–(III.38)
│       ├── RACE_woSAS.m             # Ablation: w/o State-Aware Multi-Behavior Scheduling (SAS)
│       ├── RACE_woMCR.m             # Ablation: w/o Multi-layer Constraint-Region Cooperation (MCR)
│       ├── RACE_woRGVS.m            # Ablation: w/o Relation-Guided Variable-Subspace Search (RGVS)
│       ├── RACE_Pearson.m           # Relation-measure ablation: Pearson correlation (Section S-IX)
│       ├── RACE_MI.m                # Relation-measure ablation: Mutual Information (Section S-IX)
│       ├── RACE_*.m                 # Additional diagnostic/ablation variants
│       └── run_Fmin_study.m         # Perturbation-scaling study (F_min in {0.5, 0.75, 1.0}, Section S-X)
├── Problems/
│   └── LVO/                         # LVO1–LVO8 benchmark problem definitions for PlatEMO
├── Experiments/                     # Batch experiment runners, statistical summaries, and figure scripts
│   ├── run_experiments.m            # Main / ablation / RWMOP / sensitivity batch runner
│   ├── summarize_results.m          # IGD+, HV, runtime, Wilcoxon rank-sum tests, and LaTeX tables
│   ├── sensitivity_summary.m        # Parameter sensitivity analysis (Section IV-G & Section S-VI)
│   ├── relation_measure_test.m      # Spearman vs. Pearson vs. MI comparison (Section S-IX)
│   ├── runtime_breakdown.m          # Per-component runtime breakdown (Table S-XIV)
│   ├── plot_dynamics.m              # MATLAB dynamics plotting script
│   ├── plot_dynamics_fig_bw.py      # Python script producing Fig. 2 (B&W-legible vector EPS/PDF)
│   └── ...
└── results/                         # Complete raw experimental data (.mat) reported in the paper
    ├── Fmin_study/
    │   ├── Fmin_results.mat         # Raw IGD+, HV, runtime for F_min in {0.5, 0.75, 1.0} (Table S-XV)
    │   └── Fmin_rows.tex
    ├── main_55benchmarks_RACE_APSEA_DVCEA.zip          # 3,300 runs (3 algorithms x 55 benchmarks x 20 runs)
    ├── main_55benchmarks_CMOEA2S_CMOEAAOP_PRCEA.zip    # 3,300 runs (3 algorithms x 55 benchmarks x 20 runs)
    ├── rwmop1_15_results.zip                           # 900 runs (6 algorithms x RWMOP1–15 x 10 runs)
    ├── ablation_55benchmarks.zip                       # 3,300 runs (3 ablations x 55 benchmarks x 20 runs)
    └── sensitivity_and_dynamics.zip                    # 900 runs (default trace runs + 8 sensitivity settings)
```

---

## Requirements & Installation

1. **MATLAB** (tested on MATLAB R2024b; Parallel Computing Toolbox optional for `parfor`).
2. **[PlatEMO v4.x](https://github.com/BIMK/PlatEMO)**: download or clone PlatEMO.
3. Copy the folders from this repository into your `PlatEMO/` root directory:
   - `Algorithms/RACE/` → `PlatEMO/Algorithms/Multi-objective optimization/RACE/`
   - `Problems/LVO/` → `PlatEMO/Problems/Multi-objective optimization/LVO/`
   - `Experiments/` → `PlatEMO/Experiments/`
4. *(Optional, to reuse raw results directly without re-running)* Extract:
   - `results/main_55benchmarks_*.zip` and `results/rwmop1_15_results.zip` into `PlatEMO/` (creates `PlatEMO/Data/<Algorithm>/...`),
   - `results/ablation_55benchmarks.zip` and `results/sensitivity_and_dynamics.zip` into `PlatEMO/Experiments/Results/`.

---

## Reproducing the Experiments

Inside MATLAB, navigate to `PlatEMO/Experiments/` (or `PlatEMO/` for `run_Fmin_study`):

```matlab
% 1. Quick verification (smoke test)
smoke_test

% 2. Main comparison on the 55 benchmark problems (N=100, FE_max=1e5, 20 runs)
run_experiments('main', 'withCompetitors', true)

% 3. Component-level ablation study (w/o-SAS, w/o-MCR, w/o-RGVS; 55 benchmarks x 20 runs)
run_experiments('ablation')

% 4. Real-world CMOPs (RWMOP1–RWMOP15; 10 runs)
run_experiments('rwmop', 'rwset', 'paper15', 'runs', 10)

% 5. Four-parameter sensitivity study (tau, lambda, xi, theta; 10 problems x 10 runs)
run_experiments('sensitivity', 'runs', 10)

% 6. Perturbation-scaling study (F_min in {0.5, 0.75, 1.0}, Section S-X)
% Run from PlatEMO root directory:
run_Fmin_study('runs', 10, 'parallel', true)
```

### Generating Summary Tables and Figures

```matlab
% Main 55-benchmark tables (Tables III, IV, VII & Tables S-III–S-VII)
summarize_results('default', {'CMOEA2S','DVCEA','PRCEA','CMOEAAOP','APSEA','RACE'}, ...
                  'extra', {'../Data'}, 'tag', 'main');

% Ablation summary (Table VI & Tables S-VIII–S-X)
summarize_results('default', {'RACE_woSAS','RACE_woMCR','RACE_woRGVS','RACE'}, 'tag', 'ablation');

% Sensitivity summary (Section IV-G & Table S-XI)
sensitivity_summary;

% Runtime breakdown (Table S-XIV)
runtime_breakdown;
```

To reproduce **Fig. 2** (search dynamics, B&W-legible vector plot) from the extracted `default/Data/RACE/` trace `.mat` files:

```bash
python3 Experiments/plot_dynamics_fig_bw.py /path/to/default/Data/RACE Fig2.pdf
```

---

## Default Parameters of RACE

All parameters are kept identical across every benchmark and real-world problem (Table I of the paper):

| Parameter | Default | Description |
| :--- | :---: | :--- |
| $\tau$ | `0.3` | Softmax temperature of behavior scheduling |
| $\lambda$ | `0.5` | Historical utility weight |
| $\eta$ | `0.3` | Utility update rate |
| $\alpha, \beta$ | `0.5, 0.5` | Behavior demand weights |
| $\gamma$ | `0.5` | Constraint activation weight |
| $r_C$ | `0.5` | Critical constraint ratio ($L_c = \lceil r_C L \rceil$) |
| $\xi$ | `0.5` | Boundary quantile threshold |
| $\zeta$ | `0.3` | Relation update rate |
| $\theta_o, \theta_c$ | `0.7, 0.7` | Quantiles for related-variable identification |
| $F_{\min}, F_{\max}$ | `1.0, 1.0` | Lower and upper perturbation factors |
| $CR_0$ | `0.5` | Initial mean crossover rate |

---

## Citation

If you find this code or dataset useful in your research, please cite:

```bibtex
@article{Yang2026RACE,
  author  = {Yang, Dewei and Fan, Qinwei},
  title   = {{RACE}: A Relation-Aware Cooperative Evolutionary Algorithm for Constrained Multi-Objective Optimization},
  journal = {IEEE Transactions on Evolutionary Computation},
  year    = {2026},
  note    = {Accepted for publication}
}
```

## License

This project is released under the [MIT License](LICENSE).
