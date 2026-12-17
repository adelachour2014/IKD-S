# IKD-S: Simplified Ibn Khaldun Optimization Algorithm

Official MATLAB implementation and experimental scripts for the paper:
**"Simplified Ibn Khaldun Optimization Algorithm (IKD-S)"**.

## Repository Structure

```text
IKD-S/
├── IKD_S.m                        # Core IKD-S algorithm (Algorithm 1 in the paper)
├── IKD_S_parametric.m             # Parameterized IKD-S for sensitivity analysis
├── run_CEC2017_benchmark.m        # Full CEC2017 benchmark driver (29 functions, F2 excluded)
├── run_ablation_study.m           # Ablation study + paired Wilcoxon signed-rank & Holm tests
├── run_sensitivity_analysis.m     # One-at-a-time parameter sensitivity analysis (with resume)
├── run_complexity_benchmark.m     # CEC2017 empirical time complexity benchmark (T0, T1, T2)
├── cec17_func.cpp                 # Official CEC2017 C++ MEX source (third-party)
├── cec17_func.mexw64              # Precompiled Windows 64-bit MEX binary (optional)
├── input_data/                    # Official CEC2017 shift/rotation/shuffle data files (third-party)
└── third_party_gsk/               # Optional GSK helpers for complexity comparison only:
                                   #   boundConstraint.m, Gained_Shared_Junior_R1R2R3.m,
                                   #   Gained_Shared_Senior_R1R2R3.m
```

## Requirements

- **MATLAB** R2018a or later
- **Statistics and Machine Learning Toolbox** (for `signrank` in ablation and sensitivity scripts)
- **CEC2017 Benchmark Suite** (`cec17_func.cpp` and `input_data/` from the official CEC2017 distribution)

### Compiling `cec17_func` (if not on Windows 64-bit)
From the MATLAB Command Window in the repository root:
```matlab
% Windows
mex cec17_func.cpp -DWINDOWS

% Linux / macOS
mex cec17_func.cpp
```
Make sure the `input_data/` folder is placed in the repository root directory before running any experiment.

## Quick Start

### 1. Run IKD-S on a Single CEC2017 Function
```matlab
D = 30;
[bestFit, bestX, curve, Khist, FE] = IKD_S(@cec17_func, 5, D, -100, 100);
fprintf('F5 error = %.4e (FE = %d)\n', bestFit - 500, FE);
```

### 2. Full CEC2017 Benchmark (29 functions, 51 runs)
```matlab
run_CEC2017_benchmark
```

### 3. Ablation Study + Paired Wilcoxon–Holm Tests (Table 33)
```matlab
run_ablation_study
```

### 4. Parameter Sensitivity Analysis
```matlab
run_sensitivity_analysis
```

### 5. Empirical Time Complexity Benchmark
```matlab
% Add third_party_gsk/ to path if comparing against GSK:
% addpath('third_party_gsk');
run_complexity_benchmark
```

## Algorithm Parameters & Reproducibility

| Symbol (Paper) | Variable (Code) | Default | Description |
| :---: | :---: | :---: | :--- |
| $N$ | `N` | `100` | Population size |
| $K_0$ | `K0` | `round(N/3)` (`33`) | Initial number of tribes |
| $K_{\min}$ | `Kmin` | `2` | Minimum number of tribes |
| $T_s$ | `Ts` | `100` | Stagnation threshold (generations before luxury) |
| $\tau$ | `tau` | `0.02` | Closeness threshold relative to population diversity |
| $p_{\mathrm{lux}}$ | `pLux` | `0.5` | Non-leader re-creation probability under luxury |
| $p_{\mathrm{div}}$ | `pDiv` | `0.9` | Non-leader re-creation probability under low diversity |
| $\eta$ | `eta` | `0.9` | Budget fraction cutoff for crisis handling ($FE < \eta FE_{\max}$) |

All paired experiments (ablation and sensitivity) use deterministic random seed initialization `rng(1000 + r)` for run $r = 1, \dots, 51$, and apply the official CEC2017 zero-error threshold ($10^{-8}$).

## Third-Party Attributions

- **CEC2017 Test Suite** (`cec17_func.cpp`, `input_data/`): Wu, G., Mallipeddi, R., & Suganthan, P. N. (2017). *Problem Definitions and Evaluation Criteria for the CEC 2017 Competition on Constrained Real-Parameter Optimization*.
- **GSK Complexity Comparison Helpers** (`boundConstraint.m`, `Gained_Shared_Junior_R1R2R3.m`, `Gained_Shared_Senior_R1R2R3.m`): Mohamed, A. W., Hadi, A. A., & Mohamed, A. K. (2020). *Gaining-Sharing Knowledge Based Algorithm for Solving Optimization Problems*.

## License

The IKD-S source code and experimental scripts are released under the **MIT License** (see `LICENSE`). Third-party benchmark and baseline files remain subject to their original authors' terms.
