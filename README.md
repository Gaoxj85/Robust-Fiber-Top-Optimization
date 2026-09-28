# Robust Topology and Orientation-Field Optimization of Fiber-Reinforced Composites Under Load Uncertainty

This repository contains the official MATLAB implementation for the paper:
> **Robust topology and orientation-field optimization of fiber-reinforced composites under load uncertainty**  
> *Xingjun Gao, Junxi He, Yuke Zhu, Yingxiong Li*

---

## Overview

The proposed framework conducts concurrent topology and continuous fiber-orientation optimization for fiber-reinforced composite structures subject to multi-source load uncertainties (magnitude, direction, and mutual correlation). Key methodological components include:
1. **Improved Discrete-Continuous Parameterization (IDCP)**: Enables simultaneous continuous angle refinement within multi-stage discrete sub-intervals.
2. **Moment-EVD Formulation**: Employs offline second- and fourth-order load moments coupled with eigenvalue decomposition, converting stochastic objectives and sensitivities into deterministic equivalent load cases without online Monte Carlo iterations.
3. **Streamline & Orientation Post-Processing**: Reconstructs continuous, divergence-free fiber paths from the optimized multi-interval tensor fields.

---

## Repository Structure

- `benchmark_idcp_concurrency.m`: Benchmark script evaluating IDCP subdivision sensitivity ($m=1,2,3$), multi-start initialization, and strategy comparisons (concurrent vs. sequential vs. principal stress).
- `benchmark_comment26.m`, `benchmark_efficiency_study.m`: Computational efficiency and sample-scaling benchmark drivers.
- `benchmark_mixed_load_extension.m`: Multi-point correlated random load benchmarks.
- `post_process_smooth.m`: Equal-volume level-set boundary smoothing and color-coded IDCP orientation mapping.
- `post_process_streamline_MBB.m`: Reconstructed streamline synthesis using graph Laplacian stream function.
- `compute_element_stiffness.m`, `constitutive_tensor.m`: Anisotropic composite constitutive mapping.

---

## Requirements

- MATLAB R2022b or later (tested on MATLAB R2024b / R2025b)
- Optimization Toolbox (for MMA / fmincon routines)
- Image Processing Toolbox (for morphological level-set post-processing)

---

## Usage

Launch MATLAB and run any of the benchmark drivers:

```matlab
% Run controlled IDCP concurrency benchmark
benchmark_idcp_concurrency('paper');

% Replot figures from saved data
benchmark_idcp_concurrency('replot');
```

---

## License & Citation

The code and data in this repository are provided for academic and research purposes. If you find this software useful in your research, please cite our corresponding article.
