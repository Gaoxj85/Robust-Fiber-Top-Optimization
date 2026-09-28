# IDCP parameterization and concurrency validation

## Reviewer comments addressed

This controlled study provides numerical evidence for Comments 1.5, 3.19, 4.2, and 4.3. It also informs the capability claims used to answer Comments 2.1, 3.1, 3.2, 3.4, and 3.11. The latter group additionally requires a literature-based comparison table; numerical tests cannot by themselves establish methodological novelty.

## Controlled protocol

- Structural problem: column-type structure with a unit concentrated load at the midpoint of the top edge.
- Load model: \(\theta\sim\mathcal{N}(-\pi/2,(\pi/6)^2)\).
- Robust objective: \(J=\mu_C+3\sigma_C\).
- Material, volume fraction, filters, continuation schedule, MMA parameters, and convergence criterion: identical across matched comparisons.
- Load moments: evaluated analytically to remove Monte Carlo sampling noise from the method comparison.
- Main comparisons: \(120\times180\) elements.
- Multi-start comparison: \(60\times90\) elements with proportionally scaled filter radii.
- Direct-angle and IDCP runs use the same physical initial orientation fields. For \(m=2\), the direct-angle move limit equals the move limit of the IDCP local-angle variable, \(\pi/40\).
- All reported final values are obtained by reevaluating the updated design after termination.

The matched physical initialization differs intentionally from the default initialization used for the existing column parameter study, where the sub-interval variables are set to 0.5 and the local angles to zero. The new values must therefore be presented as a controlled auxiliary benchmark on the same structural problem, not as a rerun of any existing panel in the column-example figure.

The direct-angle implementation was independently checked by central differences. The relative errors were \(4.94\times10^{-8}\) for a topology variable and \(1.24\times10^{-6}\) for a direct-angle variable.

## A. Sensitivity to the IDCP subdivision parameter

All runs start from the same physical orientation field, \(-60^\circ\), so the initial stiffness is independent of \(m\).

| \(m\) | Sub-intervals | Design variables | Iterations | \(\mu_C\) | \(\sigma_C\) | \(J\) | Difference from \(m=2\) | Online time (s) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2 | 64,800 | 162 | 14.7305 | 4.6239 | 28.6022 | +1.763% | 591.28 |
| 2 | 4 | 86,400 | 110 | 15.1938 | 4.3042 | 28.1066 | 0 | 565.77 |
| 3 | 8 | 108,000 | 109 | 15.5135 | 4.2471 | 28.2546 | +0.527% | 759.71 |

The principal load-transfer topology is stable between \(m=2\) and \(m=3\). Increasing \(m\) from 2 to 3 doubles the candidate sub-intervals, increases the design-vector size by 25%, and increases measured online time by 34.3%, while the final objective changes by only 0.527% and is slightly higher. The \(m=1\) case is less resolved and gives an objective 1.763% above that for \(m=2\). For this problem, \(m=2\) therefore provides the best observed balance between sub-interval resolution, objective value, and computational cost. This is a problem-specific sensitivity result, not a universal proof that \(m=2\) is optimal.

## B. IDCP versus direct-angle parameterization

Five prescribed initial orientation fields were used: uniform \(-60^\circ\), \(-20^\circ\), \(+20^\circ\), \(+60^\circ\), and a smooth random field. Symmetry-related uniform pairs were retained as matched implementation checks; the reported spread is descriptive and is not treated as a statistical confidence interval.

| Parameterization | Runs | Best \(J\) | Mean \(J\) | Standard deviation | Worst \(J\) | Relative range |
|---|---:|---:|---:|---:|---:|---:|
| IDCP (\(m=2\)) | 5 | 27.7885 | 28.0940 | 0.6489 | 29.2545 | 5.275% |
| Direct angle | 5 | 33.3282 | 40.4603 | 6.5166 | 45.6658 | 37.019% |

Every IDCP run reaches a lower final objective than every direct-angle run in this controlled example. The much larger range for the direct-angle formulation shows that load uncertainty does not remove the initialization sensitivity associated with the periodic, nonconvex angle representation. The direct-angle calculations are faster because they use fewer variables and avoid candidate-tensor interpolation; the present comparison therefore supports solution quality and reduced initialization sensitivity, not a claim that IDCP is universally cheaper or globally optimal.

To check whether the direct-angle result is an artifact of its move limit, the uniform \(-60^\circ\) case was repeated with three values:

| Direct-angle move limit | Iterations | \(J\) |
|---:|---:|---:|
| \(\pi/80=2.25^\circ\) | 108 | 33.4348 |
| \(\pi/40=4.50^\circ\) | 108 | 33.3282 |
| \(\pi/20=9.00^\circ\) | 108 | 33.7460 |

The objective range is approximately 1.25% of the best value, and the move limit used in the matched comparison, \(\pi/40\), gives the lowest objective among the three. The observed gap from IDCP is therefore not attributable to an unfavorable single move-limit choice within this tested range.

## C. Concurrent, sequential, and principal-stress routes

All routes start from a uniform vertical material orientation. The sequential route first optimizes topology with the orientation fixed and then optimizes the IDCP orientation variables with the topology fixed. The principal-stress route uses the same first-stage topology and performs one nominal-mean-load principal-stress orientation replacement.

| Route | Iterations | \(\mu_C\) | \(\sigma_C\) | \(J\) | Difference from concurrent IDCP |
|---|---:|---:|---:|---:|---:|
| Concurrent IDCP | 109 | 13.2931 | 4.9314 | 28.0874 | 0 |
| Concurrent direct angle | 108 | 13.9374 | 6.8112 | 34.3710 | +22.372% |
| Sequential IDCP | 164 | 12.3651 | 6.5193 | 31.9231 | +13.657% |
| Principal-stress post-processing | one pass | 11.3948 | 6.4882 | 30.8595 | +9.870% |

The sequential and principal-stress routes attain lower mean compliance than concurrent IDCP but substantially larger compliance variability. Their larger robust objectives therefore arise from a different mean--variability balance, not simply from a uniformly inferior mean-load design. On this example, concurrent optimization is needed to coordinate changes in topology and orientation for the complete stochastic objective.

## D. Principal-stress alignment diagnostic

The reviewer's visual observation is quantitatively supported. Within elements having physical density at least 0.5, the density-weighted mean director deviation between the concurrent IDCP orientation and the nominal-load principal-stress direction is \(6.691^\circ\), the median is \(4.509^\circ\), and 85.289% of the density weight lies within \(10^\circ\).

To separate visual alignment from objective equivalence, the concurrent topology was then held fixed and its optimized orientation field was replaced once by the nominal principal-stress field:

| Orientation on the concurrent topology | \(\mu_C\) | \(\sigma_C\) | \(J\) |
|---|---:|---:|---:|
| Concurrently optimized IDCP field | 13.2931 | 4.9314 | 28.0874 |
| One-pass nominal principal-stress field | 13.1072 | 5.4321 | 29.4035 |

The replacement decreases the mean compliance slightly but increases the standard deviation and raises the robust objective by 4.686%. Hence, local directional similarity is mechanically expected in load-carrying members, but it does not make the fields equivalent under the mean--standard-deviation objective. This diagnostic is one-pass and should not be described as a globally optimized principal-stress method.

## Evidence boundaries

1. The tests support \(m=2\) for the present column benchmark; they do not establish a problem-independent optimum.
2. The tests show lower initialization sensitivity of IDCP than the implemented direct-angle baseline; they do not prove global convergence.
3. The tests show an advantage of concurrent IDCP over the specified sequential and one-pass principal-stress baselines; they do not establish superiority over every published concurrent formulation.
4. The tests do not turn the integration of IDCP and Moment-EVD into a fundamentally new interpolation or moment identity. The revision should explicitly distinguish inherited components from the new coupled formulation and capability.

## Recommended manuscript changes

### Introduction

1. State explicitly that the IDCP interpolation and the Moment-EVD identities are inherited.
2. Define the present advance as their coupled formulation for robust topology--orientation design, including the complete sensitivity chain for topology density, sub-interval variables, and local angle under joint load moments.
3. Add one compact closest-method table covering design variables, orientation representation, uncertainty model, response/sensitivity treatment, online finite-element cost, correlated-load capability, and path/manufacturing constraints.
4. Avoid claiming a fundamentally new uncertainty-propagation theory.

### Section 2

Add one sentence after \(n_\theta=2^m\) explaining that increasing \(m\) narrows each local angle interval but increases both the number of candidate tensors and the design-vector size.

### Column example

Add a final subsubsection, after the robustness-weight discussion, titled “Role of the IDCP parameterization and concurrent optimization.” This location preserves the existing progression from physical uncertainty effects to a focused method assessment on the same problem.

The manuscript should contain:

- a compact table with the \(m\)-sensitivity and strategy-comparison values;
- the four-panel strategy figure;
- a concise sentence reporting the multi-start objective ranges;
- the principal-stress alignment and fixed-topology replacement result.

The detailed three-panel \(m\) figure and multi-start scatter plot can be reproduced in the response letter rather than added to the paper. This keeps the manuscript focused while allowing reviewers to inspect all supporting evidence.

### Conclusions

Add one calibrated sentence stating that, for the column benchmark, \(m=2\) differed from \(m=3\) by 0.527% while using fewer variables and less time, and that the direct-angle, sequential, and principal-stress alternatives produced robust objectives 22.372%, 13.657%, and 9.870% above concurrent IDCP, respectively. Do not generalize these percentages beyond the tested setting.

## Point-by-point response strategy

- Comment 1.5: provide the full \(m\)-sensitivity table and figure; explain the resolution--cost trade-off and qualify the conclusion.
- Comment 4.3: provide the direct-angle formulation, gradient check, matched initialization protocol, multi-start scatter plot, and objective ranges.
- Comment 3.19: provide the full-resolution concurrent/sequential/direct-angle/principal-stress table and four-panel design figure.
- Comment 4.2: first agree that strong local alignment is observed, then report the angular diagnostic and the fixed-topology replacement test.
- Comments 2.1, 3.1, and 3.2: acknowledge the inherited components and identify the coupled robust sensitivity formulation and correlated-load capability precisely.
- Comments 3.4 and 3.11: reproduce the closest-method literature table and use it to distinguish formulation, uncertainty model, computational treatment, and scope.

## Reproducibility

Main script:

    Robust_Fiber_Top_Code/benchmark_idcp_concurrency.m

Commands:

    benchmark_idcp_concurrency('smoke')
    benchmark_idcp_concurrency('screen')
    benchmark_idcp_concurrency('paper')
    benchmark_idcp_concurrency('movecheck')
    benchmark_idcp_concurrency('replot')

Publication-scale outputs:

    Robust_Fiber_Top_Code/IDCP_concurrency_paper/
