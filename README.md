# Entanglement-induced collective interference

Codebase used to analyse the experimental results found in the paper [Entanglement-induced collective many-body interference](https://www.science.org/doi/10.1126/sciadv.adp9030).

## General overview

The simulations consider $N$-photon states ($N \geq 4$, with even $N$) distributed in $m$ spatial modes corresponding to the input port of $m/2$ separate balanced beam splitters. The quantum state of the $N$-photon input, as well as its evolution through the beam splitters are expressed in terms of the formalism introduced in the [PhD Thesis](https://ulb-dok.uibk.ac.at/ulbtirolhs/content/titleinfo/3576984) of Christoph Dittel.
Dittel's formalism allows the calculation of the state evolution by simultaneously taking into account its external (spatial mode) and internal (polarisation) degrees of freedom, which is essential here to simulate the partial distinguishability and entanglement of photons in the polarisation degree of freedom. Alternatively, the internal state can be modelled by encoding the information in additional input and output modes.

## Quickstart

```matlab
% From the MATLAB command window, after cloning the repository:
cd path/to/entanglement-induced-collective-interference
addpath(genpath(pwd));        % register Functions/ on the path
build_mex                     % one-time: compile the MEX accelerators
collectiveInterference        % lossless reference simulation
```

The entry-point scripts add `Functions/` to the path themselves via
`addpath(genpath(fileparts(mfilename('fullpath'))))`, so they work regardless
of the current working directory. Edit the parameters at the top of each
script to control the input occupation list, phase scan range, and
measurement time.

## Repository layout

```
.
├── collectiveInterference.m                    % Lossless reference simulation
├── collectiveInterference_Polarization_modes.m % Polarisation as extra modes
├── ExperimentSimulation_Tomos.m                % Full lossy + tomography simulation
├── ParametersEstimation.m                      % Optimization of losses/BS/power
├── CalculationVisibility.m                     % Visibility from rates × probabilities
├── Functions/                                  % Helper routines + MEX sources
│   ├── legacy/                                 % Pre-optimisation snapshots, kept for reference
│   └── tests/                                  % Correctness + speed smoke tests (run before any release)
├── LICENSE                                     % MIT licence
├── THIRD_PARTY_NOTICES.md                      % Attribution for bundled FEX utilities
└── CITATION.cff                                % Citation metadata
```

## Requirements

- **MATLAB** (tested on R2021+).
- **Parallel Computing Toolbox** — every probability evaluation uses `parfor`.
- **Optimization Toolbox** and **Global Optimization Toolbox** — required by `ParametersEstimation.m` (`fmincon`, `ga`, `MultiStart`, `patternsearch`).
- **Curve Fitting Toolbox** — required by `ExperimentSimulation_Tomos.m` to fit visibilities.
- **Symbolic Math Toolbox** — used to express the SPDC emission probabilities.
- A C/C++ compiler configured for MATLAB MEX (run `mex -setup` once if not already configured). The two MEX accelerators (`VChooseKO`, `cumsumall`) are built from source by running `Functions/build_mex` after cloning. No prebuilt binaries are shipped — they would be platform-specific anyway.

## Top-level scripts

All scripts are run from the MATLAB editor (Run button) or the command window. They are mutually independent except for `CalculationVisibility.m`, which expects `pc_NN` workspace variables produced by `ExperimentSimulation_Tomos.m`.

### `collectiveInterference.m`

The simplest entry point. Computes the lossless N-fold and k-fold coincidence probabilities for an arbitrary input occupation list `R` (e.g. `R = [2 1 1 2]`) as the collective phase $\phi_{\text{coll}}$ is scanned. Useful for verifying the formalism and exploring new occupation patterns. Plots the N-fold probability vs. phase and the per-output-event distribution.

### `collectiveInterference_Polarization_modes.m`

Equivalent calculation in which the polarisation degree of freedom is encoded in extra spatial modes (so $U$ becomes $2n \times 2n$ instead of $n \times n$). Useful for handling polarisation-dependent splitting ratios (`r_p1`, `r_p2`). Provides a cross-check for the native internal-state encoding used elsewhere.

### `ExperimentSimulation_Tomos.m`

Full simulation of the four-photon experiment with realistic losses and per-arm tomography stages. For each relevant input occupation list

$$R \in \{[1\,0\,0\,1], [0\,1\,1\,0], [1\,1\,1\,1], [2\,0\,0\,2], [0\,2\,2\,0], [2\,1\,1\,2], [1\,2\,2\,1], [3\,0\,0\,3], [0\,3\,3\,0]\}$$

it calls `Functions/CoincCollectiveInt_Tomos.m`, which returns the four-, three-, two-fold and singles probabilities (with and without negative-mask, with and without tomography). Each pattern is weighted by the corresponding SPDC emission rate from the Sagnac sources (computed symbolically from the squeezing parameters $\gamma_1, \gamma_2$), multiplied by the measurement time, and then summed into experiment-equivalent count rates. Visibilities $V = (\max-\min)/(\max+\min)$ are extracted by fitting `a + b·cos(c·φ + d)` and propagating the uncertainties on the fit parameters. Multi-emission backgrounds (e.g. $R = [2\,0\,0\,2]$, $[3\,0\,0\,3]$) are subtracted in the "back-subtracted" plots. **This is the slowest script in the repository** — running it for `n_point = 30` and the full set of occupation lists takes hours even with parallel pools.

### `ParametersEstimation.m`

Fits the experimental setup parameters (4 input efficiencies, 4 output efficiencies, 2 BS reflectivities, 2 pump powers — 12 parameters total) by minimising the relative error between the simulated singles, two-folds, three-folds, and four-fold backgrounds and the measured values (hardcoded in the local `parametersEvaluation` function). Three solvers are provided:

1. `fmincon` (SQP) — local refinement.
2. `ga` with `fmincon` hybrid — global search followed by local polish.
3. `MultiStart` — bank of local searches from random starts (commented out by default).

The objective combines four-fold-background, three-folds, two-folds, and singles errors equally.

### `CalculationVisibility.m`

Combines per-Fock-sector coincidence probabilities (`pc_11`, `pc_20`, `pc_02`, …) with the SPDC photon rates to compute final coincidence counts for the two-source and three-source (heralded) configurations, including multi-pair-emission corrections and background subtraction. Reports the raw and back-subtracted visibility together with its propagated uncertainty. Run **after** `ExperimentSimulation_Tomos.m` has populated the workspace with the `pc_…` variables.

## How the calculation is structured

Every top-level script follows the same pipeline; only the unitary, the SPDC weights, and the post-processing differ.

1. **Input state.** From the occupation list `R`, build the assignment list `E = assignment_list(R, N)` and the multinomial normalisation `R_mod = multinomialcoeff(N, R)`.
2. **External transversal.** `[SigmaR, indexR] = transversal(R_ext, N)` enumerates orbit representatives of $E$ under permutations of identical-mode photons.
3. **Internal transversal.** `[I, I_transv, raw_bar_cI, raw_cI] = int_state(R)` enumerates the internal-state transversal $\Iota(R)$ and the symmetry-multiplicity coefficients $\bar c_I$ and $c_I$.
4. **Phase application.** `phaseAddition(...)` multiplies each transversal element by the appropriate $\exp(i\phi_k)$ factor for the current collective-phase value.
5. **Internal superposition.** `superposition(...)` returns $\Omega(\sigma)$ — the internal-state vector associated with each external transversal element $\sigma$.
6. **Reduced external density matrix.** `rho_coeff(SigmaR, Omega, R_mod)` builds $\rho_e(\sigma,\sigma') = \langle\Omega(\sigma')|\Omega(\sigma)\rangle / R_{\bmod}$.
7. **Output probabilities.** `prob_vec(indexR, S_mod, rho_e, U, E, F)` evaluates, for each output assignment list $F$, the probability $p(F) = S_{\bmod}\sum_{\mu,\nu} \rho_e(\mu,\nu)\prod_k U_{F_k,E^\mu_k} U^*_{F_k,E^\nu_k}$.
8. **Tomography (optional).** When tomography stages are present, `OutputProbabilities.m` propagates each output Fock event through a per-arm beam splitter (`unitary_tomos`) and partitions the result into N-fold, three-fold, two-fold and singles patterns (each with and without a "negative mask" enforcing zero counts elsewhere), via the index sets pre-computed by `coincIndexing.m`.

The single-particle unitary $U$ is built once per simulation:

- Lossless: a block-diagonal Hadamard $U = I_{n/2} \otimes \frac{1}{\sqrt 2}\begin{pmatrix}1 & 1 \\ 1 & -1\end{pmatrix}$.
- Lossy: `unitary_losses(n, eta_in, eta_out, nu_bs)` returns a $3n \times 3n$ unitary whose blocks couple each pair of physical modes to two auxiliary loss modes via virtual beam splitters (input and output), with the central beam splitter having reflectivity `nu_bs(j)`.

## Functions library

`Functions/` contains the helper routines used by the top-level scripts:

- **State enumeration** — `assignment_list`, `assignment_list_tomos`, `occupation_list_out`, `occupation_list_out_pol`, `occupation_list_out_tomos`, `mode_occupation_losses`, `mode_occupation_tomos`, `int_state`, `int_state_list`, `multinomialcoeff`, `multinomialcoeff_tomos`.
- **Transversals & permutations** — `transversal`, `transversal_pol_mode`, `transversal_tomos`, `vec_perm`, `vec_state`, `npermutek`, `perm`, `combinator`, `VChooseKO` (MEX), `cumsumall` (MEX).
- **State construction** — `superposition`, `phaseAddition`, `rho_coeff`, `pol_mode`.
- **Unitaries** — `unitary_losses`, `unitary_tomos`.
- **Probability evaluation** — `prob_vec`, `prob`, `OutputProbabilities`, `coincIndexing`, `channel_combination`, `reduced_out_events`.
- **Coincidence routines** — `CoincCollectiveInt`, `CoincCollectiveInt_Tomos`, `CoincCollectiveInt_Tomos_unparallel` (serial variant for profiling/debugging), `CoincCollectiveInt_losses`, `CoincCollectiveInt_losseskFold`.
- **Optimiser entry point** — `coincidenceProbability` (called by `ParametersEstimation.m`; uses a `persistent` R-keyed cache to avoid recomputing R-only precompute on every fitness evaluation).
- **Utilities** — `parfor_wait` (waitbar that works inside `parfor`), `RefreshWaitBar`, `build_mex` (MEX builder), `E_vec`, `I_transversal`.

### Tests (`Functions/tests/`)

Smoke tests that compare the optimised functions against their pre-optimisation reference implementations in `Functions/legacy/`. Run all of them from the MATLAB command window after cloning to confirm the pipeline is numerically equivalent on your platform:

```matlab
test_prob_vec
test_rho_coeff
test_superposition
test_vec_state
test_indexing_pipeline
test_coincidenceProbability
TestVChooseKO          % third-party, sanity-checks the VChooseKO MEX build
```

All `test_*` scripts assert pointwise agreement between the new and legacy code at machine precision (≈10⁻¹⁶ relative).

### Legacy snapshots (`Functions/legacy/`)

Pre-optimisation reference copies of the files that were rewritten in 2026-04 (`prob_vec`, `rho_coeff`, `superposition`, `vec_state`, `vec_perm`, `coincIndexing`, `OutputProbabilities`, `occupation_list_out_tomos`, `coincidenceProbability`). Kept for the test suite and for anyone wanting to reproduce the original behaviour. Not on the path of normal scripts.

## Citing

If you use this code, please cite the original paper:

> Tommaso Faleo, Eric Brunner, Jonathan W. Webb, Alexander Pickston, Joseph Ho, Gregor Weihs, Andreas Buchleitner, Christoph Dittel, Gabriel Dufour, Alessandro Fedrizzi, Robert Keil.
> *Entanglement-induced collective many-body interference*. Science Advances, 2024. doi:[10.1126/sciadv.adp9030](https://doi.org/10.1126/sciadv.adp9030).

A machine-readable [`CITATION.cff`](CITATION.cff) is included so GitHub renders a "Cite this repository" button on the right sidebar.

## License

Released under the MIT License — see [LICENSE](LICENSE).

This repository bundles a few utilities written by other MATLAB authors
(`VChooseKO`, `combinator`, `cumsumall`, `parfor_wait`, `npermutek`); their
attribution and licence terms are documented in
[THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).
