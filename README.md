# VFI Toolkit PType Tests

This repository contains a focused MATLAB test for the VFI Toolkit function
`LifeCycleProfiles_FHorz_Case1_PType`.

The test compares two equivalent representations of the same finite-horizon
lifecycle model:

- Model 1 treats permanent heterogeneity, `theta`, as a second Markov shock.
- Model 2 treats `theta` as a permanent type.

If the two representations are equivalent, their lifecycle distributions,
value functions, and lifecycle-profile statistics should agree up to numerical
tolerance.

## Current Test

`main.m` solves both model representations, computes stationary lifecycle
distributions, evaluates lifecycle profiles for assets and income, and compares:

- full distributions,
- value functions,
- mean assets by age,
- standard deviation of assets by age,
- Gini coefficients of assets by age.

The current test documents that averages and Gini coefficients agree, while
standard deviations do not. This behavior is discussed in the VFI Toolkit forum:

<http://discourse.vfitoolkit.com/t/lifecycleprofiles-fhorz-case1-ptype-bug-or-inconsistency-for-second-order-and-higher-moments/683>

## Requirements

- MATLAB.
- VFI Toolkit for MATLAB, available on the MATLAB path.

`main.m` currently adds a local VFI Toolkit checkout with a hard-coded Windows
path:

```matlab
addpath(genpath('C:\Users\aledi\Documents\GitHub\VFIToolkit-matlab'))
```

On this computer, GitHub repositories are normally stored under
`C:\Users\aledi\OneDrive\Documents\GitHub`, so the path may need to be updated
to the local `VFIToolkit-matlab` checkout or replaced by a discovery-first setup
before running the test.

## Run

From the repository root, run:

```matlab
main
```

or from PowerShell:

```powershell
matlab -batch "main"
```

The script prints numerical comparison diagnostics and opens figures comparing
mean assets, standard deviations, and Gini coefficients by age.

## Files

- `main.m`: builds and solves the two model representations, then compares the
  resulting distributions and lifecycle-profile statistics.
- `lifecycle_returnfn.m`: CRRA utility return function used by both models.
- `AGENTS.md`: concise repository aim and context for Codex.
