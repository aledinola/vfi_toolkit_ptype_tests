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

`main.m` expects a local VFI Toolkit checkout to be on the MATLAB path. If
needed, edit the setup line near the top of `main.m` to point to your local
checkout, for example:

```matlab
addpath(genpath('C:\path\to\VFIToolkit-matlab'))
```

Alternatively, add VFI Toolkit to the MATLAB path before running the test.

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
