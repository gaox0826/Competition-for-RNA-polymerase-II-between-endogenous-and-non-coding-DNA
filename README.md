# Competition-for-RNA-polymerase-II-between-endogenous-and-non-coding-DNA
Mathematical modeling for "Synthetic expansion of non-coding DNA reveals physiological constraints on genome size"

# Article Analysis Code

This folder contains MATLAB code used for the analysis and modeling associated with the manuscript. The scripts reproduce the translation model and the RNA Polymerase II competition/binding model figures from the processed values embedded in each script.

## Contents

| File | Description |
| --- | --- |
| `translation_model.m` | Fits ribosome fraction and mRNA concentration as functions of YAC copy number, fits a growth-rate model, predicts active ribosome fraction, and plots a growth-rate heatmap. |
| `RNAPII competition model.m` | Analyzes RNAP II occupancy and density, estimates relative YAC/yeast binding affinity, fits genome copy number, cell volume, nuclear fraction, nuclear DNA concentration, and RNAP II occupancy models. |
| `color_rgb.mat` | Color palette used by the plotting routines. |
| `adjust_fig_nogrid.m` | Shared helper for consistent figure formatting. |
| `redwhiteblue.mlx` | Custom red-white-blue colormap helper used by heatmap-style plots. |

## Requirements

- MATLAB R2024b or a compatible recent MATLAB release.
- Statistics and Machine Learning Toolbox, required for `fitlm` and `fitnlm`.
- Curve Fitting Toolbox, required for `fit`, `fittype`, `fitoptions`, and `prepareCurveData`.

The scripts use processed numerical values stored directly in the `.m` files. No raw-data files are required to run the included analyses.

## How to Run

Open MATLAB, set the current folder to this `upload` directory, and run:

```matlab
run("translation_model.m")
run("RNAPII competition model.m")
```

The scripts generate figures in MATLAB and print fitted parameter estimates with confidence intervals to the Command Window.

## Analysis Summary

### Translation Model

`translation_model.m` performs the following steps:

1. Fits linear relationships between YAC copy number and ribosome fraction.
2. Fits linear relationships between YAC copy number and mRNA concentration.
3. Uses those fits to estimate a one-parameter growth-rate model.
4. Predicts active ribosome fraction from the fitted model.
5. Visualizes model-predicted growth rate across mRNA concentration and ribosome fraction space.

### RNAP II Competition Model

`RNAPII competition model.m` performs the following steps:

1. Computes RNAP II density over yeast DNA, YAC DNA, and total DNA.
2. Estimates the relative binding affinity ratio `Kd_yac / Kd_yeast`.
3. Fits genome copy number as a function of YAC copy number.
4. Fits cell volume using a saturating nonlinear model.
5. Fits nuclear volume fraction and estimates nuclear DNA concentration.
6. Fits a two-parameter RNAP II occupancy model for yeast and YAC DNA.

## Notes

- Figure formatting depends on `adjust_fig_nogrid.m` and `color_rgb.mat`; keep these helper files in the same folder as the scripts.
- The scripts are intended for reproducible figure generation from processed values, not for reprocessing raw experimental files.
- Confidence intervals are reported as 90% intervals where specified in the scripts.
