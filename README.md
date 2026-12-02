# Analytical summation of rationally weighted associated Legendre series and geoscientific applications

Wolfram Language implementation accompanying the manuscript
**“Analytical summation of rationally weighted associated Legendre series and geoscientific applications.”**

> **Status:** the manuscript is under review and has not been published.
> This repository currently provides the code and example data.
> Documentation and citation details will be expanded after publication.

## Contents

- `package/SumLegendreSeries.wl` — main implementation.
- `package/NumPolyLog.wl` — third-party code:
  https://github.com/munuxi/Multiple-Polylogarithm.
- `Demo_*.nb` — notebook for symbolic formula generation and numerical comparison.
- `Verification_*.nb` — notebooks reproducing the checks reported in the manuscript.
- `Application1_GBVP.nb`, `Application2_coseismic_strain.nb` — worked examples.
- `e12_theta_theta_3km.txt` — data used by `Application2_coseismic_strain.nb`.
- `mcode/` — MATLAB scripts for the verification figures.
- `AppendixB.nb` — notebook for the appendix examples.
- `figures/` — output directory for exported figure files.
- `LICENSE` — MIT license.

## Requirements

- Wolfram Mathematica 15.0 or later.
- MATLAB R2020a or later for the scripts in `mcode/`.

## Usage

Open a notebook in the repository root, start a fresh kernel, and evaluate

```wolfram
dir = NotebookDirectory[];
Get[FileNameJoin[{dir, "package", "SumLegendreSeries.wl"}]];
```

## License

This repository is distributed under the MIT License; see [`LICENSE`](LICENSE).

## Citation

Citation information will be added after the manuscript is published.
