# How exhaust mixing limits waste heat recovery in air-cooled data centers

Version 1.0.0 • [Zenodo archive](https://doi.org/10.5281/zenodo.25206799) • [Source](https://github.com/hamamh66/exhaust-mixing-heat-recovery)

This software compares collection layouts for dry, steady server exhaust at fixed heat input, fixed flow and equal exchanger effectiveness. The calculated penalties are losses of accessible thermal duty. Their integrals have units W K and are not estimates of annual electricity savings.

## Reproduce the site calculations

Use a fresh directory and Python 3.11 or 3.12. Install the packages from requirements.txt. On macOS the XGBoost extension may also require the OpenMP runtime. Run the commands from the directory containing inputs.csv.

    python -m pip install -r requirements.txt
    python analysis.py
    python design.py

The first script reproduces the threshold curves, temperature-based grouping, perturbation calculations and stability certificates. The second enumerates all nonempty unlabeled two-way splits. It checks the peak and integrated losses, then verifies the exergy identity independently by quadrature. The bundled design.csv and Risk.pdf give reference outputs. Run these scripts with Python assertions enabled. The two notebooks are alternative entry points for the baseline site and telemetry calculations. Run design.py separately for the peak and exergy extension.

The position inputs are selected numerical data from Table 1 of [Sarikaya et al., Scientific Reports 15, 24952 (2025)](https://doi.org/10.1038/s41598-025-11048-0). Headers were shortened and the site and rack identifiers repeated for clarity. W denotes power in watts and m3s denotes flow in cubic metres per second. The measured inputs describe two operating points. Recovery duties, temperatures and exergy destruction are calculated, not measured.

## Reproduce the synthetic benchmark

Obtain green_ai_datacenter.csv from the [original dataset page](https://www.kaggle.com/datasets/deeplumiere/hyperscale-data-center-dataset) and place it beside the scripts. The original 100,000-row file must have SHA-256 cc88a5148bc2471f245b69f88596abbec4c18e9497a065516f107456ebb4642a. The benchmark checks this before training.

    python benchmark.py
    python routing.py
    python plot.py

This produces metrics.csv, selection.csv, predictions.npz, routing.csv, permutations.csv and Routing.pdf. The selection set is disjoint from calibration. The nine-stream groups are synthetic and do not represent physical rack measurements. Historical dispatch optimization is outside this release.

## Citation and rights

Use CITATION.cff for the seven creators in manuscript order. The original software is released under the MIT license. The license does not replace the terms of third-party sources. The raw telemetry, manuscript and author correspondence are excluded.
