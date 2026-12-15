# Stripe rust and retrospective winter wheat yield estimation

This directory accompanies *Context-dependent value of stripe rust assessments for winter wheat yield estimation across field trials*. The analysis compares yield estimates with and without observed disease inputs. Germany contributes 12,360 paired plots across 21 site-years. Washington State University (WSU) contributes 767 plots and 3,451 assessments at one farm across 2023–2026. The US analyses use separate models.

## Required inputs

The public checkout contains code, a model configuration and an [input inventory](INPUTS.csv) with schemas, record counts and SHA256 digests. It omits all five plot-level CSVs, including paired predictions with observed outcomes. The historical German files elsewhere in this repository are not substitutes. The public checkout alone cannot reproduce the results.

Source records come from [Wang et al., BRIWECS v1](https://doi.org/10.6084/m9.figshare.27910269.v1) and [WSU winter wheat yield loss trial EXP162](https://striperust.wsu.edu/nursery-data/). These archives do not supply the processed inputs or predictions directly. This workflow starts after linkage and original prediction generation. If you have authorised access to the matching research package, copy its five CSVs into data/ and check them against INPUTS.csv.

## Run from this directory

Use Python 3.12 in an isolated environment and install dependencies with `python -m pip install -r requirements.txt`. Work in a disposable copy because runs write outputs.

- `python run_all.py --frozen-only` checks paired units and computes summaries and diagnostics from frozen predictions without model fitting.
- `python run_all.py` also fits sensitivity models, aggregates results and draws Figures 1–5. This can take substantial CPU time. The historical JSON supplies models.CatBoost defaults only. See scripts/refit.py for overrides and scripts/frozen_analysis.py for summary settings.
- Results go to results/ and figure exports to figures/. The environment variable JPDP_THREADS controls CatBoost threads.

The ten Python files are original project code under the [MIT License](../LICENSE). The [scope register](../MIT_CODE_SCOPE.csv) excludes data, configuration, outputs and external dependencies.
