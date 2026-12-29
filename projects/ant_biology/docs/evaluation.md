# Predicting traits across ant genera

A model plan asks whether a set of species summaries predicts a numeric response for genera withheld during fitting. Start with the [systems inventory](systems.md) and check each candidate feature in `features.csv`. Compare source references, units, caste, season and species concepts before selecting features. Check reuse of occurrence records across sources. A count of the records used to draw a range polygon can explain how sampling affected its area. It would be unavailable when predicting the range of an unsurveyed species.

## Prepare a plan

After loading your registry, save an array like the following as `output/private/models.json`. Replace the example selectors with those in your inventory. Every experiment needs a unique name. Each selector must resolve to a single species-level feature. Add `unit`, `context`, `kind` or `reference` to disambiguate a selector.

```json
[
  {
    "name": "Geographic range and thermal limits",
    "target": {"series":"survey","domain":"spatial","trait":"range_area"},
    "predictors": {
      "upper": {"series":"physiology","domain":"phenotype","trait":"ct_max"},
      "lower": {"series":"physiology","domain":"phenotype","trait":"ct_min"}
    },
    "models": {"upper_only":["upper"],"both":["lower","upper"]},
    "log10": ["target"]
  }
]
```

```sh
uv run --locked python -m antdata systems output/private/evaluation --models output/private/models.json
```

Pass `--db PATH` before `systems` for a nondefault registry. Add `--pairs PATH` after the destination to run descriptive comparisons too. Use a fresh destination for every snapshot. Keep the whole directory private. It includes the registry history, source values and any supplied tree.

- Predictor and model keys start with a lowercase letter and contain lowercase letters, digits or underscores. The keys `target` for a predictor and `baseline` for a model are reserved. Every predictor must occur in a model. Input and response feature IDs must be distinct. A copied or derived response under a different ID can still leak information. Review derivations manually.
- Set optional `log10` to a list of columns with strictly positive values. A categorical filter such as `"where": {"feature":{"series":"survey","domain":"ecology","trait":"habitat"},"equals":"forest"}` limits the whole experiment to exact matches.
- The denominator starts with species having one unambiguous target value. Every model in the experiment uses the same species with unambiguous values for **all** selected predictors. For a larger upper-only cohort, use a separate experiment. Compare errors on identical cohorts and scales. Missing records can bias these estimates.

## Validation design

The project requires 20 complete species and five independent split groups. The default group is the genus. Optional [lineage blocking](taxonomy.md#compare-data-coverage-and-test-sensitivity) supports whole subfamilies and matched cohorts. These operational thresholds do not establish statistical power. By default each genus, taken from the first word of the working scientific name, is held out once. Above 100 groups, ten grouped folds hold out multiple groups together. Genus-weighted MAE still uses genera for all designs. Every training split must have a variable response and at least the larger of ten species or three times the widest model's predictor count. The report records the reason for skipping an experiment.

Within each training fold the predictors are centered and divided by their population standard deviations. A constant column uses scale one. MetaInformAnt's BiologicalRegressor fits ridge regression with an intercept and fixed penalty 1. The baseline is the training response mean. There is no imputation, model tuning or correction for study overlap. Repeated exploration of the same folds can overstate accuracy. Reserve independent data before selecting a model for deployment.

## Inspect a run

Open `index.html` locally. The database and CSVs preserve the following details.

| Output | Interpretation |
| --- | --- |
| `models.json`, `experiments` | Selectors, transformations, cohort counts, fold count and status |
| `eligibility` | Each target species, genus, exclusion or inclusion reason and assigned fold |
| `model_folds` | Training and test sizes, fold MAE and fitted parameters in the listed model column order. Apply stored centers and scales before using ridge coefficients. |
| `predictions` | One actual and one out-of-fold prediction per included species and model on the analysis scale |
| `scores` | Mean absolute error, root mean squared error, mean of per-genus MAEs and skill equal to one minus the ratio of model MSE to baseline MSE |
| `genus_errors` | Per-genus MAE and baseline MAE. Positive gain measures the reduction in absolute error. |
| `tree_fits` | Optional full-cohort coefficients and signal, tree citation and SHA-256 of the UTF-8 Newick string |

An RMSE of 0.30 on a log10 scale corresponds to a factor of about two on the original scale. Errors on different response scales are incomparable. A few large genera can dominate species-weighted metrics. To identify groups where the model did worse, run the following query against `systems.sqlite`.

```sql
SELECT experiment, model, genus, species, gain
FROM genus_errors WHERE gain < 0 ORDER BY gain;
```

## Optional phylogenetic sensitivity

Add a `tree` object with `rooted` set to true, `reference` set to an HTTPS citation and `newick` set to a single rooted Newick string with branch lengths. Record the source tree version, timescale and pruning decisions. The caller must verify rooting and evolutionary meaning. A taxonomy alone does not supply branch lengths.

All included species must be present. Underscores in tip labels become spaces. Tips must be unique, with positive terminal lengths. All non-root lengths must be finite and nonnegative. At least one pair must share positive branch length. Extra tips are allowed. The root stem is ignored. The dense calculation is limited to 1,000 matched species. An invalid tree in an eligible experiment aborts the snapshot. Skipped experiments do not fit or validate a tree.

The covariance between two species is the path length from the root to their most recent common ancestor. Its diagonal is the root-to-tip distance. The analysis reports MetaInformAnt's Blomberg K for the transformed response and fits unpenalized generalized least squares by Cholesky whitening. Coefficients use the transformed predictors before standardization. These full-cohort estimates assume Brownian covariance and do not change the held-out ridge scores. They do not account for tree uncertainty. The [numerical tests](../tests/test_evaluation.py) use a synthetic tree with known covariance.

For background see [Felsenstein (1985)](https://doi.org/10.1086/284325), [Blomberg et al. (2003)](https://doi.org/10.1111/j.0014-3820.2003.tb00285.x) and [Roberts et al. (2017)](https://doi.org/10.1111/ecog.02881).
