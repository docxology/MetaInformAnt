"""Compare predeclared numeric models with a train-only baseline on unseen genera."""

import json
import re

import numpy as np

from .learning import resolve

SCHEMA = """
CREATE TABLE experiments(
 experiment TEXT PRIMARY KEY, target_id INTEGER REFERENCES features, scale TEXT, target_species INTEGER,
 included INTEGER, genera INTEGER, folds INTEGER, status TEXT, definition TEXT
);
CREATE TABLE eligibility(
 experiment TEXT REFERENCES experiments,species_id TEXT REFERENCES species,genus TEXT,reason TEXT,
 fold INTEGER, PRIMARY KEY(experiment,species_id)
);
CREATE TABLE predictions(
 experiment TEXT, model TEXT, species_id TEXT, actual REAL, predicted REAL,
 PRIMARY KEY(experiment,model,species_id),
 FOREIGN KEY(experiment,species_id) REFERENCES eligibility
);
CREATE TABLE scores(
 experiment TEXT REFERENCES experiments,model TEXT,mae REAL,rmse REAL,genus_mae REAL,skill REAL,
 PRIMARY KEY(experiment,model)
);
CREATE TABLE model_folds(
 experiment TEXT REFERENCES experiments,fold INTEGER,model TEXT,
 training INTEGER,held_out INTEGER,mae REAL,parameters TEXT,
 PRIMARY KEY(experiment,fold,model)
);
CREATE VIEW genus_errors AS
 SELECT e.experiment,p.model,e.genus,e.fold,count(*) AS species,
        avg(abs(p.predicted-p.actual)) AS mae,
        avg(abs(b.predicted-b.actual)) AS baseline_mae,
        avg(abs(b.predicted-b.actual)-abs(p.predicted-p.actual)) AS gain
 FROM eligibility e JOIN predictions p USING(experiment,species_id)
 JOIN predictions b ON b.experiment=e.experiment AND b.species_id=e.species_id AND b.model='baseline'
 GROUP BY e.experiment,p.model,e.genus,e.fold;
CREATE TABLE tree_fits(
 experiment TEXT REFERENCES experiments,model TEXT,reference TEXT,tree_sha256 TEXT,
 target_k REAL,intercept REAL,coefficients TEXT,PRIMARY KEY(experiment,model)
);
"""
TABLES = ("experiments", "eligibility", "predictions", "scores", "model_folds", "genus_errors", "tree_fits")


def validate(spec):
    required = {"name", "target", "predictors", "models"}
    if (
        not isinstance(spec, dict)
        or not required <= spec.keys()
        or spec.keys() - required - {"log10", "where", "tree", "block"}
    ):
        raise ValueError("Provide name, target, predictors, models and optional log10, where, tree or block")
    if not isinstance(spec["name"], str) or not spec["name"].strip():
        raise ValueError("Experiment name required")
    for kind in ("predictors", "models"):
        names = spec[kind]
        if not isinstance(names, dict) or not names or any(not re.fullmatch("[a-z][a-z0-9_]*", name) for name in names):
            raise ValueError(f"Invalid {kind}")
    if spec.get("block", "genus") not in ("genus", "matched_genus", "subfamily"):
        raise ValueError("Expected genus, matched_genus or subfamily block")
    columns = set(spec["predictors"])
    if "target" in columns or "baseline" in spec["models"]:
        raise ValueError("Reserved predictor or model name")
    logs = spec.get("log10", [])
    if not isinstance(logs, list) or not set(logs) <= columns | {"target"}:
        raise ValueError("Unknown log10 column")
    included = set()
    for subset in spec["models"].values():
        if not isinstance(subset, list) or not subset or len(set(subset)) != len(subset) or not set(subset) <= columns:
            raise ValueError("Expected a nonempty list of distinct predictor names")
        included.update(subset)
    if included != columns:
        raise ValueError("Unused predictor would change the common cohort")


def cohort(db, spec):
    """Anchor eligibility to unambiguous target species, then intersect all predictors."""
    features = {k: resolve(db, v) for k, v in {"target": spec["target"], **spec["predictors"]}.items()}
    if any(f["kind"] != "numeric" for f in features.values()):
        raise ValueError("Models require numeric features")
    if len({f["feature_id"] for f in features.values()}) != len(features):
        raise ValueError("Target and predictors must be distinct")
    where = spec.get("where")
    allowed = None
    if where is not None:
        if not isinstance(where, dict) or set(where) != {"feature", "equals"} or not isinstance(where["equals"], str):
            raise ValueError("Select a category feature and equals value")
        field = resolve(db, where["feature"])
        if field["kind"] != "category":
            raise ValueError("Filter must be categorical")
        allowed = {
            r[0]
            for r in db.execute(
                "SELECT species_id FROM values_by_species WHERE feature_id=? AND value=?",
                (field["feature_id"], where["equals"]),
            )
        }
        if not allowed:
            raise ValueError("No matching filter category")
    columns = {
        k: dict(
            db.execute("SELECT species_id,numeric_value FROM values_by_species WHERE feature_id=?", (f["feature_id"],))
        )
        for k, f in features.items()
    }
    names = dict(db.execute("SELECT species_id,name FROM accepted"))
    lineage = {}
    if spec.get("block", "genus") != "genus":
        if not db.execute("SELECT 1 FROM taxonomy_inputs").fetchone():
            raise ValueError("A taxonomy directory is required for lineage blocking")
        lineage = dict(
            db.execute("""SELECT a.species_id,t.subfamily FROM accepted a
            JOIN name_audit t ON t.name=a.name WHERE t.subfamily IS NOT NULL""")
        )
    subjects = []
    excluded = []
    values = []
    for key in sorted(columns["target"]):
        genus = names[key].split()[0]
        missing = [k for k, col in columns.items() if key not in col]
        if allowed is not None and key not in allowed:
            excluded.append((key, genus, "outside_filter", None))
        elif missing:
            excluded.append((key, genus, "missing:" + ",".join(missing), None))
        else:
            if spec.get("block", "genus") != "genus" and key not in lineage:
                excluded.append((key, genus, "unresolved_lineage", None))
                continue
            subjects.append((key, names[key], genus))
            values.append([col[key] for col in columns.values()])
    data = np.array(values, dtype=float).reshape(-1, len(columns))
    if not np.isfinite(data).all():
        raise ValueError("Nonfinite input")
    for i, key in enumerate(columns):
        if key in spec.get("log10", []):
            if np.any(data[:, i] <= 0):
                raise ValueError(f"log10 requires positive {key} values")
            data[:, i] = np.log10(data[:, i])
    return subjects, excluded, data, features["target"]["feature_id"], lineage


def fit_fold(x, y, train, test, indices):
    if not indices:
        return np.full(len(test), y[train].mean()), {"mean": float(y[train].mean())}
    design = x[:, indices]
    center = design[train].mean(axis=0)
    scale = design[train].std(axis=0)
    scale[scale == 0] = 1
    from metainformant.ml.models.regression import BiologicalRegressor

    reg = BiologicalRegressor(algorithm="ridge", alpha=1.0)
    reg.fit((design[train] - center) / scale, y[train])
    prediction = reg.predict((design[test] - center) / scale)
    if not np.isfinite(prediction).all():
        raise ValueError("Nonfinite prediction")
    return prediction, dict(
        center=center.tolist(),
        scale=scale.tolist(),
        intercept=float(reg.model.intercept_),
        coef=reg.model.coef_.tolist(),
    )


def evaluate(db, spec, used):
    """Fit an experiment inside the snapshot transaction and preserve every split."""
    from sklearn.model_selection import GroupKFold

    validate(spec)
    subjects, excluded, data, target, lineage = cohort(db, spec)
    name = spec["name"]
    models = {"baseline": [], **spec["models"]}
    keys = list(spec["predictors"])
    n = len(subjects)
    groups = np.array([r[2] for r in subjects])
    unique, group_index = np.unique(groups, return_inverse=True)
    blocks = groups
    if spec.get("block") == "subfamily":
        blocks = np.array([lineage[key] for key, _, _ in subjects])
        if len(set(zip(groups, blocks, strict=True))) != len(unique):
            raise ValueError("Inconsistent subfamilies within genus")
    block_count = len(np.unique(blocks))
    y, x = data[:, 0], data[:, 1:]
    status = "evaluated"
    folds = []
    if n < 20 or block_count < 5:
        status = "insufficient_support"
    elif np.ptp(y) == 0:
        status = "constant_target"
    else:
        splits = block_count if block_count <= 100 else 10
        folds = list(GroupKFold(n_splits=splits).split(x, y, blocks))
        minimum = max(10, 3 * max(map(len, models.values())))
        if any(len(train) < minimum or np.ptp(y[train]) == 0 for train, _ in folds):
            status = "insufficient_training_variation"
            folds = []
    db.execute(
        "INSERT INTO experiments VALUES(?,?,?,?,?,?,?,?,?)",
        (
            name,
            target,
            "log10" if "target" in spec.get("log10", []) else "identity",
            n + len(excluded),
            n,
            len(unique),
            len(folds),
            status,
            json.dumps(spec),
        ),
    )
    assignments = {int(i): fold for fold, (_, test) in enumerate(folds, 1) for i in test}
    db.executemany(
        "INSERT INTO eligibility VALUES(?,?,?,?,?)",
        [(name, *r) for r in excluded]
        + [(name, key, genus, "complete", assignments.get(i)) for i, (key, _, genus) in enumerate(subjects)],
    )
    if not folds:
        return
    baseline = None
    for model, subset in models.items():
        predicted = np.full(n, np.nan)
        for fold, (train, test) in enumerate(folds, 1):
            preds, params = fit_fold(x, y, train, test, [keys.index(k) for k in subset])
            predicted[test] = preds
            db.execute(
                "INSERT INTO model_folds VALUES(?,?,?,?,?,?,?)",
                (
                    name,
                    fold,
                    model,
                    len(train),
                    len(test),
                    float(np.mean(abs(preds - y[test]))),
                    json.dumps(params, allow_nan=False),
                ),
            )
        errors = abs(y - predicted)
        if not np.isfinite(errors).all():
            raise ValueError("Incomplete predictions")
        mse = float(np.mean(errors**2))
        if not np.isfinite(mse):
            raise ValueError("Nonfinite mean squared error")
        if model == "baseline":
            baseline = mse
        group_mae = np.mean(np.bincount(group_index, weights=errors) / np.bincount(group_index))
        db.execute(
            "INSERT INTO scores VALUES(?,?,?,?,?,?)",
            (
                name,
                model,
                float(errors.mean()),
                float(np.sqrt(mse)),
                float(group_mae),
                1 - mse / baseline if baseline else None,
            ),
        )
        db.executemany(
            "INSERT INTO predictions VALUES(?,?,?,?,?)",
            ((name, model, key, float(y[i]), float(predicted[i])) for i, (key, _, _) in enumerate(subjects)),
        )
    used.add("ml")
    if "tree" in spec:
        from .phylogeny import tree_fits

        tree_fits(db, spec, subjects, x, y)
        used.add("ecology")
