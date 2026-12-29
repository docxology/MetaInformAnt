"""Measure exact-name representation in a taxonomy index across held-out genera."""

import json
import math

import numpy as np

TABLES = (
    "catalog_inventory",
    "checklist_coverage",
    "area_inventory",
    "coverage_predictions",
    "coverage_folds",
    "coverage_scores",
)

SCHEMA = """
CREATE VIEW catalog_inventory AS
 SELECT a.name,substr(a.name,1,instr(a.name,' ')-1) genus,a.decision,a.subfamily,a.tax_id,a.species_id,
 c.name IS NOT NULL AS candidate,e.id AS listed_id,e.year AS description_year,
 g.n AS area_labels,e.reference,
 CASE WHEN a.decision NOT IN ('both','checklist') THEN 'outside_cohort'
      WHEN e.year IS NULL THEN 'missing_year'
      WHEN g.n IS NULL THEN 'missing_area_labels'
      ELSE 'eligible' END AS eligibility
 FROM name_audit a LEFT JOIN candidate_names c ON a.name=c.name
 LEFT JOIN name_evidence e ON a.name=e.name AND e.status='listed' AND a.listed=1
 LEFT JOIN (SELECT evidence_id,count(*) n FROM area_mentions GROUP BY evidence_id) g ON g.evidence_id=e.id
 ORDER BY a.name;
CREATE VIEW checklist_coverage AS
 SELECT genus,count(*) spellings,sum(candidate) candidate_names,count(species_id) registered,
 sum(decision='both') both,sum(decision='checklist') checklist_only,sum(decision='ncbi') ncbi_only,
 sum(decision='conflict') conflicts,sum(eligibility='eligible') eligible
 FROM catalog_inventory GROUP BY genus ORDER BY genus;
CREATE VIEW area_inventory AS
 SELECT m.area,count(*) listed_names,count(distinct c.genus) genera,count(c.tax_id) ncbi_matches
 FROM area_mentions m JOIN catalog_inventory c ON c.listed_id=m.evidence_id
 WHERE c.decision IN ('both','checklist') GROUP BY m.area ORDER BY listed_names DESC,m.area;
CREATE TABLE coverage_predictions(
 name TEXT REFERENCES name_audit,genus TEXT,fold INTEGER,model TEXT,observed INTEGER,probability REAL,
 PRIMARY KEY(name,model));
CREATE TABLE coverage_folds(
 fold INTEGER,model TEXT,training INTEGER,held_out INTEGER,parameters TEXT,PRIMARY KEY(fold,model));
CREATE TABLE coverage_scores(
 model TEXT PRIMARY KEY,n INTEGER,genera INTEGER,folds INTEGER,brier REAL,genus_brier REAL,skill REAL);
"""


def evaluate(db, used):
    """Fixed logistic comparisons on one matched cohort. No training on test genera."""
    from sklearn.model_selection import GroupKFold

    rows = db.execute("""SELECT name,genus,description_year,area_labels,tax_id IS NOT NULL
            FROM catalog_inventory WHERE eligibility='eligible' ORDER BY name""").fetchall()
    n = len(rows)
    groups = np.asarray([r[1] for r in rows])
    unique, index = np.unique(groups, return_inverse=True)
    if n < 20 or len(unique) < 5:
        return "insufficient_support"
    folds = list(GroupKFold(n_splits=min(10, len(unique))).split(groups, groups=groups))
    y = np.array([r[4] for r in rows])
    if any(min(np.bincount(y[train], minlength=2)) < 5 for train, _ in folds):
        return "insufficient_classes"

    from metainformant.ml.models.classification import BiologicalClassifier

    x = np.array([[r[2], math.log10(r[3])] for r in rows])
    for model, indices in (("prevalence", []), ("year", [0]), ("areas", [1]), ("combined", [0, 1])):
        probabilities = np.full(n, np.nan)
        for fold, (train, test) in enumerate(folds, 1):
            if not indices:
                mean = float(y[train].mean())
                probabilities[test] = mean
                params = {"prevalence": mean}
            else:
                design = x[:, indices]
                center = design[train].mean(axis=0)
                scale = design[train].std(axis=0)
                scale[scale == 0] = 1
                clf = BiologicalClassifier(algorithm="logistic_regression", random_state=42, tol=1e-8)
                clf.fit((design[train] - center) / scale, y[train])
                probabilities[test] = clf.predict_proba((design[test] - center) / scale)[:, 1]
                params = dict(
                    center=center.tolist(),
                    scale=scale.tolist(),
                    intercept=float(clf.model.intercept_[0]),
                    coef=clf.model.coef_[0].tolist(),
                )
            db.execute(
                "INSERT INTO coverage_folds VALUES(?,?,?,?,?)",
                (fold, model, len(train), len(test), json.dumps(params, allow_nan=False)),
            )
            db.executemany(
                "INSERT INTO coverage_predictions VALUES(?,?,?,?,?,?)",
                ((rows[i][0], rows[i][1], fold, model, int(y[i]), float(probabilities[i])) for i in test),
            )
        if not np.all((probabilities >= 0) & (probabilities <= 1)):
            raise ValueError("Incomplete or invalid coverage predictions")
        errors = (probabilities - y) ** 2
        score = float(np.mean(errors))
        genus_score = float(np.mean(np.bincount(index, weights=errors) / np.bincount(index)))
        if not indices:
            baseline = score
        db.execute(
            "INSERT INTO coverage_scores VALUES(?,?,?,?,?,?,?)",
            (model, n, len(unique), len(folds), score, genus_score, 1 - score / baseline),
        )
    used.add("ml")
    return "evaluated"
