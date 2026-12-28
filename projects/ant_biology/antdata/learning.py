"""Descriptive comparisons of selected species-level summaries. No imputation."""

import math
from collections import Counter

import pandas as pd

from metainformant.information.metrics.core.syntactic import shannon_entropy_from_counts
from metainformant.math.core.utilities import correlation
from metainformant.multiomics.analysis.descriptive_summary import summarize_omics_block
from metainformant.phenotype.analysis.statistical import calculate_summary_stats
from metainformant.quality.analysis.metrics import detect_outliers

SCHEMA = """
CREATE TABLE features(
 feature_id INTEGER PRIMARY KEY,series TEXT,domain TEXT,trait TEXT,unit TEXT,context TEXT,kind TEXT,reference TEXT,
 matched_species INTEGER, ambiguous_species INTEGER, usable_species INTEGER,
 mean REAL,median REAL, minimum REAL, maximum REAL, entropy_bits REAL,
 UNIQUE(series,domain,trait,unit,context,kind,reference)
);
CREATE TABLE values_by_species(
 feature_id INTEGER REFERENCES features,species_id TEXT REFERENCES species,
 value TEXT,numeric_value REAL,release_id INTEGER,row_no INTEGER,iqr_flag INTEGER,
 PRIMARY KEY(feature_id,species_id),FOREIGN KEY(release_id,row_no) REFERENCES facts
) WITHOUT ROWID;
CREATE TABLE categories(feature_id INTEGER REFERENCES features,category TEXT,n_species INTEGER,
 PRIMARY KEY(feature_id,category));
CREATE TABLE comparisons(
 left_id INTEGER REFERENCES features,right_id INTEGER REFERENCES features,scope TEXT,shared_species INTEGER,
 status TEXT,spearman REAL,omit_min REAL,omit_max REAL,omissions_defined INTEGER,
 PRIMARY KEY(left_id,right_id)
);
CREATE TABLE omissions(
 left_id INTEGER,right_id INTEGER,species_id TEXT REFERENCES species,spearman REAL,
 PRIMARY KEY(left_id,right_id,species_id),FOREIGN KEY(left_id,right_id) REFERENCES comparisons
);
CREATE TABLE strata(
 left_id INTEGER,right_id INTEGER,category TEXT,n_species INTEGER,median REAL,minimum REAL,maximum REAL,
 PRIMARY KEY(left_id,right_id,category),FOREIGN KEY(left_id,right_id) REFERENCES comparisons
);
CREATE VIEW paired_values AS
 SELECT c.left_id,c.right_id,a.species_id,a.name,x.value AS left_value,y.value AS right_value
 FROM comparisons c JOIN values_by_species x ON x.feature_id=c.left_id
 JOIN values_by_species y ON y.feature_id=c.right_id AND x.species_id=y.species_id
 JOIN species_profile a ON a.species_id=x.species_id;
"""


def summarize(db, used):
    """One value per species per comparable study stratum, with ambiguous cells excluded."""
    db.execute("""INSERT INTO features(series,domain,trait,unit,context,kind,reference,matched_species,usable_species)
      SELECT series,domain,trait,unit,context,kind,reference,count(distinct species_id),0
      FROM observations WHERE grain='species' AND kind<>'accession'
      GROUP BY series,domain,trait,unit,context,kind,reference
      ORDER BY series,domain,trait,unit,context,kind,reference""")
    db.execute("""INSERT INTO values_by_species
       SELECT f.feature_id,o.species_id,o.value,CASE WHEN o.kind='numeric' THEN CAST(o.value AS REAL) END,
         o.release_id,o.row_no,0
       FROM observations o JOIN features f USING(series,domain,trait,unit,context,kind,reference)
       WHERE o.grain='species' AND o.species_id IS NOT NULL
       GROUP BY f.feature_id,o.species_id HAVING count(*)=1""")
    for feature in db.execute("SELECT * FROM features").fetchall():
        fid = feature["feature_id"]
        values = db.execute("SELECT * FROM values_by_species WHERE feature_id=? ORDER BY species_id", (fid,)).fetchall()
        db.execute(
            "UPDATE features SET usable_species=?,ambiguous_species=matched_species-? WHERE feature_id=?",
            (len(values), len(values), fid),
        )
        if not values:
            continue
        if feature["kind"] == "category":
            counts = Counter(row["value"] for row in values)
            entropy = float(shannon_entropy_from_counts(dict(counts)))
            db.execute("UPDATE features SET entropy_bits=? WHERE feature_id=?", (entropy, fid))
            db.executemany("INSERT INTO categories VALUES(?,?,?)", [(fid, k, v) for k, v in sorted(counts.items())])
            used.add("information")
            continue
        nums = [v["numeric_value"] for v in values]
        block = summarize_omics_block(pd.DataFrame({feature["trait"]: nums}), feature["domain"])
        used.add("multiomics")
        db.execute(
            "UPDATE features SET mean=?,median=?,minimum=?,maximum=? WHERE feature_id=?",
            (float(block.mean[0]), float(pd.Series(nums).median()), min(nums), max(nums), fid),
        )
        if len(nums) >= 4:
            flags = detect_outliers(nums, method="iqr")["outlier_indices"]
            db.executemany(
                "UPDATE values_by_species SET iqr_flag=1 WHERE feature_id=? AND species_id=?",
                [(fid, values[i]["species_id"]) for i in flags],
            )
            used.add("quality")


def rho(frame):
    if frame.nunique().min() < 2:
        return None
    ranked = frame.rank(method="average")
    result = correlation(ranked.x.to_numpy(), ranked.y.to_numpy())
    if not math.isfinite(result):
        raise ValueError("Nonfinite rank correlation")
    return result


def resolve(db, selector):
    if (
        not isinstance(selector, dict)
        or not {"domain", "series", "trait"} <= selector.keys()
        or not set(selector) <= {"domain", "series", "trait", "unit", "context", "reference", "kind"}
    ):
        raise ValueError("Select one feature by series, domain, trait and optional unit, kind, context or reference")
    where = " AND ".join(f"{key}=?" for key in selector)
    found = db.execute("SELECT * FROM features WHERE " + where, tuple(selector.values())).fetchall()
    if len(found) != 1:
        raise ValueError(f"Expected one species-level feature for {selector}, found {len(found)}")
    return found[0]


def compare(db, pairs, used):
    if not isinstance(pairs, list):
        raise ValueError("Comparisons must be an array of selector pairs")
    seen = set()
    for left, right in pairs:
        a, b = resolve(db, left), resolve(db, right)
        ids = (a["feature_id"], b["feature_id"])
        if ids[0] == ids[1] or tuple(sorted(ids)) in seen:
            raise ValueError("Self comparison or repeated pair")
        seen.add(tuple(sorted(ids)))
        rows = db.execute(
            """SELECT x.value,y.value,x.species_id FROM values_by_species x JOIN values_by_species y USING(species_id)
          WHERE x.feature_id=? AND y.feature_id=? ORDER BY x.species_id""",
            ids,
        ).fetchall()
        frame = pd.DataFrame.from_records(rows, columns=["x", "y", "species_id"]).set_index("species_id")
        for col, feature in zip(("x", "y"), (a, b), strict=True):
            if feature["kind"] == "numeric":
                frame[col] = frame[col].astype(float)
        scope = "within" if a["domain"] == b["domain"] else "across"
        result = None
        omitted = []
        sensitivity = []
        groups = []
        if a["kind"] == b["kind"] == "category":
            raise ValueError("Choose at least one numeric feature per comparison")
        if len(rows) < 5:
            status = "insufficient_overlap"
        elif a["kind"] == b["kind"] == "numeric":
            result = rho(frame)
            status = "constant" if result is None else "descriptive"
            if result is not None:
                used.add("math")
                if len(rows) <= 100:
                    sensitivity = [(*ids, i, rho(frame.drop(i))) for i in frame.index]
                    omitted = [row[-1] for row in sensitivity if row[-1] is not None]
        else:
            label, value = ("x", "y") if a["kind"] == "category" else ("y", "x")
            stats = calculate_summary_stats(frame, value, label)
            used.add("phenotype")
            groups = [
                (*ids, row[label], int(row["count"]), row["median"], row["min"], row["max"])
                for _, row in stats.iterrows()
            ]
            status = "stratified"
        db.execute(
            "INSERT INTO comparisons VALUES(?,?,?,?,?,?,?,?,?)",
            (
                *ids,
                scope,
                len(rows),
                status,
                result,
                min(omitted, default=None),
                max(omitted, default=None),
                len(omitted),
            ),
        )
        db.executemany("INSERT INTO omissions VALUES(?,?,?,?)", sensitivity)
        db.executemany("INSERT INTO strata VALUES(?,?,?,?,?,?,?)", groups)
