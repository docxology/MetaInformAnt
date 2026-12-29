"""Exploratory rank associations within genera for planned numeric pairs."""

import numpy as np
import pandas as pd

SCHEMA = """
CREATE TABLE within_genera(
 left_id INTEGER,right_id INTEGER,shared INTEGER,used_species INTEGER,informative_genera INTEGER,
 status TEXT,rho REAL,permutation_p REAL,adjusted_p REAL,
 PRIMARY KEY(left_id,right_id), FOREIGN KEY(left_id,right_id) REFERENCES comparisons
);
"""
DRAWS = 1999


def estimate(groups):
    """Center ranks within each genus, then permute the second set within genera."""
    blocks = []
    for rows in groups:
        if len(rows) < 2:
            continue
        x, y = pd.DataFrame(rows, dtype=float).rank(method="average").to_numpy().T
        if np.ptp(x) and np.ptp(y):
            blocks.append((x - x.mean(), y - y.mean()))
    n = sum(len(x) for x, _ in blocks)
    if n < 12 or len(blocks) < 4:
        return n, len(blocks), "insufficient_support", None, None
    rng = np.random.default_rng(42)
    x, y = map(np.concatenate, zip(*blocks, strict=True))
    observed = float(x @ y)
    norm = float(np.linalg.norm(x) * np.linalg.norm(y))
    null = np.zeros(DRAWS)
    for a, b in blocks:
        # Bound the temporary matrix for unusually large genera.
        for start in range(0, DRAWS, 64):
            chunk = null[start : start + 64]
            shuffled = rng.permuted(np.broadcast_to(b, (len(chunk), len(b))), axis=1)
            chunk += np.einsum("ij,j->i", shuffled, a)
    p = (1 + int(np.count_nonzero(abs(null) >= abs(observed)))) / (DRAWS + 1)
    return n, len(blocks), "screened", observed / norm, p


def screen(db):
    from itertools import groupby

    valid = []
    for i, j, n in db.execute("""SELECT left_id,right_id,shared_species FROM comparisons
        JOIN features a ON a.feature_id=left_id JOIN features b ON b.feature_id=right_id
        WHERE a.kind='numeric' AND b.kind='numeric' ORDER BY left_id,right_id"""):
        rows = db.execute(
            """SELECT name,left_value,right_value FROM paired_values
            WHERE left_id=? AND right_id=? ORDER BY name""",
            (i, j),
        )
        groups = ([(float(r[1]), float(r[2])) for r in group] for _, group in groupby(rows, lambda r: r[0].split()[0]))
        result = estimate(groups)
        db.execute("INSERT INTO within_genera VALUES(?,?,?,?,?,?,?,?,NULL)", (i, j, n, *result))
        if result[-1] is not None:
            valid.append((result[-1], i, j))
    # Benjamini-Hochberg across all eligible pairs in this plan.
    bound = 1.0
    for rank, (p, i, j) in enumerate(sorted(valid, reverse=True)):
        bound = min(bound, p * len(valid) / (len(valid) - rank))
        db.execute("UPDATE within_genera SET adjusted_p=? WHERE left_id=? AND right_id=?", (bound, i, j))
