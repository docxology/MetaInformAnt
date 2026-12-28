"""Optional Brownian GLS sensitivity analysis on a supplied rooted phylogeny."""

import hashlib
import json
from io import StringIO
from urllib.parse import urlsplit

import numpy as np
from Bio import Phylo

from metainformant.ecology.phylogenetic.diversity import phylogenetic_signal


def covariance(tree, names):
    """Return Brownian covariance in species order and a MetaInformAnt nested tree."""
    if not isinstance(tree, dict) or set(tree) != {"rooted", "newick", "reference"} or tree["rooted"] is not True:
        raise ValueError("Supply a rooted tree with newick, reference and rooted=true")
    url = urlsplit(tree["reference"])
    if url.scheme != "https" or not url.hostname or url.username is not None:
        raise ValueError("An HTTPS tree reference is required")
    if len(names) > 1000:
        raise ValueError("Dense phylogenetic analysis supports at most 1000 matched tips")
    root = Phylo.read(StringIO(tree["newick"]), "newick").root
    matrix = np.zeros((len(names), len(names)))
    order = {name: i for i, name in enumerate(names)}
    seen = set()

    def visit(node):
        length = 0 if node is root else node.branch_length
        if length is None or not np.isfinite(length) or length < 0:
            raise ValueError("Missing, negative or nonfinite branch length")
        if node.is_terminal():
            name = (node.name or "").replace("_", " ")
            if not name or name in seen or length <= 0:
                raise ValueError("Expected unique named tips with positive terminal branches")
            seen.add(name)
            tips = [order[name]] if name in order else []
            nested = {"name": name, "branch_length": length}
        else:
            tips = []
            children = []
            for child in node.clades:
                indices, subtree = visit(child)
                tips.extend(indices)
                children.append(subtree)
            nested = {"children": children, "branch_length": length}
        if tips and length:
            matrix[np.ix_(tips, tips)] += length
        return tips, nested

    _, nested = visit(root)
    if set(names) - seen:
        raise ValueError("Tree lacks cohort species: " + ", ".join(sorted(set(names) - seen)[:5]))
    if not np.any(np.triu(matrix, 1) > 0):
        raise ValueError("No shared branch lengths for this cohort")
    return matrix, nested


def tree_fits(db, spec, subjects, x, y):
    info = spec["tree"]
    names = [r[1] for r in subjects]
    matrix, nested = covariance(info, names)
    digest = hashlib.sha256(info["newick"].encode()).hexdigest()
    signal = phylogenetic_signal(nested, dict(zip(names, y, strict=True)), method="blomberg_k", seed=42)
    # Cholesky whitening implements GLS under covariance proportional to the shared paths.
    transform = np.linalg.cholesky(matrix)
    response = np.linalg.solve(transform, y)
    keys = list(spec["predictors"])
    for model, features in spec["models"].items():
        design = np.column_stack([np.ones(len(y)), *[x[:, keys.index(key)] for key in features]])
        coef, _, rank, _ = np.linalg.lstsq(np.linalg.solve(transform, design), response, rcond=None)
        if rank != design.shape[1]:
            raise ValueError("Tree model has linearly dependent predictors")
        db.execute(
            "INSERT INTO tree_fits VALUES(?,?,?,?,?,?,?)",
            (
                spec["name"],
                model,
                info["reference"],
                digest,
                float(signal["statistic"]),
                float(coef[0]),
                json.dumps(dict(zip(features, coef[1:].tolist(), strict=True)), allow_nan=False),
            ),
        )
