"""Separate joint measurement coverage from correlated biological variation."""

from collections import Counter, defaultdict


def evaluate(db):
    """Summarize source and genus dependence over all domain pairs, including empty ones."""
    db.execute("""CREATE TABLE domain_support(
        domain_a TEXT, domain_b TEXT, shared_species INTEGER, shared_genera INTEGER,
        distinct_series_species INTEGER, min_after_series_drop INTEGER, limiting_series TEXT,
        min_after_genus_drop INTEGER, largest_genus TEXT, expected_within_genera REAL,
        PRIMARY KEY(domain_a,domain_b),
        FOREIGN KEY(domain_a,domain_b) REFERENCES domain_readiness)""")
    genus = {sid: name.split()[0] for sid, name in db.execute("SELECT species_id,name FROM accepted")}
    totals = Counter(genus.values())
    sources = defaultdict(lambda: defaultdict(set))
    for domain, sid, series in db.execute("""SELECT DISTINCT domain,species_id,series
        FROM values_by_species JOIN features USING(feature_id)"""):
        sources[domain][sid].add(series)
    margins = {key: Counter(genus[sid] for sid in items) for key, items in sources.items()}
    for a, b, n in db.execute("SELECT domain_a,domain_b,shared_species FROM domain_readiness ORDER BY 1,2"):
        left, right = sources[a], sources[b]
        shared = left.keys() & right.keys()
        if len(shared) != n:
            raise ValueError("Domain support disagrees with feature coverage")
        genera = Counter(genus[sid] for sid in shared)
        losses = Counter()
        separate = 0
        for sid in shared:
            x, y = left[sid], right[sid]
            separate += len(x | y) > 1
            # Removing a series loses a species if it is the sole support on either side.
            losses.update(set().union(*(s for s in (x, y) if len(s) == 1)))
        worst = min(losses, key=lambda s: (-losses[s], s), default=None)
        largest = min(genera, key=lambda g: (-genera[g], g), default=None)
        first, second = margins.get(a, {}), margins.get(b, {})
        expected = sum(first[g] * second[g] / totals[g] for g in sorted(first.keys() & second.keys()))
        db.execute(
            "INSERT INTO domain_support VALUES(?,?,?,?,?,?,?,?,?,?)",
            (a, b, n, len(genera), separate, n - losses[worst], worst, n - genera[largest], largest, expected),
        )
