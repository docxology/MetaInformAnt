"""Quantify indexing coverage in the curated ant bibliography."""

from collections import Counter
from pathlib import Path

from atlas import summarize
from matplotlib.figure import Figure
from matplotlib.ticker import MaxNLocator


def analyze(rows: list[dict]) -> dict:
    """Compare taxonomic scopes and audit the effect of deleting individual records."""
    groups = {
        "All records": rows,
        "Species": [r for r in rows if r["rank"] == "species"],
        "Family or genus": [r for r in rows if r["rank"] != "species"],
    }
    scopes = {}
    for name, group in groups.items():
        if not group:
            raise ValueError(f"Scope has no evidence: {name}")
        stats, edges = summarize(group)
        counts = Counter(t for row in group for t in row["topics"])
        if stats["topic_links"] != len(edges) or len(edges) != counts.total() or stats["by_topic"] != counts:
            raise ValueError(f"Graph and table disagree for {name}")
        scopes[name] = stats
    all_topics = scopes["All records"]["by_topic"].keys()
    lost = {}
    for row in rows:
        retained = {t for other in rows if other["id"] != row["id"] for t in other["topics"]}
        lost[row["id"]] = sorted(all_topics - retained)
    return {
        "scopes": scopes,
        "lost_without_broader_records": sorted(all_topics - scopes["Species"]["by_topic"].keys()),
        "lost_by_record_removed": lost,
        "tags_per_record": dict(Counter(str(len(row["topics"])) for row in rows)),
    }


def table_rows(study: dict) -> list[str]:
    return [
        f"| {name} | {s['records']} | {s['topic_links']} | {len(s['by_topic'])} | {s['topic_entropy_bits']:.3f} |"
        for name, s in study["scopes"].items()
    ]


def figure(study: dict, path: Path) -> None:
    scopes = study["scopes"]
    totals = scopes["All records"]["by_topic"]
    topics = sorted(totals, key=lambda t: (-totals[t], t))
    species = [scopes["Species"]["by_topic"].get(t, 0) for t in topics]
    broader = [scopes["Family or genus"]["by_topic"].get(t, 0) for t in topics]
    fig = Figure(figsize=(7.2, 5.2), layout="constrained")
    ax = fig.subplots()
    ax.barh(topics, species, height=0.67, color="#105950", label="Species")
    ax.barh(topics, broader, left=species, height=0.67, color="#DF9447", label="Family or genus")
    ax.invert_yaxis()
    ax.set_xlabel("Records carrying the topic")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.grid(axis="x", color="#d9deda", linewidth=0.6)
    ax.set_axisbelow(True)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=5)
    ax.legend(loc="lower right", frameon=False)
    fig.savefig(path, dpi=200)
