"""Render a self-contained reading list and a separate topic coverage figure."""

from html import escape
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure

from metainformant.visualization.plots.basic import bar_plot


def plot_coverage(counts: dict[str, int], path: Path) -> None:
    ordered = sorted(counts, key=lambda topic: (-counts[topic], topic))
    fig = Figure(figsize=(10, 4.6), layout="constrained")
    ax = bar_plot(ordered, np.array([counts[t] for t in ordered]), ax=fig.subplots(), color="#186458")
    ax.set(ylabel="Records", title="Reading list coverage by topic")
    ax.tick_params(axis="x", labelrotation=45)
    for label in ax.get_xticklabels():
        label.set_horizontalalignment("right")
    ax.yaxis.get_major_locator().set_params(integer=True)
    fig.savefig(path, dpi=150)


def render(rows: list[dict], summary: dict, modules: list[dict]) -> str:
    def options(field: str) -> str:
        values = {v for row in rows for v in row[field]}
        return "".join(f"<option>{escape(value)}</option>" for value in sorted(values))

    entries = []
    for row in sorted(rows, key=lambda r: (r["taxon"], r["id"])):
        name = escape(row["taxon"])
        tags = escape("|".join(row["topics"]))
        themes = escape("|".join(row["themes"]))
        entries.append(
            f'<article id="{escape(row["id"])}" data-topics="{tags}" data-themes="{themes}">'
            f"<div><h2>{name}</h2><small>{escape(row['rank'])} · {escape(row['evidence'])}</small></div>"
            f"<div><p>{escape(row['finding'])}</p><strong>{tags.replace('|', ' / ')}</strong></div>"
            f'<a href="{escape(row["source"])}" aria-label="Read source for {name}">Source ↗</a></article>'
        )
    inventory = "".join(
        f"<li><code>{escape(m['module'])}</code> — {escape(m['purpose'])} ({len(m['exports'])} exports)</li>"
        for m in modules
    )
    return f"""<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Ant biology · Reading atlas</title>
<style>
body{{background:#faf8f1;color:#173e37;font:17px/1.55 system-ui;margin:0 auto;padding:4vw;max-width:1070px}}
header{{border-top:5px solid;padding:1.5rem 0}}h1,h2{{font-family:Georgia,serif;font-weight:400;margin:0}}
h1{{font-size:clamp(3rem,8vw,6rem);letter-spacing:-.05em;line-height:1.1}}h2{{font-size:1.4rem;font-style:italic}}
strong,small,summary{{font-size:.88rem}}strong,a{{color:#95401f}}header p{{max-width:68ch}}
nav,article{{display:grid;grid-template-columns:1fr 2fr auto;gap:1.4rem;align-items:start}}
article,details{{border-top:1px solid #aac1b8;padding:1.4rem 0}}article[hidden]{{display:none}}p{{margin:0 0 .5rem}}
nav{{grid-template-columns:2fr 1fr 1fr auto;gap:.7rem}}button,select,input{{border:1px solid #628276;
background:white;border-radius:.4rem;padding:.7rem;color:inherit;font:inherit;min-width:0}}
button,summary{{cursor:pointer}}button{{background:#173e37;color:white}}output{{display:block;margin:1rem 0}}
@media(max-width:750px){{article,nav{{grid-template-columns:1fr;gap:.5rem}}}}
</style><header><strong>FORMICIDAE &nbsp; / &nbsp; READING ATLAS</strong>
<h1>Ant biology</h1>
<p>{summary["sources"]} sources · {summary["represented_species"]} named species · {len(summary["by_topic"])} topics</p>
<p>Explore how ants move, build and live together. Each entry summarizes one source.
Counts describe this collection, not abundance in nature. Follow the citation for study conditions and limitations.</p></header>
<nav aria-label="Filter evidence"><input type="search" id="query" placeholder="Search a taxon or finding" aria-label="Search">
<select id="themes" aria-label="Theme"><option value="">All themes</option>{options("themes")}</select>
<select id="topics" aria-label="Topic"><option value="">All topics</option>{options("topics")}</select>
<button id="clear">Reset</button></nav><output id="count" aria-live="polite">{len(rows)} records</output>
<main>{"".join(entries)}</main>
<details><summary>MetaInformAnt coverage · {len(modules)} packages</summary><ul>{inventory}</ul></details>
<script>
const filters = Array.from(document.querySelectorAll("input,select"));
const cards = Array.from(document.querySelectorAll("article"));
function update() {{
  const [q,theme,topic] = filters.map(e => e.value.trim());
  let n = 0;
  for (const card of cards) {{
    card.hidden = !card.textContent.toLowerCase().includes(q.toLowerCase()) ||
      (theme !== "" && !card.dataset.themes.split("|").includes(theme)) ||
      (topic !== "" && !card.dataset.topics.split("|").includes(topic));
    if (!card.hidden) n++;
  }}
  document.getElementById("count").textContent = n ? n + " of " + cards.length + " records" : "No matches. Try resetting the filters.";
}}
filters.forEach(e => e.addEventListener("input",update));
document.getElementById("clear").onclick = () => {{ filters.forEach(e => e.value=""); update(); }};
update();
</script></html>"""
