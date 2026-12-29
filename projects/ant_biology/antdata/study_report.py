"""Offline summary of coverage, comparisons and their supporting records."""

import json
from html import escape


def format_cell(value):
    if value is None:
        return "—"
    if isinstance(value, float):
        return f"{value:.4g}"
    return escape(str(value))


def table(labels, rows):
    head = "".join(f'<th scope="col">{escape(s)}</th>' for s in labels)
    body = "".join("<tr>" + "".join(f"<td>{format_cell(v)}</td>" for v in row) + "</tr>" for row in rows)
    return f'<div class="scroll"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def report(db, summary):
    parts = [
        """<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Ant biology | Comparative evidence</title>
<style>
body{max-width:1100px;margin:auto;padding:3vw;background:#f8f7ef;color:#193e35;font:16px/1.5 system-ui}
h1,h2{font-family:Georgia,serif;font-weight:400;line-height:1.1;margin:.6em 0}
h1{font-size:clamp(2.5rem,6vw,4.7rem);letter-spacing:-.04em}h2{font-size:2rem;margin-top:1.4em}
strong,a{color:#99421f}nav{display:flex;flex-wrap:wrap;gap:1.3em;border-block:1px solid #97ada5;padding:1em 0}
p{max-width:80ch}details{border-top:1px solid #acbdb6;padding:1rem 0}
summary{cursor:pointer;font-weight:600;overflow-wrap:anywhere}summary span{color:#904420}
.scroll{overflow:auto}table{border-collapse:collapse;text-align:left;width:100%;font-variant-numeric:tabular-nums}
th,td{padding:.52em .75em;border-bottom:1px solid #d3dbd4;vertical-align:top;font-size:.9rem}
th{color:white;background:#225448}td:first-child{font-weight:550}tbody tr:nth-child(odd){background:#fff}
</style><main><strong>FORMICIDAE &nbsp; / &nbsp; PRIVATE STUDY</strong><h1>Comparative evidence</h1>""",
        f"""<p>{summary["registered_species"]} species on the working checklist · {summary["species_with_observations"]} with structured observations · {summary["observations"]} observation rows · {summary["unresolved"]} unresolved</p>
    <nav><a href="#coverage">Coverage</a>{'<a href="#models">Models</a>' if summary["experiments"] else ""}<a href="#pairs">Comparisons</a><a href="#features">Features</a><a href="#methods">Methods</a></nav>
    <h2 id="coverage">What is available?</h2>
    <p>{summary["domains_with_rows"]} domains have matched records. {summary["domains_with_species_features"]} have usable species summaries. Accessions include publication and catalog links. They establish no measured value. A gap indicates missing evidence in this snapshot.</p>""",
    ]
    rows = db.execute("""SELECT module,matched_species,numeric_rows,category_rows,accession_rows,unresolved_rows
      FROM module_inventory WHERE role='domain' ORDER BY matched_species DESC,module""")
    parts.append(table(["Domain", "Species", "Numeric", "Category", "Accessions", "Unresolved"], rows))
    if summary["catalog_names"]:
        parts.append(f"""<h2>Reference catalogue</h2>
        <p>{summary["catalog_names"]:,} distinct scientific name spellings across the registry, candidate list,
        reference tables and binomial NCBI species labels. These include historical and disputed names.
        The checklist remains unchanged.</p>""")
        parts.append(
            table(
                ["Decision", "Names", "Registered"],
                db.execute("""SELECT decision,count(*),count(species_id)
                FROM name_audit GROUP BY decision ORDER BY count(*) DESC,decision"""),
            )
        )
        parts.append("""<details><summary>Geographic labels</summary><p>Most frequent labels across unconflicted
        checklist entries. Overlapping areas, incomplete indexing and editorial choices limit interpretation.
        Counts cannot establish regional species richness.</p>""")
        parts.append(
            table(
                ["Label", "Listed names", "Genera", "NCBI matches"], db.execute("SELECT * FROM area_inventory LIMIT 20")
            )
        )
        parts.append("</details>")
    if summary["coverage_models"] == "evaluated":
        parts.append("""<h2>Which checklist names appear in NCBI?</h2>
        <p>Models estimate an exact spelling match at species rank. Each genus is held out once. The baseline is
        the training match rate. Smaller Brier scores mean better probability predictions. Genus Brier weights
        genera equally. The outcome concerns database representation and does not establish name validity or genomic coverage.</p>""")
        parts.append(
            table(
                ["Model", "Names", "Genera", "Folds", "Brier", "Genus Brier", "Skill"],
                db.execute("SELECT * FROM coverage_scores ORDER BY rowid"),
            )
        )
    elif summary["coverage_models"] != "not_requested":
        parts.append("<p>Coverage analysis skipped · " + escape(summary["coverage_models"].replace("_", " ")) + "</p>")
    if summary["taxonomy_checked"]:
        parts.append("""<h2>Candidate name audit</h2><p>Both means an exact NCBI species name and a listed checklist name.
        An index page alone provides a lead for review. Missing evidence can reflect incomplete source coverage.
        No match here changes a species ID. See candidate_audit.csv and name_evidence.csv for individual results.</p>""")
        parts.append(
            table(
                ["Evidence", "Names", "With study records"],
                db.execute("""
            SELECT decision,count(*),sum(evidence_rows>0) FROM candidate_audit GROUP BY decision ORDER BY count(*) DESC,decision"""),
            )
        )
    parts.append("""<details><summary>Cross-domain measurement availability</summary>
      <p>Usable species have unambiguous species summaries in both domains. The best pair is the largest overlap
      between two numeric features. This table shows positive overlaps. See domain_readiness.csv for all pairs.</p>""")
    parts.append(
        table(
            ["Domains", "Usable species", "Both numeric", "Best pair", "Features"],
            db.execute("""
      SELECT d.domain_a||' × '||d.domain_b,shared_species,shared_numeric,best_numeric_overlap,
       a.trait||' × '||b.trait FROM domain_readiness d LEFT JOIN features a ON d.feature_a=a.feature_id
       LEFT JOIN features b ON d.feature_b=b.feature_id WHERE shared_species>0
       ORDER BY best_numeric_overlap DESC,shared_species DESC,domain_a,domain_b"""),
        )
    )
    parts.append("</details>")
    parts.append("""<details><summary>How much overlap survives the loss of one source or genus?</summary>
      <p>Each minimum removes one entire series or genus at a time. The expected count assumes
      independent sampling within each genus on the working checklist. Shared coverage can reflect
      editorial or sampling choices. Different series may reuse the same underlying data.</p>""")
    parts.append(
        table(
            [
                "Domains",
                "Shared",
                "Expected",
                "Different series",
                "Minimum after series loss",
                "Limiting series",
                "Minimum after genus loss",
                "Largest genus",
            ],
            db.execute("""SELECT domain_a||' × '||domain_b,shared_species,expected_within_genera,
            distinct_series_species,min_after_series_drop,limiting_series,min_after_genus_drop,largest_genus
            FROM domain_support WHERE shared_species>0 ORDER BY shared_species DESC,domain_a,domain_b"""),
        )
    )
    parts.append("</details>")
    if summary["within_genus_pairs"]:
        parts.append("""<h2>Within-genus comparisons</h2><p>Only genera with variation in both traits contribute.
        We center ranks within each genus and shuffle the second trait within genera 1,999 times.
        Adjusted values use Benjamini–Hochberg across eligible pairs. Shared protocols and study selection
        still affect these exploratory results.</p>""")
        parts.append(
            table(
                ["Features", "Species", "Genera", "Pooled ρ", "Within-genus r", "Adjusted p"],
                db.execute("""
        SELECT a.series||' / '||a.trait||' × '||b.series||' / '||b.trait,w.used_species,w.informative_genera,
        c.spearman,w.rho,w.adjusted_p FROM within_genera w JOIN comparisons c USING(left_id,right_id)
        JOIN features a ON a.feature_id=w.left_id JOIN features b ON b.feature_id=w.right_id
        WHERE w.status='screened' ORDER BY w.adjusted_p,w.left_id,w.right_id"""),
            )
        )
    if summary["genark_assemblies"]:
        parts.append(f"""<details><summary>GenArk · {summary["genark_assemblies"]} assembly records · {summary["selected_species"]} matched species with a selected reference</summary>
        <p>Counts above include assembly records and selected species summaries of the same values.
        Only species summaries enter the comparisons. RefSeq track counts describe annotations and do not measure expression.
        The first 100 records appear below. See genark_assemblies.csv for the full inventory.</p>""")
        parts.append(
            table(
                ["Name", "Assembly", "BioSample", "BioProject", "Date", "Use"],
                db.execute("""
        SELECT taxon,accession,biosample,bioproject,assembly_date,
        CASE WHEN species_id IS NULL THEN 'Review' WHEN selected THEN 'Selected' ELSE 'Archive' END
        FROM genark_assemblies ORDER BY taxon,series,accession LIMIT 100"""),
            )
        )
        parts.append("</details>")
    if summary["candidate_names"]:
        parts.append(f"""<details><summary>Name review · {summary["candidate_names"]} distinct candidates · {summary["linked_candidates"]} linked</summary>
        <p>Candidate lists do not establish acceptance, current distribution or biological observations.
        Pending with evidence counts unlinked names with other study records under that spelling.
        See candidate_names.csv and the original citations in records.</p>""")
        parts.append(
            table(["Genus", "Names", "Linked", "Pending with evidence"], db.execute("SELECT * FROM candidate_genera"))
        )
        parts.append("</details>")
    experiments = db.execute(
        "SELECT e.*,f.trait,f.unit FROM experiments e JOIN features f ON e.target_id=f.feature_id ORDER BY e.rowid"
    ).fetchall()
    if experiments:
        parts.append("""<h2 id="models">Prediction across genera</h2>
        <p>Each validation fold holds out whole genera. Compare each fixed ridge model with the mean target of its training fold. Errors are reported on the indicated target scale.
        Lower mean absolute error (MAE) is better. Genus MAE weights each genus equally. Positive skill means lower squared error than the baseline. Genera improved counts genera with lower MAE than the baseline.
        Shared studies and ancestry beyond genus can still influence the results.</p>""")
        for run in experiments:
            key = run["experiment"]
            parts.append(f"""<details open><summary>{escape(key)} · <span>{run["included"]} species · {run["genera"]} genera</span></summary>
            <p>Target {escape(run["trait"])} ({escape(run["unit"])}), {run["scale"]} scale. {run["target_species"] - run["included"]} target species excluded by filters, missing predictors or lineage checks.
            {run["folds"]} folds · {run["status"].replace("_", " ")}.</p>""")
            spec = json.loads(run["definition"])

            parts.append(f"<p>Validation groups · {escape(spec.get('block', 'genus').replace('_', ' '))}</p>")

            def describe(key):
                item = spec["predictors"][key]
                trait = escape(item["series"] + " / " + item["trait"])
                return f"log10({trait})" if key in spec.get("log10", []) else trait

            for label, cols in spec["models"].items():
                parts.append(f"<div><b>{escape(label)}</b> · {', '.join(map(describe, cols))}</div>")
            if "where" in spec:
                field = spec["where"]
                parts.append(f"<p>Filter · {escape(field['feature']['trait'])} = {escape(field['equals'])}</p>")
            if run["status"] == "evaluated":
                parts.append(
                    table(
                        ["Model", "MAE", "RMSE", "Genus MAE", "Skill", "Genera improved"],
                        db.execute(
                            """SELECT s.model,s.mae,s.rmse,s.genus_mae,s.skill,
                CASE WHEN s.model!='baseline' THEN sum(g.gain>0) END FROM scores s JOIN genus_errors g USING(experiment,model)
                WHERE s.experiment=? GROUP BY s.model ORDER BY s.model='baseline' DESC,s.model""",
                            (key,),
                        ),
                    )
                )
            parts.append("</details>")
        if summary["tree_models"]:
            parts.append(
                "<p>See tree_fits.csv for the separate full-cohort phylogenetic fits. Those coefficients are descriptive.</p>"
            )
    parts.append("""<h2 id="pairs">Comparisons</h2><p>Each species contributes once per comparison. Expand a pair to see its supporting values.
    Spearman ρ describes rank association. The omission range shows the effect of dropping one species at a time for up to 100 species.
    Small samples, shared ancestry, study selection and differences in measurement limit generalization. These summaries cannot establish causes.</p>""")
    features = {r["feature_id"]: r for r in db.execute("SELECT * FROM features")}
    for row in db.execute("SELECT * FROM comparisons ORDER BY scope,left_id,right_id"):
        ids = (row["left_id"], row["right_id"])
        a, b = [features[i] for i in ids]
        left, right = [escape(f"{f['trait']} ({f['unit']}, {f['series']})") for f in (a, b)]
        label = escape(row["status"].replace("_", " "))
        if row["spearman"] is not None:
            label = "ρ " + format_cell(row["spearman"])
        parts.append(f"""<details><summary>{left} × {right} · <span>{label} · n = {row["shared_species"]}</span></summary>
           <p>{escape(row["scope"]).capitalize()} domains · <a href="{escape(a["reference"])}">Left source</a> · <a href="{escape(b["reference"])}">Right source</a></p>""")
        if row["omissions_defined"]:
            parts.append(
                f"<p>Omission range {format_cell(row['omit_min'])} to {format_cell(row['omit_max'])} ({row['omissions_defined']} defined)</p>"
            )
        if row["status"] == "stratified":
            parts.append(
                table(
                    ["Category", "Species", "Median", "Min", "Max"],
                    db.execute(
                        "SELECT category,n_species,median,minimum,maximum FROM strata WHERE left_id=? AND right_id=? ORDER BY category",
                        ids,
                    ),
                )
            )
        if row["shared_species"] > 100:
            parts.append("<p>First 100 shared species shown. See paired_values.csv for all values.</p>")
        parts.append(
            table(
                ["Species", "Left", "Right", "ρ if omitted"],
                db.execute(
                    """SELECT p.name,p.left_value,p.right_value,o.spearman
        FROM paired_values p LEFT JOIN omissions o USING(left_id,right_id,species_id)
        WHERE p.left_id=? AND p.right_id=? ORDER BY p.name LIMIT 100""",
                    ids,
                ),
            )
        )
        parts.append("</details>")
    if not summary["comparisons"]:
        parts.append("<p>No feature pairs selected.</p>")
    parts.append(
        """<h2 id="features">Species summaries</h2><p>Missing and ambiguous species are excluded. IQR flags do not remove outliers. See the features table for units, context and citations.</p>"""
    )
    parts.append(
        table(
            ["Series", "Trait", "Unit", "Used", "Ambiguous", "Median", "Min", "Max", "Entropy (bits)"],
            db.execute(
                """SELECT series,trait,unit,usable_species,ambiguous_species,median,minimum,maximum,entropy_bits FROM features ORDER BY feature_id"""
            ),
        )
    )
    parts.append(
        '<h2 id="methods">Module audit</h2><p>Applied indicates a method ran in this report. The input column describes the intended evidence for each domain or the role of a service.</p>'
    )
    parts.append(
        table(
            ["Module", "Role", "Applied", "Input or function"],
            db.execute(
                "SELECT module,role,CASE applied WHEN 1 THEN 'Yes' ELSE '—' END,requirement FROM module_inventory ORDER BY module"
            ),
        )
    )
    parts.append("</main></html>")
    return "\n".join(parts)
