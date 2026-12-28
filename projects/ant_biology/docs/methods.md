# Implementation and audit guide

## Atlas pipeline

[main.py](../main.py) supplies the two CLI paths. Its default input is [data/evidence.tsv](../data/evidence.tsv). To test another file without replacing this edition's output, run `uv run --locked python main.py --input data/evidence.tsv --output output/trial`. Keep the input outside the destination.

| Function | Contract |
| --- | --- |
| [atlas.records](../atlas.py) | Read ordered UTF-8 TSV, validate identifiers and ranks, require HTTPS links and resolve distinct topics to parent themes. |
| [atlas.summarize](../atlas.py) | Return the summary and one edge per record and topic. Namespaces keep graph nodes for records and topics distinct. |
| [atlas.inventory](../atlas.py) | Import each public MetaInformAnt package and list its declared exports. Applied methods are identified separately. |
| [atlas.build](../atlas.py) | Stage all six products, compare the input digest before and after the build and replace the manifest last. |
| [report.render](../report.py) | Escape source text and produce a self-contained HTML reading interface. |
| [report.plot_coverage](../report.py) | Save total record counts per topic. The manuscript's figure splits those counts by rank. |

The analysis uses core file handling, ecology for the count of represented species labels, information for entropy, networks for the graph summary, ontology for the four local themes, and visualization for the atlas chart. An import checks package availability only. The inventory makes no claim about optional backends. A warning about unavailable UMAP does not affect these six operations.

## Count semantics

The website lists findings. Its summary counts distinct URLs and distinct species names separately. A source supporting multiple claims could therefore contribute one URL and several records. The 24 records in this edition happen to have 24 distinct URLs. Counting every tag gives 49 links because 23 records have two topics and one has three. Graph nodes comprise 24 record IDs and 17 topic labels. These are editorial associations.

[study.analyze](../study.py) calls the same summary on all entries, species entries and broader entries. It compares link counts with an independent tally. The 14 topics in species entries and eight in broader entries overlap on five topics. The two groups together cover 17. Deletion checks recompute the remaining set of topics for each omitted record. The plant diversification article counts as one family-level entry even though it discusses many plant lineages.

## Auditing a build

The [project overview](../README.md#methods-and-artifacts) lists the six atlas outputs. The atlas manifest records the TSV digest, dependency version and file digests. Replacing the six files is sequential. A reader observing a concurrent build should compare the manifest with all files before using the results. Hashes detect changes relative to the saved receipt. They do not authenticate authorship.

The paper reads the edition TSV directly. Changing the atlas CLI input does not change the paper. The local paper manifest covers chapters, bibliography, configuration, plot, helper code, lockfile, evidence, analysis and both rendered files. Run `uv run --locked python paper.py --verify` after transfer. If the evidence digest changes, review the [curation contract](../data/README.md), revise the text, table and bibliography, and update the edition digest in [config.yaml](manuscript/config.yaml) before regenerating the figure and outputs. A reviewer should check narrative claims and the plotted values against the analysis independently.

## Tests and troubleshooting

Run `uv run --locked pytest -q` in the project. The live paper test needs Pandoc, XeLaTeX and Poppler's `pdftotext`. It skips if a required executable is absent. An ordinary atlas build works without these tools. Citation resolution uses local BibTeX. A blocked external publication link does not prevent rendering. If the shared validator reports stale digests after an edit, render again and check the new receipt. If a Template export destination exists, choose a fresh path to avoid mixing editions.
