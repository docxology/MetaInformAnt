"""Build and audit a local species database. Network access requires a separate fetch command."""

import argparse
import json
import zipfile
from contextlib import closing
from pathlib import Path

from .benchmark import benchmark, systems_benchmark
from .export import export
from .fetch import URLS, acquire, fetch
from .files import table
from .sources import SOURCES
from .store import alias, batch, connect, ingest, lookup, summary

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output" / "registry"


def mappings(items):
    result = {}
    for spec in items:
        name, sep, column = spec.partition("=")
        if not sep or not name or name in result:
            raise ValueError("Use one FIELD=COLUMN per mapping")
        result[name] = column
    return result


def file_args(parser):
    parser.add_argument("file", type=Path)
    parser.add_argument("--member", help="Exact ZIP member path")
    parser.add_argument("--encoding", help="Text encoding, default UTF-8 or UTF-16 with BOM")
    parser.add_argument("--separator", choices=["tab", "comma", "semicolon"])


def parser():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--db", type=Path, default=OUTPUT / "ants.sqlite")
    commands = cli.add_subparsers(required=True, dest="command")
    commands.add_parser("ncbi-index", help="Export installed Taxoniq Formicidae nodes").add_argument("file", type=Path)
    cmd = commands.add_parser("cargo", help="Summarize a local AntWiki Cargo page archive")
    cmd.add_argument("file", type=Path)
    cmd.add_argument("directory", type=Path)
    cmd.add_argument("--reference", required=True)
    cmd.add_argument("--documentation", action="store_true", help="Include source and type record coverage counts")
    cmd = commands.add_parser("genark", help="Normalize a curated assembly summary TSV")
    cmd.add_argument("file", type=Path)
    cmd.add_argument("directory", type=Path)
    commands.add_parser("acquire", help="Stage the three public releases in a fresh directory").add_argument(
        "directory", type=Path
    )
    cmd = commands.add_parser("fetch", help="Download one public release, without importing")
    cmd.add_argument("source", choices=URLS)
    cmd.add_argument("--directory", type=Path, default=OUTPUT / "raw")
    file_args(commands.add_parser("inspect", help="List archive members or column names"))
    cmd = commands.add_parser("load", help="Validate and atomically activate a complete snapshot")
    cmd.add_argument("source", choices=SOURCES)
    file_args(cmd)
    cmd.add_argument("--version", required=True)
    cmd.add_argument("--series", default="default")
    cmd.add_argument("--map", action="append", default=[], metavar="FIELD=COLUMN")
    cmd.add_argument("--wide", action="append", default=[], metavar="TRAIT_COLUMN=UNIT")
    cmd.add_argument("--citation")
    cmd.add_argument("--rights")
    commands.add_parser("batch", help="Activate a JSON list of local releases together").add_argument("plan", type=Path)
    cmd = commands.add_parser("alias", help="Link a reviewed synonym to an existing accepted species")
    cmd.add_argument("name")
    cmd.add_argument("species_id")
    cmd.add_argument("--reference", required=True)
    cmd = commands.add_parser("lookup")
    cmd.add_argument("key")
    cmd.add_argument("--limit", type=int, default=0, help="Include up to N associated records")
    commands.add_parser("summary")
    commands.add_parser("history")
    cmd = commands.add_parser("review")
    cmd.add_argument("--limit", type=int, default=20)
    cmd = commands.add_parser("export", help="Write a new local-only directory")
    cmd.add_argument("directory", type=Path)
    cmd.add_argument("--format", choices=["csv", "parquet"], default="parquet")
    cmd = commands.add_parser("systems", help="Create a private cross-domain evidence snapshot")
    cmd.add_argument("directory", type=Path)
    cmd.add_argument("--coverage-models", action="store_true", help="Compare exact NCBI matches across held-out genera")
    cmd.add_argument("--taxonomy", type=Path, help="Directory containing nodes.tsv and references.tsv")
    cmd.add_argument("--models", type=Path, help="JSON array of genus-held-out evaluations")
    cmd.add_argument("--pairs", type=Path, help="JSON array of feature pairs to compare")
    cmd = commands.add_parser("benchmark-systems", help="Run a synthetic four-domain analysis in temporary storage")
    cmd.add_argument("--species", type=int, default=15000)
    cmd = commands.add_parser("benchmark")
    cmd.add_argument("--species", type=int, default=15000)
    cmd.add_argument("--observations", type=int, default=150000)
    return cli


def run(args):
    cmd = args.command
    if cmd == "benchmark-systems":
        return systems_benchmark(args.species)
    if cmd == "benchmark":
        return benchmark(args.species, args.observations)
    if cmd == "ncbi-index":
        from .ncbi_taxonomy import export_subtree

        return export_subtree(args.file)
    if cmd == "cargo":
        from .cargo import convert

        return convert(args.file, args.directory, args.reference, include_documentation=args.documentation)
    if cmd == "genark":
        from .genark import convert

        return convert(args.file, args.directory)
    if cmd == "acquire":
        return acquire(args.directory)
    if cmd == "fetch":
        return str(fetch(args.source, args.directory))
    if cmd in ("inspect", "load"):
        separator = {"tab": "\t", "semicolon": ";", "comma": ","}.get(args.separator)
        if cmd == "inspect":
            if zipfile.is_zipfile(args.file) and not args.member:
                with zipfile.ZipFile(args.file) as archive:
                    return [{"member": x.filename, "bytes": x.file_size} for x in archive.infolist()]
            with table(args.file, args.member, separator, args.encoding) as (headers, _):
                return headers
    if cmd not in ("batch", "load") and not args.db.is_file():
        raise FileNotFoundError("Load a snapshot first")
    with closing(connect(args.db)) as db:
        if cmd == "batch":
            return batch(db, args.plan)
        if cmd == "load":
            return ingest(
                db,
                args.source,
                args.file,
                args.version,
                series=args.series,
                mapping=mappings(args.map),
                wide=mappings(args.wide) or None,
                member=args.member,
                separator=separator,
                encoding=args.encoding,
                citation=args.citation,
                rights=args.rights,
            )
        if cmd == "alias":
            alias(db, args.name, args.species_id, args.reference)
            return lookup(db, args.name)
        if cmd == "systems":
            from .systems import build

            return build(
                db,
                args.directory,
                json.loads(args.pairs.read_text(encoding="utf-8")) if args.pairs else None,
                json.loads(args.models.read_text(encoding="utf-8")) if args.models else None,
                taxonomy_directory=args.taxonomy,
                coverage_models=args.coverage_models,
            )
        if cmd == "export":
            return export(db, args.directory, args.format)
        if cmd == "summary":
            return summary(db)
        if cmd == "history":
            return [dict(r) for r in db.execute("SELECT * FROM releases ORDER BY id")]
        if not 0 <= args.limit <= 10000:
            raise ValueError("Limit must be between 0 and 10000")
        if cmd == "lookup":
            result = lookup(db, args.key)
            if args.limit:
                result["examples"] = [
                    dict(r)
                    for r in db.execute(
                        "SELECT * FROM records WHERE species_id=? LIMIT ?", (result["species_id"], args.limit)
                    )
                ]
            return result
        if cmd == "review":
            return [dict(r) for r in db.execute("SELECT * FROM review LIMIT ?", (args.limit,))]
        raise ValueError(cmd)


if __name__ == "__main__":
    cli = parser()
    args = cli.parse_args()
    try:
        result = run(args)
        print(json.dumps(result, ensure_ascii=False, indent=2))
        if args.command == "acquire" and not result["public_complete"]:
            cli.exit(1, "Incomplete public acquisition. See manifest.json.\n")
    except Exception as error:
        cli.exit(1, f"{type(error).__name__}: {error}\n")
