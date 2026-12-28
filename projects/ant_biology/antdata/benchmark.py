"""Synthetic load test of the public ingestion and lookup interfaces. No provider records."""

import csv
import statistics
import tempfile
import time
from contextlib import closing
from pathlib import Path

from .store import connect, ingest, lookup, summary


def label(number):
    letters = ""
    for _ in range(4):
        number, digit = divmod(number, 26)
        letters = chr(97 + digit) + letters
    return "Example " + letters


def benchmark(species=15000, observations=150000):
    if not 1 <= species <= 26**4 or observations < species:
        raise ValueError("Choose 1 to 456976 distinct names and at least one observation per name")
    with tempfile.TemporaryDirectory() as folder:
        directory = Path(folder)
        database = directory / "load.sqlite"
        result = {"synthetic": True, "species": species, "specimens": observations}
        with closing(connect(database)) as db:
            for source, count in [("antwiki", species), ("antweb", observations)]:
                file = directory / (source + ".csv")
                with file.open("w", newline="", encoding="utf-8") as handle:
                    writer = csv.writer(handle)
                    writer.writerow(["scientificName", "catalogNumber", "countryCode"])
                    writer.writerows((label(i % species), str(i), "XX") for i in range(count))
                start = time.perf_counter()
                ingest(db, source, file, "benchmark")
                result[source + "_seconds"] = round(time.perf_counter() - start, 3)
            start = time.perf_counter()
            stats = summary(db)
            assert (
                stats["backbone"] == species and sum(x["matched"] for x in stats["sources"]) == species + observations
            )
            result["aggregate_seconds"] = round(time.perf_counter() - start, 3)
            timings = []
            for i in range(200):
                name = label((i * 997) % species)
                start = time.perf_counter()
                record = lookup(db, name)
                timings.append(1000 * (time.perf_counter() - start))
                assert record["records"]["antweb"] >= observations // species
            result["median_lookup_ms"] = round(statistics.median(timings), 3)
            result["p95_lookup_ms"] = round(sorted(timings)[189], 3)
            result["database_bytes"] = database.stat().st_size
            result["integrity"] = db.execute("PRAGMA integrity_check").fetchone()[0]
            return result
