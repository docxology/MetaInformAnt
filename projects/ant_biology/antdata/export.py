"""Export a read-consistent local snapshot with explicit, batch-stable column types."""

import csv
import tempfile
from pathlib import Path

from .store import fingerprint

TABLES = ("accepted", "coverage", "names", "aliases", "releases", "records", "observations", "review", "duplicate_ids")
INTEGERS = {
    "release_id",
    "row_no",
    "n_rows",
    "id",
    "active",
    "rows_found",
    "specimen_rows",
    "georeferenced_rows",
    "range_rows",
    "assemblage_rows",
    "literature_rows",
    "trait_rows",
}
FLOATS = {"latitude", "longitude"}


def parquet(cursor, headers, path):
    import pyarrow as pa
    import pyarrow.parquet as pq

    schema = pa.schema(
        [(h, pa.int64() if h in INTEGERS else pa.float64() if h in FLOATS else pa.string()) for h in headers]
    )
    with pq.ParquetWriter(path, schema, compression="zstd") as writer:
        while rows := cursor.fetchmany(8192):
            writer.write_table(pa.Table.from_pylist([dict(r) for r in rows], schema=schema))


def export(db, destination, fmt):
    from metainformant.core import io

    if destination.exists():
        raise FileExistsError("Choose a fresh local export directory")
    destination.parent.mkdir(parents=True, exist_ok=True)
    files = {}
    with db, tempfile.TemporaryDirectory(dir=destination.parent) as temp:
        db.execute("BEGIN")
        stage = Path(temp) / "snapshot"
        stage.mkdir()
        for table in TABLES:
            cursor = db.execute(f"SELECT * FROM {table}")
            headers = [col[0] for col in cursor.description]
            file = stage / (table + "." + fmt)
            if fmt == "parquet":
                parquet(cursor, headers, file)
            else:
                with file.open("w", encoding="utf-8", newline="") as handle:
                    writer = csv.writer(handle)
                    writer.writerow(headers)
                    writer.writerows(cursor)
            files[file.name] = fingerprint(file)
        io.dump_json(
            {"files": files, "scope": "Local use only. Check all release terms before sharing."},
            stage / "manifest.json",
            indent=2,
        )
        stage.rename(destination)
    return files
