"""Stream delimited exports, gzip files and ZIP members, including Darwin Core archives."""

import csv
import gzip
import io
import zipfile
from contextlib import ExitStack, contextmanager
from pathlib import Path

from defusedxml import ElementTree


def archive_layout(z, member):
    """Read Darwin Core core field indexes. Never unpack provider paths on disk."""
    names = z.namelist()
    meta = [n for n in names if Path(n).name == "meta.xml"]
    if len(meta) == 1:
        info = z.getinfo(meta[0])
        if info.file_size > 2_000_000:
            raise ValueError("Oversized archive descriptor")
        core = ElementTree.fromstring(z.read(info)).find("{*}core")
        if core is not None:
            location = core.findtext("{*}files/{*}location")
            target = (Path(meta[0]).parent / location).as_posix()
            if member is None or member == target:
                fields = {
                    int(f.attrib["index"]): f.attrib["term"].split("/")[-1].split("#")[-1]
                    for f in core.findall("{*}field")
                    if "index" in f.attrib
                }
                key = core.find("{*}id")
                if key is not None:
                    fields.setdefault(int(key.attrib["index"]), "id")
                if not fields or min(fields) < 0 or max(fields) > 10000:
                    raise ValueError("Invalid Darwin Core column indexes")
                return target, fields, core.attrib
    candidates = [
        n
        for n in names
        if n.lower().endswith((".csv", ".tsv", ".txt"))
        and not Path(n).name.lower().startswith(("readme", "citation", "license"))
    ]
    if member is None:
        if len(candidates) != 1:
            raise ValueError(f"Choose --member from {candidates[:20]}")
        member = candidates[0]
    return member, None, {}


@contextmanager
def table(path, member=None, separator=None, encoding=None):
    with ExitStack() as stack:
        fields, settings = None, {}
        if zipfile.is_zipfile(path):
            z = stack.enter_context(zipfile.ZipFile(path))
            member, fields, settings = archive_layout(z, member)
            if z.namelist().count(member) != 1:
                raise ValueError(f"Missing or duplicate archive member {member}")
            if z.getinfo(member).file_size > 32 * 1024**3:
                raise ValueError("Member exceeds 32 GiB streaming limit")
            stream = stack.enter_context(z.open(member))
        else:
            if member:
                raise ValueError("--member requires ZIP")
            stream = stack.enter_context(gzip.open(path, "rb") if path.suffix == ".gz" else path.open("rb"))
        buf = stack.enter_context(io.BufferedReader(stream))
        start = buf.peek(4)[:4]
        if not encoding:
            encoding = (
                "utf-16" if start.startswith((b"\xff\xfe", b"\xfe\xff")) else settings.get("encoding", "utf-8-sig")
            )
        text = stack.enter_context(io.TextIOWrapper(buf, encoding=encoding, newline=""))
        line = text.readline()
        if not line or line.strip().lower().startswith(("<html", "<!doctype")):
            raise ValueError("Empty input or HTML response")
        sep = separator or settings.get("fieldsTerminatedBy") or ("\t" if "\t" in line else ",")
        sep = sep.replace("\\t", "\t")
        import itertools

        reader = csv.reader(
            itertools.chain([line], text),
            delimiter=sep,
            strict=True,
            quotechar=settings.get("fieldsEnclosedBy", '"') or None,
        )
        if fields:
            for _ in range(int(settings.get("ignoreHeaderLines", 0))):
                next(reader)
            headers = [fields.get(i, f"column_{i}") for i in range(max(fields) + 1)]
        else:
            headers = [h.strip().lstrip("\ufeff") for h in next(reader)]
        if len(headers) < 2 or len(headers) != len(set(headers)) or not all(headers):
            raise ValueError("Expected distinct, nonempty column headers")

        def rows():
            for values in reader:
                if not values:
                    continue
                if len(values) != len(headers):
                    raise ValueError(f"Unexpected field count near line {reader.line_num}")
                yield dict(zip(headers, values, strict=True))

        yield headers, rows()
