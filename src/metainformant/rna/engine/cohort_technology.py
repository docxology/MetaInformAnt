"""Classify frozen metadata against the default Illumina RNA-seq policy."""

from __future__ import annotations

import re
from collections.abc import Mapping

FIELDS = ("platform", "instrument", "lib_strategy", "lib_layout")
# Increasing severity. Details retain every field result when problems coexist.
STATUSES = ("supported", "missing", "unknown", "unsupported")
_MISSING = frozenset({"", "NA", "N/A", "NAN", "NONE", "NULL", "NOT PROVIDED", "NOT AVAILABLE"})
_OTHER_PLATFORMS = frozenset(
    {
        "OXFORD NANOPORE",
        "ONT",
        "PACBIO SMRT",
        "PACBIO",
        "ION TORRENT",
        "LS454",
        "ABI SOLID",
        "BGISEQ",
        "DNBSEQ",
        "MGI",
        "CAPILLARY",
        "HELICOS",
        "COMPLETE GENOMICS",
        "GENAPSYS",
        "ELEMENT",
        "GENEMIND",
        "ULTIMA",
        "SINGULAR GENOMICS",
    }
)
_OTHER_STRATEGIES = frozenset(
    {
        "AMPLICON",
        "ATAC SEQ",
        "BISULFITE SEQ",
        "CHIP SEQ",
        "CLONE",
        "EST",
        "GENOMIC",
        "METAGENOMIC",
        "MIRNA SEQ",
        "MNASE SEQ",
        "RAD SEQ",
        "RIBO SEQ",
        "RIP SEQ",
        "SELEX",
        "SSRNA SEQ",
        "TARGETED CAPTURE",
        "WCS",
        "WGA",
        "WGS",
        "WXS",
    }
)
_ILLUMINA_MODELS = re.compile(
    r"^(?:ILLUMINA )?(?:HISEQ|NEXTSEQ|NOVASEQ|MISEQ|MINISEQ|ISEQ|HISCANSQ|GENOME ANALYZER)(?:\s|\d|$)"
)
_OTHER_MODELS = re.compile(
    r"\b(?:NANOPORE|ONT|MINION|GRIDION|PROMETHION|FLONGLE|PACBIO|PACIFIC BIOSCIENCES|SEQUEL|REVIO|"
    r"ION TORRENT|ION PROTON|ION PGM|ION S5|BGISEQ|MGISEQ|DNBSEQ|SOLID|454)(?:\s|\d|$)"
)


def _normalized(value: str) -> str:
    return re.sub(r"[\s_-]+", " ", value.strip().upper()).strip()


def _classify(field: str, value: str, expected_paired: bool | None) -> tuple[str, str]:
    if value in _MISSING:
        return "missing", "no value supplied"
    if field == "platform":
        if value == "ILLUMINA":
            return "supported", "approved platform"
        if value in _OTHER_PLATFORMS:
            return "unsupported", "platform outside the default policy"
    elif field == "instrument":
        if _OTHER_MODELS.search(value):
            return "unsupported", "instrument outside the default policy"
        if _ILLUMINA_MODELS.match(value) and not any(separator in value for separator in (";", "|", ",")):
            return "supported", "recognized Illumina model family"
    elif field == "lib_strategy":
        if value == "RNA SEQ":
            return "supported", "approved library strategy"
        if value in _OTHER_STRATEGIES:
            return "unsupported", "library strategy outside the default policy"
    elif value in {"SINGLE", "PAIRED"}:
        if expected_paired is not None and expected_paired != (value == "PAIRED"):
            return "unsupported", "layout conflicts with the frozen task"
        return "supported", "approved library layout"
    return "unknown", "unrecognized value requires review"


def check_technology_metadata(values: Mapping[str, str], *, expected_paired: bool | None) -> dict[str, dict[str, str]]:
    """Return separate field diagnostics without modifying the input or inferring an exclusion."""

    results: dict[str, dict[str, str]] = {}
    for field in FIELDS:
        value = values.get(field, "").strip()
        status, reason = _classify(field, _normalized(value), expected_paired)
        results[field] = {"value": value, "status": status, "reason": reason}
    return results
