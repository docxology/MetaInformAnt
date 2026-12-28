"""Source contracts. Retain all original columns alongside searchable projections."""

import math
import re
from dataclasses import dataclass
from urllib.parse import urlsplit

from .domains import HEADERS, validate_observation

GBIF_DATASET = "13b70480-bd69-11dd-b15f-b8a03c50a862"


@dataclass(frozen=True)
class Source:
    kind: str
    citation: str
    rights: str


SOURCES = {
    "candidates": Source("candidate", "Per-row HTTPS references", "Unverified name index"),
    "checklist": Source("taxonomy", "Curated project checklist", "Review the checklist sources before use"),
    "observations": Source("observations", "Per-row HTTPS references", "Review each contributing study"),
    "antwiki": Source("taxonomy", "https://antwiki.org/wiki/Downloadable_Data", "Check AntWiki release terms"),
    "antweb": Source(
        "specimen", "https://doi.org/10.15468/wqmjjt", "AntWeb via GBIF CC BY 4.0, check direct export terms"
    ),
    "antmaps": Source(
        "regional", "https://antmaps.org/about.html", "Cite GABI and underlying sources, check release terms"
    ),
    "globalants": Source(
        "trait", "https://globalants.org/", "Restricted to approved use, no redistribution by default"
    ),
    "assemblages": Source(
        "assemblage", "https://globalants.org/", "Restricted to approved use, no redistribution by default"
    ),
    "atlas": Source("literature", "data/evidence.tsv", "See the project source register"),
}
FIELDS = {
    "name": "canonicalName scientificName taxonName taxon binomial speciesName",
    "genus": "genus genusName",
    "epithet": "specificEpithet species epithet speciesEpithet",
    "subspecies": "subspecies infraspecificEpithet",
    "rank": "taxonRank rank",
    "qualifier": "identificationQualifier",
    "id": "occurrenceID specimenCode catalogNumber recordID measurementID id taxonID antcatID",
    "sid": "species_id",
    "region": "polygonName polygon region country countryCode location locality siteName siteID",
    "latitude": "decimalLatitude latitude lat",
    "longitude": "decimalLongitude longitude lon lng long",
    "trait": "measurementType traitName trait variable",
    "value": "measurementValue value abundance count",
    "unit": "measurementUnit units unit",
    "status": "establishmentMeans rangeStatus nativeStatus status",
    "event": "eventDate date collectionDate year",
    "dataset": "datasetKey",
}


def normalized(label: str) -> str:
    return re.sub(r"[^a-z0-9]", "", label.lower())


def binomial(value: str) -> str | None:
    """Reject qualifiers, authorship, morphocodes and lower ranks instead of truncating them."""
    parts = value.strip().lower().split()
    if len(parts) != 2 or any(not re.fullmatch("[a-z]{2,}(?:-[a-z]+)*", p) for p in parts):
        return None
    if any(p in {"sp", "spp", "cf", "aff", "indet", "unknown", "unidentified", "group", "null"} for p in parts):
        return None
    return parts[0].capitalize() + " " + parts[1]


class Adapter:
    def __init__(self, source, headers, mapping):
        if source == "candidates" and (mapping or not {"taxon", "reference"} <= set(headers)):
            raise ValueError("Use taxon and reference columns without mappings")
        if source == "observations" and (mapping or not set(HEADERS).issubset(headers)):
            raise ValueError("Use the canonical observation headers without field mappings")
        self.source = source
        self.kind = SOURCES[source].kind
        index = {normalized(h): h for h in headers}
        if len(index) != len(headers) or not all(index):
            raise ValueError("Empty or ambiguous column names")
        self.cols = {}
        for key, aliases in FIELDS.items():
            self.cols[key] = next((index[normalized(a)] for a in aliases.split() if normalized(a) in index), None)
        # A provider's speciesID is not necessarily our registry key.
        self.cols["sid"] = None
        self.fallback_ids = (
            [] if "id" in mapping else [index[k] for k in ("specimencode", "catalognumber", "id") if k in index]
        )
        for key, column in mapping.items():
            if key == "name" and column == "":
                self.cols["name"] = None
                continue
            if key not in FIELDS or column not in headers:
                raise ValueError(f"Invalid field mapping {key}={column}")
            self.cols[key] = column
        if source == "candidates":
            self.cols["name"] = "taxon"
        if source == "observations":
            self.cols.update(name="taxon", id="id", trait="trait", value="value", unit="unit")
        if not (self.cols["name"] or self.cols["epithet"]):
            raise ValueError("Missing taxon name. Map name to a binomial column.")
        required = {
            "antmaps": ["region"],
            "globalants": ["trait", "value"],
            "assemblages": ["region", "value"],
            "antweb": ["id"],
            "atlas": ["id"],
        }.get(source, [])
        missing = [field for field in required if not self.cols[field]]
        if missing:
            raise ValueError(f"Missing {missing}. Inspect and map the input columns.")

    def project(self, row):
        def get(key):
            return (row.get(self.cols[key]) or "").strip()

        if self.source == "observations":
            validate_observation(row)
        genus, epithet = get("genus"), get("epithet")
        raw = get("name") or epithet
        name = raw
        if genus and epithet and " " not in epithet and not get("name"):
            name = f"{genus} {epithet}"
        if self.source == "antweb":
            if get("dataset") and get("dataset") != GBIF_DATASET:
                raise ValueError("Foreign dataset in AntWeb import")
            if genus and epithet and " " not in epithet and self.cols["name"] is not None and not binomial(raw):
                # Darwin Core scientificName commonly includes author and date.
                parts = raw.split()
                if (
                    len(parts) > 2
                    and parts[2].lstrip("(")[:1].isupper()
                    and raw.lower().split()[:2] == [genus.lower(), epithet.lower()]
                    and get("rank").lower() == "species"
                ):
                    name = f"{genus} {epithet}"
        if not get("name") and name:
            raw = name
        if get("rank").lower() not in {"", "species", "sp."} or get("subspecies") or get("qualifier"):
            name = ""
        if self.source in {"globalants", "assemblages"} and not get("value"):
            raise ValueError("Missing measurement. Preserve missingness explicitly or filter the row.")
        if self.source == "globalants" and not get("trait"):
            raise ValueError("Trait label is blank")
        if self.source == "candidates":
            ref = urlsplit(row["reference"])
            if (
                not binomial(name)
                or row["taxon"] != binomial(name)
                or ref.scheme != "https"
                or not ref.hostname
                or ref.username is not None
            ):
                raise ValueError("Expected canonical candidate name and HTTPS reference")
        native = get("id") or None
        if self.source == "antweb" and not native:
            native = next((row[col].strip() for col in self.fallback_ids if row[col].strip()), None)
            if not native:
                raise ValueError("Missing specimen identifier")
        if self.source in {"antmaps", "assemblages"} and not get("region"):
            raise ValueError("Missing region or site")
        location = get("latitude"), get("longitude")
        coords = [None, None]
        warning = None
        if any(location):
            try:
                lat, lon = map(float, location)
                if not (math.isfinite(lat) and math.isfinite(lon) and abs(lat) <= 90 and abs(lon) <= 180):
                    raise ValueError
                if lat == lon == 0:
                    warning = "zero_coordinates"
                else:
                    coords = [lat, lon]
            except ValueError:
                warning = "invalid_coordinates"
        return (
            native,
            raw,
            binomial(name),
            get("region") or None,
            *coords,
            warning,
            get("trait") or None,
            get("value") or None,
            get("unit") or None,
            get("status") or None,
            get("event") or None,
        )
