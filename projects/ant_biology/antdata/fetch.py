"""Explicit public bulk downloads with finite retries and atomic local snapshots."""

import hashlib
import json
import os
import tempfile
from pathlib import Path
from urllib.parse import urljoin, urlsplit

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

from .sources import GBIF_DATASET

URLS = {
    "antwiki": "https://antwiki.org/wiki/Special:FilePath/AntWiki_Valid_Species.txt",
    "antmaps": "https://antmaps.org/data/GABI_Data_Release1.0_18012020.zip",
    "antweb": f"https://api.gbif.org/v1/dataset/{GBIF_DATASET}",
}
HOSTS = {
    "antwiki": {"antwiki.org", "www.antwiki.org"},
    "antmaps": {"antmaps.org", "www.antmaps.org"},
    "antweb": {"antweb.org", "www.antweb.org", "api.gbif.org", "ipt.gbif.org", "ipt.calacademy.org"},
}


def request(session, source, url):
    for _ in range(6):
        parts = urlsplit(url)
        if (
            parts.scheme != "https"
            or parts.hostname not in HOSTS[source]
            or parts.username
            or parts.port not in {None, 443}
        ):
            raise ValueError("Unexpected provider host. Inspect the publisher link and import a verified local export.")
        response = session.get(url, timeout=(10, 90), stream=True, allow_redirects=False)
        if response.is_redirect:
            url = urljoin(url, response.headers["Location"])
            response.close()
            continue
        response.raise_for_status()
        return response
    raise ValueError("Too many redirects")


def archive_url(metadata):
    if metadata.get("key") != GBIF_DATASET:
        raise ValueError("Unexpected GBIF dataset")
    urls = [e["url"] for e in metadata["endpoints"] if e["type"] == "DWC_ARCHIVE"]
    if len(urls) != 1:
        raise ValueError("No unique public Darwin Core endpoint. Use a local AntWeb archive.")
    return urls[0]


def fetch(source, directory):
    directory.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session:
        session.headers["User-Agent"] = "AntBiologyAtlas/0.1 (+https://github.com/docxology/MetaInformAnt)"
        retry = Retry(total=3, backoff_factor=1, status_forcelist=[429, 500, 502, 503, 504], allowed_methods={"GET"})
        session.mount("https://", HTTPAdapter(max_retries=retry))
        url = URLS[source]
        if source == "antweb":
            with request(session, source, url) as response:
                url = archive_url(response.json())
        with request(session, source, url) as response, tempfile.TemporaryDirectory(dir=directory) as tmp:
            path = Path(tmp) / "payload"
            sha = hashlib.sha256()
            size = 0
            with path.open("wb") as handle:
                for block in response.iter_content(1024 * 1024):
                    size += len(block)
                    if size > 8 * 1024**3:
                        raise ValueError("Download exceeds 8 GiB")
                    sha.update(block)
                    handle.write(block)
            with path.open("rb") as handle:
                start = handle.read(1024).lstrip().lower()
            if not start or "html" in response.headers.get("Content-Type", "").lower() or start.startswith(b"<"):
                raise ValueError("Expected data, got an empty or HTML response")
            suffix = ".txt" if source == "antwiki" else ".zip"
            if suffix == ".zip" and not start.startswith(b"pk"):
                raise ValueError("Expected a ZIP archive")
            target = directory / (source + "-" + sha.hexdigest() + suffix)
            os.replace(path, target)
            metadata = {
                "source": source,
                "url": response.url.split("?")[0],
                "sha256": sha.hexdigest(),
                "bytes": size,
                "etag": response.headers.get("ETag"),
                "last_modified": response.headers.get("Last-Modified"),
            }
            receipt = Path(tmp) / "receipt"
            receipt.write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
            os.replace(receipt, target.with_suffix(suffix + ".json"))
            return target
