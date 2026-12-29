"""Explicit public bulk downloads with finite retries and atomic local snapshots."""

import hashlib
import json
import os
import tempfile
import zipfile
from datetime import datetime, timezone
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
            or parts.username is not None
            or parts.port not in {None, 443}
        ):
            raise ValueError("Unexpected provider host. Inspect the publisher link and import a verified local export.")
        response = session.get(url, timeout=(10, 90), stream=True, allow_redirects=False)
        if response.is_redirect:
            url = urljoin(url, response.headers["Location"])
            response.close()
            continue
        if response.status_code != 200:
            response.close()
            response.raise_for_status()
            raise ValueError("Expected a complete HTTP 200 response")
        return response
    raise ValueError("Too many redirects")


def archive_url(metadata):
    if not isinstance(metadata, dict) or metadata.get("key") != GBIF_DATASET:
        raise ValueError("Unexpected GBIF dataset")
    endpoints = metadata.get("endpoints")
    if not isinstance(endpoints, list):
        raise ValueError("Missing GBIF endpoints")
    urls = [
        e["url"]
        for e in endpoints
        if isinstance(e, dict) and e.get("type") == "DWC_ARCHIVE" and isinstance(e.get("url"), str)
    ]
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
            validate_payload(source, path, response.headers.get("Content-Type", ""))
            suffix = ".txt" if source == "antwiki" else ".zip"
            target = directory / (source + "-" + sha.hexdigest() + suffix)
            os.replace(path, target)
            metadata = {
                "source": source,
                "retrieved": datetime.now(timezone.utc).isoformat(),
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


def validate_payload(source, path, content_type=""):
    """Reject error pages and broken archive directories before publishing raw files."""
    with path.open("rb") as f:
        start = f.read(8192)
    body = start.removeprefix(b"\xef\xbb\xbf").strip().lower()
    if not body or "html" in content_type.lower() or body.startswith((b"<", b"{", b"[")):
        raise ValueError("Expected tabular data or an archive")
    if source == "antwiki":
        if start.startswith((b"\xff\xfe", b"\xfe\xff")):
            body = start.decode("utf-16", errors="ignore").strip().encode()
        if body.startswith(b"<") or b"\n" not in body or not any(c in body for c in (b"\t", b",", b";")):
            raise ValueError("Expected a delimited checklist")
        return
    with zipfile.ZipFile(path) as z:
        if not any(
            not f.is_dir() and f.file_size > 0 and f.filename.lower().endswith((".txt", ".tsv", ".csv"))
            for f in z.infolist()
        ):
            raise ValueError("Archive has no nonempty data table")


def failure_reason(error):
    """Use stable failure categories without copying request headers or private URLs."""
    if isinstance(error, requests.exceptions.ProxyError):
        return "proxy_denied" if "403" in str(error) else "proxy_error"
    if isinstance(error, requests.exceptions.HTTPError) and error.response is not None:
        return f"http_{error.response.status_code}"
    if isinstance(error, requests.exceptions.Timeout):
        return "timeout"
    if isinstance(error, requests.exceptions.SSLError):
        return "tls_error"
    if isinstance(error, requests.exceptions.ConnectionError):
        return "connection_error"
    if isinstance(error, (ValueError, zipfile.BadZipFile)):
        return "invalid_response"
    return "transfer_error"


def acquire(directory):
    """Attempt every configured public source and keep receipts even for partial runs."""
    directory.mkdir(parents=True, exist_ok=False)
    report = {
        "started": datetime.now(timezone.utc).isoformat(),
        "public_complete": False,
        "providers": {"globalants": {"status": "authorized_local_export_required"}},
    }
    for source in URLS:
        try:
            path = fetch(source, directory)
            row = json.loads(path.with_suffix(path.suffix + ".json").read_text(encoding="utf8"))
            entry = dict(status="downloaded", file=path.name, sha256=row["sha256"], bytes=row["bytes"])
        except (requests.RequestException, ValueError, zipfile.BadZipFile) as error:
            entry = dict(status="failed", reason=failure_reason(error))
        report["providers"][source] = entry
        report["public_complete"] = all(report["providers"].get(s, {}).get("status") == "downloaded" for s in URLS)
        temp = directory / "manifest.tmp"
        temp.write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
        os.replace(temp, directory / "manifest.json")
    return report
