"""Downstream freshness uses content identity, not timestamps alone (issue #223)."""

from __future__ import annotations

import json
import os
import time
from pathlib import Path

import pytest

from metainformant.rna.engine.provenance import (
    downstream_freshness,
    is_current_downstream,
    write_downstream_provenance,
    write_quant_provenance,
)

METADATA = b"run\tis_sampled\nSRR101\tyes\n"


def _touch_forward(path: Path, seconds: int = 60) -> None:
    moment = time.time() + seconds
    os.utime(path, (moment, moment))


class Work:
    def __init__(self, base: Path) -> None:
        self.base = base
        self.work = base / "work"
        (self.work / "metadata").mkdir(parents=True)
        (self.work / "metadata" / "metadata.tsv").write_bytes(METADATA)
        (self.work / "metadata" / "metadata_selected.tsv").write_bytes(METADATA)
        self.config = base / "config.yaml"
        self.config.write_text("species_list: [Test_species]\n")
        sample = self.work / "quant" / "SRR101"
        sample.mkdir(parents=True)
        (sample / "SRR101_abundance.tsv").write_text(
            "target_id\tlength\teff_length\test_counts\ttpm\nT1\t10\t10\t1\t1\n"
        )
        (sample / "SRR101_run_info.json").write_text(json.dumps({"kallisto_version": "0.52.0"}))
        write_quant_provenance(
            sample,
            species="Test_species",
            run_accession="SRR101",
            config_path=self.config,
            command=["amalgkit", "quant", "--batch", "1"],
            quantification_file="SRR101_abundance.tsv",
        )
        (self.work / "merge").mkdir()
        (self.work / "merge" / "metadata.tsv").write_text("run\tx\nSRR101\tyes\n")
        write_downstream_provenance(
            self.work,
            species="Test_species",
            config_path=self.config,
            quantified_samples=1,
            steps=["merge"],
            strict=True,
            eligible_runs={"SRR101"},
            stage_settings={"merge": {}},
        )
        self.kwargs = {
            "species": "Test_species",
            "config_path": self.config,
            "metadata_file": "metadata.tsv",
            "eligible_runs": {"SRR101"},
            "stage_settings": {"merge": {}},
        }

    def current(self) -> bool:
        return is_current_downstream(self.work, {"merge"}, **self.kwargs)

    def freshness(self) -> dict[str, object]:
        return downstream_freshness(self.work, {"merge"}, **self.kwargs)

    @property
    def sidecar(self) -> Path:
        return self.work / ".metainformant_downstream_provenance.json"


@pytest.fixture
def work(tmp_path: Path) -> Work:
    return Work(tmp_path)


def test_byte_identical_metadata_copy_created_later_stays_current(work: Work) -> None:
    """The observed #223 warning: same SHA-256, newer mtime."""
    assert work.current()
    before = json.loads(work.sidecar.read_text())["metadata_inputs"]
    original = work.work / "metadata" / "metadata.tsv"
    copy = work.base / "metadata.copy.tsv"
    copy.write_bytes(METADATA)  # a later copy, byte-identical
    _touch_forward(copy, 3600)
    original.write_bytes(copy.read_bytes())  # replace with the same bytes, new mtime
    assert original.read_bytes() == METADATA
    after = json.loads(work.sidecar.read_text())["metadata_inputs"]
    assert [record["sha256"] for record in before] == [record["sha256"] for record in after]
    _touch_forward(work.work / "metadata" / "metadata_selected.tsv", 7200)
    _touch_forward(work.work / "merge" / "metadata.tsv", 7200)  # merge-table timestamp
    assert work.current(), work.freshness()
    assert work.freshness()["reason"] is None


def test_real_metadata_content_change_invalidates(work: Work) -> None:
    assert work.current()
    (work.work / "metadata" / "metadata.tsv").write_bytes(METADATA.replace(b"\tyes\n", b"\tno\n"))
    assert not work.current()
    assert "metadata input" in str(work.freshness()["reason"])


def test_quantification_timestamp_only_change_stays_current(work: Work) -> None:
    assert work.current()
    _touch_forward(work.work / "quant" / "SRR101" / "SRR101_abundance.tsv", 3600)
    assert work.current(), work.freshness()


def test_real_quantification_content_change_invalidates(work: Work) -> None:
    assert work.current()
    abundance = work.work / "quant" / "SRR101" / "SRR101_abundance.tsv"
    abundance.write_text(abundance.read_text().replace("\t1\t1\n", "\t2\t2\n"))
    assert not work.current()
    assert "quantification input" in str(work.freshness()["reason"])


def test_missing_stage_output_invalidates(work: Work) -> None:
    assert work.current()
    (work.work / "merge" / "metadata.tsv").unlink()
    assert not work.current()
    assert "stage output" in str(work.freshness()["reason"])


def test_missing_manifest_is_conservative(work: Work) -> None:
    payload = json.loads(work.sidecar.read_text())
    payload.pop("output_manifest")
    work.sidecar.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    assert not work.current()
    assert "manifest" in str(work.freshness()["reason"])


def test_legacy_snapshot_without_digests_keeps_timestamp_comparison(work: Work) -> None:
    """Absence of content identity is never treated as proof that content is unchanged."""
    payload = json.loads(work.sidecar.read_text())
    for record in payload["metadata_inputs"]:
        record.pop("sha256")
    for records in payload["output_manifest"].values():
        for record in records:
            record.pop("sha256")
    work.sidecar.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")

    # Unchanged timestamps still match the legacy snapshot.
    assert work.current(), work.freshness()
    _touch_forward(work.work / "metadata" / "metadata.tsv", 3600)
    assert not work.current()
    assert "unverifiable" in str(work.freshness()["reason"])


def test_changed_effective_settings_invalidate(work: Work) -> None:
    assert work.current()
    assert not is_current_downstream(
        work.work,
        {"merge"},
        species="Test_species",
        config_path=work.config,
        metadata_file="metadata.tsv",
        eligible_runs={"SRR101"},
        stage_settings={"merge": {"redo": True}},
    )
    assert "settings" in str(
        downstream_freshness(
            work.work,
            {"merge"},
            species="Test_species",
            config_path=work.config,
            metadata_file="metadata.tsv",
            eligible_runs={"SRR101"},
            stage_settings={"merge": {"redo": True}},
        )["reason"]
    )


def test_corrupt_sidecar_is_conservative(work: Work) -> None:
    work.sidecar.write_text("{not json")
    assert not work.current()
    assert "missing, unreadable" in str(work.freshness()["reason"])
