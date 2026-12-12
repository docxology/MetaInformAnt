"""The stage policy is independent of immutable quantification configuration."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import pytest

from metainformant.rna.engine.finalization import resolve_stage_settings, stage_command


def overrides(**values):
    return SimpleNamespace(
        **dict.fromkeys(
            (
                "wsfilter_mapping_rate_pct",
                "wsfilter_norm",
                "finalize_norm",
                "batch_effect_alg",
                "finalize_clip_negative",
            )
        )
        | values
    )


def test_exact_defaults_and_stage_specific_yaml_override(tmp_path: Path) -> None:
    config = tmp_path / "species.yaml"
    config.write_text("{}")
    default = resolve_stage_settings(config, overrides())
    assert default["wsfilter"] == {"norm": "log2p1-fpkm", "mapping_rate_percentage_points": 0.2}
    assert default["finalize"] == {"norm": "log2p1-fpkm", "batch_effect_alg": "no", "clip_negative": True}

    config.write_text(
        "steps:\n  wsfilter: {norm: none-tpm, mapping_rate: 4.25}\n"
        "  finalize: {norm: log2p1-cpm, batch_effect_alg: combatseq, clip_negative: no}\n"
    )
    settings = resolve_stage_settings(config, overrides(wsfilter_mapping_rate_pct="7.5", finalize_norm="none-fpkm"))
    assert settings["wsfilter"] == {"norm": "none-tpm", "mapping_rate_percentage_points": 7.5}
    assert settings["finalize"] == {"norm": "none-fpkm", "batch_effect_alg": "combatseq", "clip_negative": False}
    root = tmp_path / "working directory"
    metadata = root / "metadata.tsv"
    expected = {
        "wsfilter": {"--norm": "none-tpm", "--mapping_rate": "7.5", "--redo": "yes"},
        "finalize": {"--norm": "none-fpkm", "--batch_effect_alg": "combatseq", "--clip_negative": "no"},
    }
    for stage, flags in expected.items():
        command = stage_command(stage, root, metadata, 1, settings[stage])
        assert command[:2] == ["amalgkit", stage]
        actual = dict(zip(command[2::2], command[3::2], strict=True))
        assert actual["--out_dir"] == str(root)
        assert actual["--metadata"] == str(metadata)
        for name, value in flags.items():
            assert actual[name] == value
    assert "--mapping_rate" not in stage_command("finalize", root, metadata, 1, settings["finalize"])


@pytest.mark.parametrize("value", ["-0.01", "100.01", "nan", "inf", "20%", "true"])
def test_bad_cutoffs_are_refused(tmp_path: Path, value: str) -> None:
    config = tmp_path / "species.yaml"
    config.write_text("{}")
    with pytest.raises(ValueError, match="percentage-point scale"):
        resolve_stage_settings(config, overrides(wsfilter_mapping_rate_pct=value))


def test_unknown_stage_setting_is_refused(tmp_path: Path) -> None:
    config = tmp_path / "species.yaml"
    config.write_text("steps:\n  finalize: {mapping_rate: 20}\n")
    with pytest.raises(ValueError, match="Unsupported steps.finalize setting"):
        resolve_stage_settings(config, overrides())


def test_conflicting_yaml_settings_are_refused(tmp_path: Path) -> None:
    config = tmp_path / "species.yaml"
    config.write_text("steps:\n  wsfilter:\n    mapping_rate: 0.2\n    mapping_rate: 20\n")
    with pytest.raises(ValueError, match="Duplicate setting"):
        resolve_stage_settings(config, overrides())
