"""Check optional launch failures, sidecars, score binding and packaged exports."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import duckdb
import pandas as pd
import pytest

from protein_signature_app import suite
from protein_signature_app import suite_config as config

pytest.importorskip("e3app")
pytest.importorskip("orthofinder_interrogation_app")


def test_e3_requires_one_nonempty_source(tmp_path: Path) -> None:
    """Check the real read-only opener and reject empty or ambiguous releases."""
    db = tmp_path / "data.duckdb"
    with duckdb.connect(database=str(db)):
        pass
    with pytest.raises(ValueError, match="Empty"):
        config._check_e3(env={"E3_RESOURCE_DUCKDB": str(db)})
    with pytest.raises(ValueError, match="Cannot open E3"):
        config._check_e3(env={"E3_RESOURCE_DUCKDB": str(db), "E3_RESOURCE_RUN_DIR": str(tmp_path)})
    with pytest.raises(ValueError, match="Cannot open E3"):
        config._check_e3(env={"E3_RESOURCE_DUCKDB": str(tmp_path / "missing")})


def test_resource_and_sidecar_checks(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Use real Parquet schema validation and keep cache paths independent."""
    import orthofinder_interrogation_app.resource as resource

    with pytest.raises(ValueError, match="orthofinder.resource"):
        config._check_orthofinder(env={})
    base = {config.OF_KEYS["resource"]: str(tmp_path)}
    with pytest.raises(ValueError, match="Cannot open OrthoFinder"):
        config._check_orthofinder(env=dict(base))
    for key in ("taxonomy_map", "expected_taxa", "focus_proteins"):
        with pytest.raises(ValueError, match="Missing"):
            config._check_orthofinder(env=base | {config.OF_KEYS[key]: str(tmp_path)})
    root = tmp_path / "published"
    sequence = root / "evidence/protein_sequences.parquet"
    sequence.parent.mkdir(parents=True)
    frame = pd.DataFrame(
        {"internal_id": ["A"], "species_label": ["one"], "member_id": ["B"], "sequence": ["AAAA"]}
    )
    frame.to_parquet(path=sequence, index=False)
    monkeypatch.setattr(
        resource, "open_resource", lambda *, path: SimpleNamespace(resource_path=root)
    )
    profile = tmp_path / "of.toml"
    profile.write_text(f'workspace = "{tmp_path}/of-work"\n', encoding="utf-8")
    env = base | {config.OF_KEYS["research_config"]: str(profile)}
    found, outputs = config._check_orthofinder(env=env)
    assert found == root and tmp_path / "of-work" in outputs
    assert env[config.OF_KEYS["terminal_motif_parquet"]] == str(sequence)
    frame[["sequence"]].to_parquet(path=sequence, index=False)
    with pytest.raises(ValueError, match="required columns"):
        config._check_orthofinder(env=env)


def test_geometry_uses_selected_bytes(monkeypatch: pytest.MonkeyPatch) -> None:
    """Keep the exact sequence-checked record through the scoring hand-off."""
    from e3app import whatres_ui

    targets = []
    monkeypatch.setattr(suite, "st", SimpleNamespace(session_state={suite.SOURCES: (config.E3,)}))
    monkeypatch.setattr(whatres_ui, "render_whatres", lambda *, models, key: targets.extend(models))
    payload = b"selected coordinates"
    suite.render_geometry(protein_id="example", payload=payload, filename="selected.cif")
    assert targets[0].label == "example"
    assert targets[0].content is payload
    assert targets[0].filename == "selected.cif"


def test_embedded_renderers_and_export(monkeypatch: pytest.MonkeyPatch) -> None:
    """Delegate to both native apps and verify the modern Kaleido call."""
    import orthofinder_interrogation_app.app as of_app
    import plotly.io as pio
    from e3app import exports, streamlit_app

    calls = []
    monkeypatch.setattr(streamlit_app, "render_app", lambda *, embedded: calls.append(embedded))
    monkeypatch.setattr(of_app, "main", lambda *, embedded: calls.append(embedded))
    for area in (config.E3, config.OF):
        suite.render_companion(area=area)
    assert calls == [True, True]
    exported = []

    def renderer(figure, *, format, width, height):
        """Record rendering options without a system browser in this test."""
        exported.append((figure, format, width, height))
        return b"%PDF-1.4\nsynthetic\n%%EOF\n"

    monkeypatch.setattr(pio, "to_image", renderer)
    assert exports.plotly_figure_to_pdf_bytes(figure={}, width=600, height=400).startswith(b"%PDF")
    assert exported == [({}, "pdf", 600, 400)]
