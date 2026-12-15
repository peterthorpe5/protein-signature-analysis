"""Launch, identity, lookup and routing boundaries for the combined viewer."""

from __future__ import annotations

import ast
import os
import subprocess
from pathlib import Path
from types import SimpleNamespace

import duckdb
import pandas as pd
import pytest

from protein_signature_app import launcher, lookup, suite
from protein_signature_app import suite_config as config


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("", "sections"),
        ("[other]\na = 1", "sections"),
        ("e3 = 3", "settings"),
        ("[orthofinder]", "settings"),
        ('[e3]\ndatabase = "bad"', "Unknown"),
        ("[e3]\nmax_rows = true", "integer"),
        ("[e3]\nmax_rows = 0", "integer"),
        ("[e3]\nmax_rows = 100001", "integer"),
        ("[e3]\nduckdb = 1", "path"),
        ('[orthofinder]\nresource = ""', "path"),
    ],
)
def test_bad_profile(*, tmp_path: Path, text: str, message: str) -> None:
    """Reject mistyped profiles before attempting any imports."""
    profile = tmp_path / "suite.toml"
    profile.write_text(data=text, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        config._read_sources(path=profile)


def test_release_layout(tmp_path: Path) -> None:
    """Recognise both cache layouts and reject ambiguous databases."""
    with pytest.raises(ValueError, match="one E3"):
        config.release_paths(release=tmp_path)
    primary = tmp_path / "10_integrated_resource/duckdb/e3_integrated_resource.duckdb"
    primary.parent.mkdir(parents=True)
    primary.touch()
    reviews = tmp_path / "human_plant_structural_extension"
    (reviews / "plant_pocket_review").mkdir(parents=True)
    (reviews / "pocket_review").mkdir()
    selected = config.release_paths(release=tmp_path)
    assert selected["duckdb"] == str(primary)
    assert selected["pocket_review_dir"] == str(reviews / "plant_pocket_review")
    assert selected["human_plant_review_dir"] == str(reviews / "pocket_review")
    assert config.release_paths(release=primary) == {"duckdb": str(primary)}
    (tmp_path / primary.name).touch()
    with pytest.raises(ValueError, match="one E3"):
        config.release_paths(release=tmp_path)


def test_depend_on_known_adapters_only() -> None:
    """A standalone installation or stale pin gets an actionable error."""
    with pytest.raises(ValueError, match="missing"):
        config._require_wheel(name="psa-no-such-distribution", expected="1")
    with pytest.raises(ValueError, match="suite wheel"):
        config._require_wheel(name="pytest", expected="1")


def test_configuration_isolated(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Do not leak stale resources or accept overlapping workspaces."""
    monkeypatch.setenv("E3_RESOURCE_DUCKDB", "inherited")
    monkeypatch.setenv("E3_WHATRES_DIR", "tools")
    monkeypatch.setenv("ORTHOFINDER_RESULTS_TAXONOMY", "old")
    db = tmp_path / "db.duckdb"
    db.touch()
    monkeypatch.setattr(config, "_check_e3", lambda *, env: (db, [tmp_path / "job"]))
    args = dict(config=None, release=db, orthofinder=None, signatures=None, workspace=None)
    env = config.suite_environment(**args)
    assert "ORTHOFINDER_RESULTS_TAXONOMY" not in env
    assert env["E3_WHATRES_DIR"] == "tools"
    assert env["E3_RESOURCE_DUCKDB"] == str(db)
    assert os.environ["E3_RESOURCE_DUCKDB"] == "inherited"
    with pytest.raises(ValueError, match="outside"):
        config.suite_environment(**(args | {"signatures": tmp_path}))
    with pytest.raises(ValueError, match="separate"):
        config.suite_environment(**(args | {"workspace": tmp_path / "job"}))

    def broken(*, env: dict[str, str]) -> None:
        """Exercise a missing optional dependency."""
        raise ImportError("unavailable")

    monkeypatch.setattr(config, "_check_e3", broken)
    with pytest.raises(ValueError, match="Could not load"):
        config.suite_environment(**args)


def test_launch_options_and_shell_boundaries(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Keep shell paths with spaces intact and refuse an invalid launch."""
    assert launcher.main(argv=["--suite-config", str(tmp_path / "absent")]) == 2
    shim = tmp_path / "conda"
    shim.write_text("#!/usr/bin/env bash\nprintf '%s\\n' \"$@\"\n", encoding="utf-8")
    shim.chmod(0o755)
    monkeypatch.setenv("PATH", f"{tmp_path}{os.pathsep}{os.environ['PATH']}")
    root = Path(__file__).parents[1]
    command = ["bash", str(root / "run_protein_signature_app.sh")]
    options = ["--e3-release", "path to E3", "--orthofinder-resource", "path to OF"]
    result = subprocess.run(
        args=command + options + ["--validate-only"], check=True, capture_output=True, text=True
    )
    assert result.stdout.splitlines()[5:9] == options
    assert result.stdout.splitlines()[-1] == "--validate-only"
    for options in ([], ["--workbench-config"], ["--e3-release"], ["--suite-config"]):
        assert subprocess.run(args=command + options, check=False).returncode == 2
    builder = ["bash", str(root / "scripts/build_suite_wheels.sh")]
    for options in (["--unknown"], ["--output-dir"], ["--e3-repo", "--bad"]):
        assert subprocess.run(args=builder + options, check=False).returncode == 2
    assert subprocess.run(args=builder + ["--help"], check=False).returncode == 0


def test_validation_checks_the_full_inventory(tmp_path: Path) -> None:
    """A few files with the right names must not pass the full integrity check."""
    for name in ("COMPLETED.json", "manifest.json", "protein_signatures.duckdb"):
        (tmp_path / name).write_bytes(b"{}")
    assert launcher.main(argv=["--resource", str(tmp_path), "--validate-only"]) == 2


def test_literal_search_and_preview(tmp_path: Path) -> None:
    """Limit the preview independently and retain exact keys on a large HOG."""
    db = tmp_path / "proteins.duckdb"
    (tmp_path / "run_metadata.json").write_text('{"campaign": {}}', encoding="utf-8")
    with duckdb.connect(database=str(db)) as conn:
        conn.execute("""
            CREATE TABLE proteins AS SELECT 'p' || i AS protein_id, 42 AS sequence_length
                FROM range(210) AS t(i);
            CREATE TABLE orthofinder_memberships AS SELECT
                protein_id, 'Species' AS species_label, 'run' AS run_id, 'HOG' AS group_type,
                'N0' AS hierarchy_node, 'N0.HOG0000001' AS group_id FROM proteins
        """)
    args = dict(source=config.SIGNATURES, scope=lookup.GROUP, database=db, term="N0.HOG0000001")
    hit = lookup.find_matches(**args)
    assert hit.count == 210 and len(hit.rows) == lookup.LIMIT
    assert hit.rows.iloc[0]["run_id"] == "run" and "_total" not in hit.rows
    for value in ("N0.HOG", "%", "N0.HOG0000001' OR '1'='1"):
        assert lookup.find_matches(**(args | {"term": value})).count == 0
    hit = lookup.find_matches(**(args | {"term": " p42 ", "scope": lookup.PROTEIN}))
    assert hit.rows.protein_id.tolist() == ["p42"]
    for extra in (
        {"term": ""},
        {"term": "a\nb"},
        {"term": "x" * 201},
        {"scope": "other"},
        {"source": "other"},
        {"database": None},
    ):
        with pytest.raises(ValueError):
            lookup.find_matches(**(args | extra))
    empty = lookup._preview(frame=pd.DataFrame(columns=["_total"]), release="test")
    assert empty.count == 0


def test_standalone_routes(monkeypatch: pytest.MonkeyPatch) -> None:
    """Only the workbench appears without a published signature campaign."""
    sources = (config.SIGNATURES,)
    tasks = suite.task_catalogue(sources=sources, campaign=False)
    assert list(tasks.values()) == [(config.SIGNATURES, suite.WORKBENCH)]
    assert len(suite.task_catalogue(sources=sources, campaign=True)) == 12
    state = {suite.LAST: config.OF, "old_selection": True, suite.RESULT: "retain"}
    monkeypatch.setattr(suite, "st", SimpleNamespace(session_state=state))
    suite._choose_task(catalogue=tasks)
    assert suite.REQUEST not in state
    state[suite.FINDER] = next(iter(tasks))
    suite._choose_task(catalogue=tasks)
    suite._activate(area=config.SIGNATURES)
    assert state["signature-app-page"] == suite.WORKBENCH
    assert state[suite.RESULT] == "retain" and "old_selection" not in state
    suite.request_page(area=config.SIGNATURES, page="Protein & Pfam", record={"protein_id": "A"})
    suite._activate(area=config.SIGNATURES)
    assert state["signature-exact-protein"] == "A"
    suite._activate(area=config.SIGNATURES)
    suite.render_geometry(protein_id="A", payload=b"", filename="A.pdb")
    with pytest.raises(ValueError, match="Unknown"):
        suite.render_companion(area="unknown")


def test_local_help_for_native_inputs() -> None:
    """Every input control has a local explanation in addition to page guidance."""
    inputs = {
        "selectbox",
        "radio",
        "checkbox",
        "slider",
        "number_input",
        "multiselect",
        "text_input",
        "text_area",
        "file_uploader",
        "toggle",
        "pills",
        "segmented_control",
        "select_slider",
        "date_input",
        "color_picker",
    }
    for path in Path(suite.__file__).parent.rglob("*.py"):
        tree = ast.parse(source=path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute):
                if node.func.attr in inputs:
                    assert any(kw.arg == "help" for kw in node.keywords), (path, node.lineno)
