"""Exercise both pinned distributions and the combined Streamlit server."""

from __future__ import annotations

import sys
from pathlib import Path
from tempfile import TemporaryDirectory

import pytest
from streamlit.testing.v1 import AppTest
from suite_samples import make_e3, make_orthofinder

from protein_signature_app import launcher, lookup, suite
from protein_signature_app import suite_config as config

pytest.importorskip("e3app")
pytest.importorskip("orthofinder_interrogation_app")
APP = Path(__file__).parents[1] / "src/protein_signature_app/app.py"


@pytest.fixture(name="releases", scope="module")
def fixture_releases():
    """Keep the OrthoFinder publisher outside its prohibited temporary roots."""
    with TemporaryDirectory(dir=Path.home(), prefix="psa-suite-test-") as directory:
        root = Path(directory)
        make_e3(root=root / "e3")
        make_orthofinder(root=root)
        yield root


@pytest.fixture(name="connected")
def fixture_connected(releases: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Simulate the environment of a new Streamlit child process."""
    env = config.suite_environment(
        config=None,
        release=releases / "e3",
        orthofinder=releases / "orthofinder",
        signatures=None,
        workspace=None,
    )
    for key in (config.SUITE, *config.E3_KEYS.values(), *config.OF_KEYS.values()):
        if key in env:
            monkeypatch.setenv(key, env[key])
        else:
            monkeypatch.delenv(key, raising=False)
    return releases


def test_launch_with_real_packages_and_validate_only(
    releases: Path, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Exercise TOML, the shell shortcuts and a non-serving validation pass."""
    import subprocess

    profile = tmp_path / "suite.toml"
    (tmp_path / "research.toml").write_text(
        'workspace = "/not-used-for-writes/different"\n', encoding="utf-8"
    )
    profile.write_text(
        f'[e3]\nduckdb = "{releases}/e3/duckdb/e3_integrated_resource.duckdb"\n'
        'research_config = "research.toml"\nmax_rows = 75\n'
        f'[orthofinder]\nresource = "{releases}/orthofinder"\n'
        'log = "logs/tests.log"\ncache_dir = "cache"\n',
        encoding="utf-8",
    )
    monkeypatch.setenv("E3_RESOURCE_PARQUET", "stale")
    args = ["--suite-config", str(profile)]
    assert launcher.main(argv=[*args, "--validate-only"]) == 0
    calls = []

    def capture(command, *, check, env):
        """Capture the command and the private environment."""
        calls.append((command, check, env))
        return subprocess.CompletedProcess(args=command, returncode=0)

    monkeypatch.setattr(launcher.subprocess, "run", capture)
    assert launcher.main(argv=args) == 0
    command, check, env = calls[0]
    assert command[-1] == "--combined" and not check
    assert "E3_RESOURCE_PARQUET" not in env
    assert env["E3_MAX_TABLE_ROWS"] == "75"
    assert env["ORTHOFINDER_RESULTS_CACHE"] == str(tmp_path / "cache")
    assert env[config.SUITE] == "E3,OrthoFinder"
    assert launcher.main(argv=[*args, "--e3-release", "other"]) == 2


def test_sources_and_native_navigation(
    connected: Path, monkeypatch: pytest.MonkeyPatch, published_example: Path
) -> None:
    """Go from a protein to each native view without retyping or changing group."""
    monkeypatch.setattr(sys, "argv", [str(APP), "--combined", "--resource", str(published_example)])
    app = AppTest.from_file(APP, default_timeout=120).run()
    assert not app.exception
    assert len(app.selectbox(key=suite.FINDER).options) == 64
    app.text_input[0].set_value("fbox01")
    next(button for button in app.button if button.label == "Search").click().run()
    assert not app.exception
    records = app.session_state[suite.RESULT][2]
    assert [m.count for m in records.values()] == [1, 1, 2]
    assert len(app.get("download_button")) == 3
    app.button(key="open_Protein signatures_Protein & Pfam").click().run()
    assert not app.exception
    assert app.text_input(key="signature-exact-protein").value == "fbox01"
    app.text_input(key="signature-exact-protein").set_value("fbox02").run()
    app.button(key="psa_related").click().run()
    assert app.session_state[suite.RESULT][1] == "fbox02"
    assert app.session_state[suite.RESULT][2][config.E3].count == 0
    app.text_input(key="psa_lookup_term").set_value("fbox01")
    next(button for button in app.button if button.label == "Search").click().run()
    app.button(key="open_E3_Protein & HOG search").click().run()
    assert not app.exception
    assert any("Evidence dossier: N0.HOG0000001" in box.value for box in app.markdown)
    assert app.radio(key="signature_e3_mode").value == "exact"
    app.run()
    assert app.text_area(key="signature_e3_input").value == "N0.HOG0000001"
    assert "signature-exact-protein" not in app.session_state
    app.button(key="psa_suite_return").click().run()
    app.button(key="open_E3_Expression").click().run()
    assert not app.exception
    assert any("N0.HOG0000001" in str(item.value) for item in [*app.caption, *app.text_input])
    app.button(key="psa_suite_return").click().run()
    choices = app.selectbox(key="psa_match_OrthoFinder")
    assert choices.value is None
    choices.set_value(next(label for label in choices.options if "N0.HOG" in label)).run()
    app.button(key="open_OrthoFinder_Cluster explorer").click().run()
    assert not app.exception
    assert app.session_state["orthofinder_active_group"]["group_id"] == "N0.HOG0000001"
    assert app.session_state["orthofinder_active_group"]["hierarchy_node"] == "N0"
    assert app.session_state["app_page"] == "Cluster explorer"


def test_companion_pages_are_reachable(connected: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Drive the real task finder through every configured companion page."""
    monkeypatch.setattr(sys, "argv", [str(APP), "--combined"])
    app = AppTest.from_file(APP, default_timeout=120).run()
    assert not app.exception
    tasks = suite.task_catalogue(sources=(config.E3, config.OF), campaign=False)
    assert len(tasks) == 52
    for label, (area, page) in tasks.items():
        app.selectbox(key=suite.FINDER).set_value(label).run()
        assert not app.exception, (page, app.exception)
        assert app.session_state[suite.AREA] == area
        if area == config.E3:
            stage = app.session_state["e3_navigation_stage"]
            assert app.session_state[f"e3_navigation_page_{stage}"] == page
        else:
            assert app.session_state["app_page"] == page
            assert next(item for item in app.text_input if item.label == "Data resource").disabled
    app.button(key="psa_suite_return").click().run()
    app.button(key="landing_E3_Expression").click().run()
    assert app.session_state[suite.AREA] == config.E3


def test_group_search_and_missing_membership(
    connected: Path, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Group lookup is exact, and insufficient release coverage is explicit."""
    import duckdb

    for source in (config.OF, config.E3):
        hit = lookup.find_matches(
            source=source, term="N0.HOG0000001", scope=lookup.GROUP, database=None
        )
        assert hit.count == 1
        assert hit.rows["group_id"].tolist() == ["N0.HOG0000001"]
        assert (
            lookup.find_matches(
                source=source, term="N0.HOG0009999", scope=lookup.GROUP, database=None
            ).count
            == 0
        )
    limited = tmp_path / "limited.duckdb"
    with duckdb.connect(database=str(limited)) as db:
        db.execute("CREATE TABLE empty_table(id INTEGER)")
    monkeypatch.setenv("E3_RESOURCE_DUCKDB", str(limited))
    with pytest.raises(ValueError, match="membership"):
        lookup.find_matches(source=config.E3, scope=lookup.PROTEIN, term="P", database=None)
    monkeypatch.setattr(sys, "argv", [str(APP), "--combined"])
    app = AppTest.from_file(APP, default_timeout=120).run()
    next(button for button in app.button if button.label == "Search").click().run()
    assert any("before searching" in x.value for x in app.warning)
    app.text_input[0].set_value("not-present")
    next(button for button in app.button if button.label == "Search").click().run()
    assert not app.exception
    assert any("membership" in x.value for x in app.warning)
    assert any("No matching" in x.value for x in app.info)
