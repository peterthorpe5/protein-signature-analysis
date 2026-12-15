"""Resolve trusted suite sources before starting the web server."""

from __future__ import annotations

import logging
import os
import tomllib
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import duckdb

LOGGER = logging.getLogger(__name__)
E3 = "E3"
OF = "OrthoFinder"
SIGNATURES = "Protein signatures"
BROWSE = "Find across results"
SUITE = "PSA_CONNECTED_SOURCES"
E3_KEYS = {
    "duckdb": "E3_RESOURCE_DUCKDB",
    "parquet": "E3_RESOURCE_PARQUET",
    "run_dir": "E3_RESOURCE_RUN_DIR",
    "expression_duckdb": "E3_EXPRESSION_DUCKDB",
    "pocket_review_dir": "E3_POCKET_REVIEW_DIR",
    "human_plant_review_dir": "E3_HUMAN_PLANT_REVIEW_DIR",
    "taxonomy_map": "E3_TAXONOMY_MAP",
    "research_config": "E3_RESEARCH_CONFIG",
    "max_rows": "E3_MAX_TABLE_ROWS",
}
OF_KEYS = {
    "resource": "ORTHOFINDER_RESULTS_RESOURCE",
    "taxonomy_map": "ORTHOFINDER_RESULTS_TAXONOMY",
    "expected_taxa": "ORTHOFINDER_RESULTS_EXPECTED_TAXA",
    "focus_proteins": "ORTHOFINDER_RESULTS_FOCUS_PROTEINS",
    "cache_dir": "ORTHOFINDER_RESULTS_CACHE",
    "terminal_motif_parquet": "ORTHOFINDER_RESULTS_TERMINAL_MOTIF_PARQUET",
    "research_config": "ORTHOFINDER_RESEARCH_CONFIG",
    "log": "ORTHOFINDER_RESULTS_APP_LOG",
}


def _require_wheel(*, name: str, expected: str) -> None:
    """Check the companion version before relying on its embedding interface.

    Args:
        name: Distribution name.
        expected: Compatible suite build.

    Raises:
        ValueError: If the local wheel is absent or incompatible.
    """
    try:
        actual = version(distribution_name=name)
    except PackageNotFoundError:
        actual = "missing"
    if actual != expected:
        raise ValueError(
            f"Install the suite wheel {name}=={expected} (found {actual}). "
            "See docs/combined_app.md."
        )


def release_paths(*, release: Path) -> dict[str, str]:
    """Locate a single E3 database and optional reviews under one release.

    Args:
        release: Local export root, full workflow directory or DuckDB file.

    Returns:
        Explicit source paths suitable for an E3 configuration.

    Raises:
        ValueError: If the release contains no unambiguous primary database.
    """
    root = release.expanduser().resolve()
    if root.is_file() and root.suffix.lower() == ".duckdb":
        return {"duckdb": str(root)}
    names = ("10_integrated_resource/duckdb", "duckdb", ".")
    found = {(root / part / "e3_integrated_resource.duckdb").resolve() for part in names}
    databases = [path for path in found if path.is_file()]
    if len(databases) != 1:
        raise ValueError(f"Expected one E3 database under {root}. Specify its .duckdb file.")
    result = {"duckdb": str(databases[0])}
    for key, directory in (
        ("pocket_review_dir", "plant_pocket_review"),
        ("human_plant_review_dir", "pocket_review"),
    ):
        for parent in (root / "human_plant_structural_extension", root):
            if (parent / directory).is_dir():
                result[key] = str(parent / directory)
                break
    return result


def _read_sources(*, path: Path) -> dict[str, dict[str, str]]:
    """Read strict TOML and resolve paths relative to the configuration.

    Args:
        path: File provided by the server operator.

    Returns:
        Normalised sections for the configured applications.

    Raises:
        ValueError: For empty, malformed or unsupported settings.
        OSError: When the configuration cannot be read.
    """
    source = path.expanduser().resolve()
    with source.open("rb") as handle:
        data = tomllib.load(handle)
    keys = {"e3": E3_KEYS, "orthofinder": OF_KEYS}
    if not data or set(data) - keys.keys():
        raise ValueError("Use [e3] or [orthofinder] sections in --suite-config.")
    result = {}
    for section, values in data.items():
        if not isinstance(values, dict) or not values:
            raise ValueError(f"Supply settings in [{section}].")
        paths = {}
        for key, value in values.items():
            if key not in keys[section]:
                raise ValueError(f"Unknown setting {section}.{key}")
            if key == "max_rows":
                if type(value) is not int or not 1 <= value <= 100_000:
                    raise ValueError("max_rows must be an integer between 1 and 100000.")
                paths[key] = str(value)
            else:
                if not isinstance(value, str) or not value.strip():
                    raise ValueError(f"Supply a path for {section}.{key}.")
                paths[key] = str((source.parent / Path(value).expanduser()).resolve())
        result[section] = paths
    return result


def _check_e3(*, env: dict[str, str]) -> tuple[Path, list[Path]]:
    """Exercise the native E3 opener without changing the release.

    Args:
        env: Child process settings.

    Returns:
        Read-only source and any configured research workspace.
    """
    _require_wheel(name="e3-python-app", expected="0.24.0+psa.1")
    from e3app.config import config_from_environment, validate_config
    from e3app.data import list_relations, open_resource
    from e3app.errors import AppError
    from e3app.research.common import load_config

    try:
        config = config_from_environment(environment=env)
        validate_config(config=config)
        with open_resource(config=config) as connection:
            if not list_relations(connection=connection):
                raise ValueError("Empty E3 resource.")
        workspace = []
        if "E3_RESEARCH_CONFIG" in env:
            workspace.append(load_config(path=Path(env["E3_RESEARCH_CONFIG"])).workspace)
        return config.source_path, workspace
    except AppError as error:
        raise ValueError(f"Cannot open E3 data. {error}") from error


def _check_orthofinder(*, env: dict[str, str]) -> tuple[Path, list[Path]]:
    """Validate a published OrthoFinder resource, sidecars and job destinations.

    Args:
        env: Child settings to complete with resolved resource and sequence paths.

    Returns:
        Read-only source and configured writable destinations.
    """
    _require_wheel(name="orthofinder-results", expected="0.13.0+psa.1")
    from orthofinder_interrogation_app.distance_data import default_cache_directory
    from orthofinder_interrogation_app.research.common import load_config
    from orthofinder_interrogation_app.resource import open_resource
    from orthofinder_interrogation_app.terminal_motif import validate_sequence_sidecar
    from orthofinder_results.errors import OrthoFinderResultsError

    if OF_KEYS["resource"] not in env:
        raise ValueError("Provide orthofinder.resource.")
    for key in ("taxonomy_map", "expected_taxa", "focus_proteins"):
        if OF_KEYS[key] in env and not Path(env[OF_KEYS[key]]).is_file():
            raise ValueError(f"Missing OrthoFinder {key} file.")
    try:
        resource = open_resource(path=Path(env[OF_KEYS["resource"]]))
        root = resource.resource_path
        env[OF_KEYS["resource"]] = str(root)
        cache = env.setdefault(OF_KEYS["cache_dir"], str(default_cache_directory().resolve()))
        destinations = [Path(cache)]
        if OF_KEYS["log"] in env:
            destinations.append(Path(env[OF_KEYS["log"]]))
        if OF_KEYS["research_config"] in env:
            destinations.append(load_config(path=Path(env[OF_KEYS["research_config"]])).workspace)
        sequence = OF_KEYS["terminal_motif_parquet"]
        bundled = root / "evidence" / "protein_sequences.parquet"
        if sequence in env or bundled.is_file():
            path = validate_sequence_sidecar(path=Path(env.get(sequence, str(bundled))))
            env[sequence] = str(path)
        return root, destinations
    except OrthoFinderResultsError as error:
        raise ValueError(f"Cannot open OrthoFinder data. {error}") from error


def suite_environment(
    *,
    config: Path | None,
    release: Path | None,
    orthofinder: Path | None,
    signatures: Path | None,
    workspace: Path | None,
) -> dict[str, str]:
    """Construct a private environment with only the requested sources.

    Args:
        config: Optional TOML with explicit paths and sidecars.
        release: E3 release shortcut.
        orthofinder: Published OrthoFinder directory or database shortcut.
        signatures: Verified campaign root, if attached.
        workspace: Signature workbench destination, if configured.

    Returns:
        Validated environment for the new Streamlit process.

    Raises:
        ValueError: If data, packages or destinations are incompatible.
    """
    sources = _read_sources(path=config) if config else {}
    if (release and "e3" in sources) or (orthofinder and "orthofinder" in sources):
        raise ValueError("Supply each source once, via TOML or its launch option.")
    if release:
        sources["e3"] = release_paths(release=release)
    if orthofinder:
        sources["orthofinder"] = {"resource": str(orthofinder.expanduser().resolve())}
    env = os.environ.copy()
    for name in (*E3_KEYS.values(), *OF_KEYS.values(), SUITE):
        env.pop(name, None)
    roots = [signatures] if signatures else []
    destinations = [workspace] if workspace else []
    connected = []
    for section, name, mapping, check in (
        ("e3", E3, E3_KEYS, _check_e3),
        ("orthofinder", OF, OF_KEYS, _check_orthofinder),
    ):
        if section in sources:
            env.update({mapping[key]: value for key, value in sources[section].items()})
            try:
                root, writable = check(env=env)
            except (ImportError, duckdb.Error) as error:
                raise ValueError(f"Could not load {name}. {error}") from error
            roots.append(root)
            destinations.extend(writable)
            if name == E3:
                roots.extend(
                    Path(env[k])
                    for k in (
                        "E3_POCKET_REVIEW_DIR",
                        "E3_HUMAN_PLANT_REVIEW_DIR",
                    )
                    if k in env
                )
            connected.append(name)
    resolved = [path.expanduser().resolve() for path in destinations]
    for index, target in enumerate(resolved):
        if any(target.is_relative_to(root.resolve()) for root in roots):
            raise ValueError("Keep writable destinations outside every published resource.")
        if target in resolved[:index]:
            raise ValueError("Use separate workspaces for different analyses.")
    LOGGER.info("Validated companion sources %s", connected)
    env[SUITE] = ",".join(connected)
    return env
