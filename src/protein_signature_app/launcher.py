"""Console launcher for the Streamlit protein-signature application."""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections.abc import Sequence
from pathlib import Path

from protein_signatures.errors import ProteinSignatureError
from protein_signatures.workbench.config import load_config

from .backend import app_database_path, resolve_database
from .suite_config import suite_environment


def build_parser() -> argparse.ArgumentParser:
    """Build the application launcher parser.

    Returns:
        Configured argument parser.
    """

    parser = argparse.ArgumentParser(prog="protein-signature-app")
    parser.add_argument("--resource", type=Path)
    parser.add_argument("--workbench-config", type=Path)
    parser.add_argument("--suite-config", type=Path, help="Trusted TOML with sources and sidecars.")
    parser.add_argument("--e3-release", type=Path, help="E3 cache directory or DuckDB file.")
    parser.add_argument("--orthofinder-resource", type=Path, help="Published resource or DuckDB.")
    parser.add_argument(
        "--validate-only", action="store_true", help="Check inputs without serving."
    )
    parser.add_argument("--port", default=8501, type=int)
    parser.add_argument("--address", default="localhost")
    return parser


def build_streamlit_command(
    *, database: Path | None, port: int, address: str, workbench_config: Path | None = None
) -> tuple[str, ...]:
    """Build the argument-safe Streamlit launch command.

    Args:
        database: Verified DuckDB path.
        port: TCP port from 1 to 65535.
        address: Streamlit bind address.
        workbench_config: Optional trusted server profile for independent analysis jobs.

    Returns:
        Subprocess argument tuple.

    Raises:
        ValueError: If the port or address is invalid.
    """

    if not 1 <= port <= 65535:
        raise ValueError("port must be between 1 and 65535")
    if not address or any(character.isspace() for character in address):
        raise ValueError("address must be non-empty and contain no whitespace")
    app_path = Path(__file__).with_name("app.py").resolve()
    command = (
        sys.executable,
        "-m",
        "streamlit",
        "run",
        str(app_path),
        "--server.port",
        str(port),
        "--server.address",
        address,
        "--",
    )
    if database is not None:
        command += ("--resource", str(database.parent))
    if workbench_config is not None:
        command += ("--workbench-config", str(workbench_config.expanduser().resolve()))
    return command


def main(argv: Sequence[str] | None = None) -> int:
    """Check required paths and launch the verified Streamlit viewer.

    Args:
        argv: Optional launcher arguments.

    Returns:
        Child process exit code or validation failure code.
    """

    arguments = build_parser().parse_args(argv)
    try:
        combined = arguments.suite_config or arguments.e3_release or arguments.orthofinder_resource
        if not (arguments.resource or arguments.workbench_config or combined):
            raise ValueError(
                "Supply --resource, --workbench-config, --e3-release, "
                "--orthofinder-resource or --suite-config."
            )
        workspace = None
        if arguments.workbench_config is not None:
            profile = load_config(path=arguments.workbench_config)
            workspace = Path(profile.workspace)
            if arguments.resource is None and profile.resource:
                arguments.resource = Path(profile.resource)
        opener = resolve_database if arguments.validate_only else app_database_path
        database = opener(resource=arguments.resource) if arguments.resource else None
        command = build_streamlit_command(
            database=database,
            port=arguments.port,
            address=arguments.address,
            workbench_config=arguments.workbench_config,
        )
        options = {}
        if combined:
            options["env"] = suite_environment(
                config=arguments.suite_config,
                release=arguments.e3_release,
                orthofinder=arguments.orthofinder_resource,
                signatures=database.parent if database else None,
                workspace=workspace,
            )
            command += ("--combined",)
        if arguments.validate_only:
            print("Validated all requested data sources.")
            return 0
        return subprocess.run(command, check=False, **options).returncode
    except (ProteinSignatureError, ValueError, OSError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
