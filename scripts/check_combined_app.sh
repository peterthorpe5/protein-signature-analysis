#!/usr/bin/env bash
# Validate the embedded distributions and the application integration.
set -Eeuo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."

for script in scripts/build_suite_wheels.sh scripts/check_combined_app.sh \
    run_protein_signature_app.sh run_tests.sh; do
    bash -n "$script"
done
python -m pip show e3-python-app orthofinder-results >/dev/null
python -m pycodestyle src tests --max-line-length=100
python -m pydocstyle --convention=google --add-ignore=D105,D107,D202 \
    src/protein_signatures src/protein_signature_app
python -m ruff format --check src tests
python -m ruff check src tests

scratch="$(mktemp -d "${TMPDIR:-/tmp}/psa-checks.XXXXXXXX")"
trap 'rm -rf -- "$scratch"' EXIT
export COVERAGE_FILE="$scratch/coverage"
# A separate integration check. The full project retains its own run_tests.sh gate.
python -m coverage run --branch -m pytest -q --tb=short \
    tests/test_suite.py tests/test_suite_adapters.py tests/test_suite_workflows.py \
    tests/test_app_ui.py tests/test_pipeline_app.py::test_app_launcher_builds_safe_argv_and_runs \
    tests/test_pipeline_app.py::test_shell_app_launcher_preserves_argument_boundaries \
    tests/workbench/test_ui.py
python -m coverage report --fail-under=95 \
    --include='*/protein_signature_app/suite.py,*/protein_signature_app/suite_config.py,*/protein_signature_app/lookup.py'
