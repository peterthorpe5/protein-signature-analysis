#!/usr/bin/env bash
# Build companion distributions from immutable Git trees in a private directory.
set -Eeuo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
e3_ref=9e2e475043df0274a1135534715a70fb170de450
of_ref=aa3c4bcc8cc75e96b9d4d54c2d57ff800d007775
e3_source=""
of_source=""
destination="$root/dist/companions"

while (( $# )); do
    case "$1" in
        --help|-h)
            echo 'Usage: bash scripts/build_suite_wheels.sh [--output-dir DIR] [--e3-repo DIR] [--orthofinder-repo DIR]'
            exit 0 ;;
        --output-dir|--e3-repo|--orthofinder-repo)
            if (( $# < 2 )) || [[ -z "$2" || "$2" == --* ]]; then
                echo "Supply a directory after $1" >&2
                exit 2
            fi
            case "$1" in
                --output-dir) destination="$2" ;;
                --e3-repo) e3_source="$2" ;;
                --orthofinder-repo) of_source="$2" ;;
            esac
            shift 2 ;;
        *) echo "Unknown option $1" >&2; exit 2 ;;
    esac
done

scratch="$(mktemp -d "${TMPDIR:-/tmp}/psa-build.XXXXXXXX")"
trap 'rm -rf -- "$scratch"' EXIT

extract_revision() {
    local source="$1" name="$2" revision="$3" target="$4"
    shift 4
    if [[ -z "$source" ]]; then
        source="$scratch/$name.git"
        git init --quiet --bare "$source"
        git -C "$source" remote add origin "https://github.com/peterthorpe5/$name.git"
        git -C "$source" fetch --depth=1 --filter=blob:none origin "$revision"
    fi
    git -C "$source" cat-file -e "$revision^{commit}"
    mkdir -p "$target"
    git -C "$source" archive --format=tar "$revision" -- "$@" | tar -xf - -C "$target"
}

extract_revision "$e3_source" E3_project_draft "$e3_ref" "$scratch/e3" e3_python_app LICENSE
extract_revision "$of_source" orthofinder-results "$of_ref" "$scratch/of" .
cp "$scratch/e3/LICENSE" "$scratch/e3/e3_python_app/LICENSE"

# Use isolated repositories so nested builds never write into the caller's checkout.
for partner in e3 of; do
    if [[ "$partner" == e3 ]]; then
        patch="$root/integrations/e3-0.24.0.patch"
    else
        patch="$root/integrations/orthofinder-0.13.0.patch"
    fi
    git init -q "$scratch/$partner"
    git -C "$scratch/$partner" apply --check "$patch"
    git -C "$scratch/$partner" apply "$patch"
done

python -m pip wheel --no-deps --wheel-dir "$scratch/wheels" \
    "$scratch/e3/e3_python_app" "$scratch/of"
mkdir -p "$destination"
cp "$scratch/wheels/"*.whl "$destination/"
echo "Built E3 and OrthoFinder wheels in $destination"
