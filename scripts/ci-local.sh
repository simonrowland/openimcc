#!/usr/bin/env bash
#
# Run the CI gates on this machine.
#
# GitHub Actions is the nominal home for these, but it is not always available
# (a billing lock stops jobs before they start, and a workflow that never runs
# is decorative). This script is the same set of gates, runnable locally, so
# "CI passed" means something either way.
#
# It is deliberately NOT just `pytest`. Two of the three gates catch failures
# the test suite cannot see on a developer machine:
#
#   drift gate  - a datapack edited under an unchanged version string silently
#                 moves every activity the engine reports.
#   core-only   - the package promises `pip install openimcc` needs numpy and
#                 scipy alone. One convenience import in a core module breaks
#                 that for users while every local test still passes, because
#                 the dev environment has the extras installed.
#
# The test-matrix venv installs the dev extra with requirements-test.txt as a
# constraint, so it resolves the same versions as a runner that installs that
# file directly. Bump those pins, and any exact float-bit digest that moves,
# together; the file names the tests. The core-only venv stays unpinned: the
# gate proves numpy and scipy are sufficient, not that a particular build is
# frozen.
#
# Usage:  scripts/ci-local.sh [--quick] [--fast] | --floor
#           --floor   Python 3.12 minimum dependencies, excluding exact output pins
#           --quick   current interpreter only; skip the version matrix
#           --fast    exclude tests marked slow
set -uo pipefail

cd "$(dirname "$0")/.."
QUICK=0
FAST=0
FLOOR=0
for ARG in "$@"; do
    case "$ARG" in
        --floor) FLOOR=1 ;;
        --quick) QUICK=1 ;;
        --fast) FAST=1 ;;
        *) printf 'Usage: scripts/ci-local.sh [--quick] [--fast] | --floor\n' >&2; exit 2 ;;
    esac
done

# Keep module fixtures and process-local caches together on one worker per file.
WORKERS="${OPENIMCC_TEST_WORKERS:-1}"
if [[ ! "$WORKERS" =~ ^[1-9][0-9]*$ ]]; then
    printf 'OPENIMCC_TEST_WORKERS must be a positive integer\n' >&2
    exit 2
fi
if (( WORKERS > 1 )); then
    export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
fi

RED=$'\033[31m'; GRN=$'\033[32m'; YEL=$'\033[33m'; DIM=$'\033[2m'; OFF=$'\033[0m'
FAILED=(); SKIPPED=()

pass() { printf '%s  PASS%s  %s\n' "$GRN" "$OFF" "$1"; }
fail() { printf '%s  FAIL%s  %s\n' "$RED" "$OFF" "$1"; FAILED+=("$1"); }
skip() { printf '%s  SKIP%s  %s %s(%s)%s\n' "$YEL" "$OFF" "$1" "$DIM" "$2" "$OFF"; SKIPPED+=("$1"); }
head() { printf '\n%s== %s ==%s\n' "$DIM" "$1" "$OFF"; }

# Prefer uv: it creates throwaway venvs in ~a second and can fetch interpreters
# we do not have. Without it we fall back to whatever is already on PATH.
if command -v uv >/dev/null 2>&1; then HAVE_UV=1; else HAVE_UV=0; fi

TMPROOT="$(mktemp -d)"
trap 'rm -rf "$TMPROOT"' EXIT

# --------------------------------------------------------------------------
head "datapack drift"
# First on purpose: a drifted pack makes every residual below it meaningless,
# so failing here is clearer than a confusing test failure downstream.
if python3 tools/packmanifest.py --check >/dev/null 2>&1; then
    pass "packs match MANIFEST.json"
else
    fail "datapack drift (run: python3 tools/packmanifest.py --write)"
    python3 tools/packmanifest.py --check 2>&1 | sed 's/^/        /'
fi

# --------------------------------------------------------------------------
head "test matrix"
RAN=0
CONSTRAINTS=requirements-test.txt
if (( FLOOR )); then
    VERSIONS=(3.12)
    CONSTRAINTS="$TMPROOT/floor.txt"
    {
        grep -Ev '^(numpy|scipy|pandas)==' requirements-test.txt
        python3 - <<'PYTHON'
import tomllib

with open("pyproject.toml", "rb") as stream:
    project = tomllib.load(stream)["project"]
for requirement in project["dependencies"] + project["optional-dependencies"]["gas"]:
    print(requirement.replace(">=", "=="))
PYTHON
    } > "$CONSTRAINTS" || exit 1
elif [ "$QUICK" = "1" ]; then
    VERSIONS=("$(python3 -c 'import sys;print(f"{sys.version_info.major}.{sys.version_info.minor}")')")
else
    VERSIONS=(3.12 3.13 3.14)
fi

for V in "${VERSIONS[@]}"; do
    VENV="$TMPROOT/py$V"
    if [ "$HAVE_UV" = "1" ]; then
        uv venv --python "$V" "$VENV" >/dev/null 2>&1 || { skip "tests on $V" "interpreter unavailable"; continue; }
        VPY="$VENV/bin/python"
        # -c pins the dev extra to requirements-test.txt. The core-only gate
        # below does not use that constraint.
        uv pip install --python "$VPY" -q -c "$CONSTRAINTS" -e ".[dev]" >/dev/null 2>&1 || { fail "install on $V"; continue; }
    else
        command -v "python$V" >/dev/null 2>&1 || { skip "tests on $V" "no python$V and no uv"; continue; }
        "python$V" -m venv "$VENV" >/dev/null 2>&1 || { skip "tests on $V" "venv creation failed"; continue; }
        VPY="$VENV/bin/python"
        "$VPY" -m pip install -q -c "$CONSTRAINTS" -e ".[dev]" >/dev/null 2>&1 || { fail "install on $V"; continue; }
    fi
    # Gate on pytest's exit status, not on the summary text alone: a run that
    # ends "1 passed, 1 error" still matches '^[0-9]+ passed'. Exit 0 is the
    # only pass; the summary must also carry no failed/error count.
    # -rs keeps an unrecorded cold-cost CPU class visible. -rfE lists
    # every failing and erroring node id in the summary, so a remote run's
    # captured tail names what failed.
    TEST_TIMEOUT=2400
    [ "$FAST" -eq 1 ] && TEST_TIMEOUT=900
    PYTEST_ARGS=(-q -W error -rfEs "--timeout=$TEST_TIMEOUT")
    if (( FLOOR )); then
        PYTEST_ARGS+=(-m "not bit_exact")
        # xdist omits deselections from its summary.
        if (( WORKERS > 1 )); then
            "$VPY" -m pytest tests/ --collect-only -q -m "not bit_exact" | tail -1 || exit 1
        fi
    elif (( FAST )); then
        PYTEST_ARGS+=(-m "not slow")
    fi
    (( WORKERS > 1 )) && PYTEST_ARGS+=(-n "$WORKERS" --dist loadfile)
    LOG="$TMPROOT/pytest-$V.log"
    if "$VPY" -m pytest tests/ "${PYTEST_ARGS[@]}" 2>&1 | tee "$LOG"; then
        RC=0
    else
        RC=$?
    fi
    LAST="$(tail -1 "$LOG")"
    RAN=$((RAN + 1))
    if [ "$RC" -eq 0 ] && printf '%s' "$LAST" | grep -qE '^[0-9]+ passed' \
        && ! printf '%s' "$LAST" | grep -qE '[0-9]+ (failed|errors?)'; then
        # A green run still prints skip reasons, including unrecorded CPU classes.
        grep 'SKIPPED' "$LOG" | sed 's/^/        /' || true
        pass "tests on $V  $DIM$LAST$OFF"
    else
        fail "tests on $V"
        # Name every failing and erroring node (the -rfE summary lines), then
        # the final count line; a plain tail would show only the skip list.
        grep -E '^(FAILED|ERROR) ' "$LOG" | sed 's/^/        /' || true
        printf '%s\n' "$LAST" | sed 's/^/        /'
    fi
done

# --------------------------------------------------------------------------
head "core-only install"
# The gate the dev environment can never catch: install WITHOUT extras and
# prove the core solve still works. pandas and yaml must be absent, or the
# check proves nothing.
VENV="$TMPROOT/core"
CORE_VPY="$VENV/bin/python"
if [ "$HAVE_UV" = "1" ]; then
    uv venv "$VENV" >/dev/null 2>&1 && uv pip install --python "$CORE_VPY" -q -e . >/dev/null 2>&1
else
    python3 -m venv "$VENV" >/dev/null 2>&1 && "$CORE_VPY" -m pip install -q -e . >/dev/null 2>&1
fi
if [ -x "$CORE_VPY" ]; then
    OUT="$("$CORE_VPY" - <<'PY' 2>&1
import importlib.util, sys
present = [m for m in ("pandas", "yaml") if importlib.util.find_spec(m)]
if present:
    sys.exit(f"vacuous: {present} installed; this gate must run without them")
from openimcc import load_datapack, evaluate
pack = load_datapack("src/openimcc/data/packs/imcc-sf04-v1.0.2.json")
r = evaluate({"SiO2": 0.45, "MgO": 0.10, "CaO": 0.15,
              "Al2O3": 0.15, "FeO": 0.15}, 1800.0, pack)
assert r.D > 1.0, r.D
print(f"core-only solve OK, D = {r.D:.6f}")
PY
)"
    if printf '%s' "$OUT" | grep -q 'core-only solve OK'; then
        pass "core install needs numpy+scipy only  $DIM$(printf '%s' "$OUT" | tail -1)$OFF"
    else
        fail "core-only install"
        printf '%s' "$OUT" | tail -8 | sed 's/^/        /'
    fi
else
    fail "core-only install (could not build the venv)"
fi

# --------------------------------------------------------------------------
# A matrix in which no interpreter ran pytest proves nothing: every skip is
# green only if at least one version actually ran the suite.
[ "$RAN" -eq 0 ] && fail "test matrix (no interpreter ran the suite)"
printf '\n'
if [ ${#FAILED[@]} -eq 0 ]; then
    printf '%sall gates passed%s' "$GRN" "$OFF"
    [ ${#SKIPPED[@]} -gt 0 ] && printf ' %s(%d skipped)%s' "$DIM" "${#SKIPPED[@]}" "$OFF"
    printf '\n'; exit 0
fi
printf '%s%d gate(s) failed:%s\n' "$RED" "${#FAILED[@]}" "$OFF"
printf '  - %s\n' "${FAILED[@]}"
exit 1
