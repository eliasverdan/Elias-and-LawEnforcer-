#!/bin/bash
# Builder's development driver (Test S-nu-T): dry controls run N, then the synthetic dry run N with the given switches.
# Usage: dry_pair.sh N [VAR=value ...]   (the extra assignments are exported for the run only)
set -u
N="$1"; shift
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
cd "<repo>/spectral_route_2026-09/scripts" || exit 1
export PYTHONIOENCODING=utf-8
echo "controls run $N start $(date +%H:%M:%S)"
TST_DRY=1 "$PY" tst_controls.py --run "$N" > /dev/null 2>&1
echo "controls run $N exit $? at $(date +%H:%M:%S)"
echo "run $N start $(date +%H:%M:%S) with: $*"
env TST_DRY=1 TST_SYNTH=1 "$@" "$PY" tst_run.py --run "$N" > /dev/null 2>&1
echo "run $N exit $? at $(date +%H:%M:%S)"
