#!/usr/bin/env bash
# Test M-J v4 dry-run driver (idempotent; the jobs run under nohup, so a stopped driver can be restarted):
#   $1 = run number, $2 = pass|fail (MSJ_FORCE_PATH), $3 = 'reuse' to read the map curves of an earlier run (the latest
#   records) instead of running stage 1.  Sigma removed; MSJ_GRID=18.50.  Only the jobs the plan lists are launched.
R=$1
FP=$2
REUSE=$3
cd "<repo>/spectral_route_2026-09/scripts" || exit 1
export PYTHONIOENCODING=utf-8 MSJ_DRY=1 MSJ_NO_SIGMA=1 MSJ_GRID=18.50 MSJ_FORCE_PATH=$FP
unset MSJ_THETA0_SIGMA MSJ_FORCE_1B MSIG_DRY MSIG_NO_SIGMA MSIG_GRID
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
D=../notes/test_mj_2026-10-01/dry
log() { echo "$(date '+%H:%M:%S') $*"; }
launched() { [ -f "$D/msj_$1_run${R}_output.txt" ]; }
launch() { nohup "$PY" msj_run.py "$@" --run $R > /dev/null 2>&1 & }
finished() { grep -qE "^done in|ABORT|Traceback" "$D/msj_$1_run${R}_output.txt" 2>/dev/null; }
waitfor() { for j in "$@"; do until finished "$j"; do sleep 15; done; log "finished $j: $(grep -E '^done in|ABORT|Traceback' $D/msj_${j}_run${R}_output.txt | head -1)"; done; }
MAPK="Z1 Z2 Z3 Z4 Z5 Z6 F1 F2 F3 F4 F5 F6"
if [ "$REUSE" = "reuse" ]; then
  log "run $R, path forced to $FP: stage 1 read from the latest map records (no map curve launched)"
else
  log "run $R, path forced to $FP: stage 1 (12 map cells)"
  for k in $MAPK; do if launched curve_$k; then log "curve $k already launched"; else launch curve $k; fi; done
  sleep 5
  for k in $MAPK; do waitfor curve_$k; done
fi
"$PY" msj_run.py plan --run $R > /dev/null 2>&1
P1=$(ls -t $D/msj_plan*_run${R}.json | head -1)
log "plan: $P1"
read -r PATHX BSTAR K2 CP <<< "$("$PY" -c "
import json,sys,ast,re
s=json.load(open(sys.argv[1]))['state']
miss=[]
for j in s['next_jobs']:
    m=re.match(r\"stage 2: curves (\[.*?\])\", j)
    if m: miss=ast.literal_eval(m.group(1))
cc=[k for k,ok in (s.get('census_complete') or {}).items() if not ok]
print(s['path'], s['bstar'], ','.join(miss) or '-', ','.join(sorted(cc)) or '-')" "$P1")"
[ "$K2" = "-" ] && K2=""
[ "$CP" = "-" ] && CP=""
log "path $PATHX, B* $BSTAR, stage-2 curves to run: ${K2:-none}, census at: ${CP:-none}"
for k in ${K2//,/ }; do if launched curve_$k; then log "curve $k already launched"; else launch curve $k; fi; done
if [ -n "$CP" ]; then for c in ${CP//,/ }; do for p in p1 p2 p3; do if launched census_${c}_$p; then log "census $c $p already launched"; else launch census $c $p; fi; done; done; fi
sleep 10
for k in ${K2//,/ }; do waitfor curve_$k; done
if [ -n "$CP" ]; then for c in ${CP//,/ }; do for p in p1 p2 p3; do waitfor census_${c}_$p; done; done; fi
"$PY" msj_run.py plan --run $R > /dev/null 2>&1
if launched collect; then log "collect already run"; else "$PY" msj_run.py collect --run $R > /dev/null 2>&1; fi
log "collect: $(grep -E 'VERDICT|ABORT|Traceback' $D/msj_collect_run${R}_output.txt | head -2)"
log "DRIVER DONE"
