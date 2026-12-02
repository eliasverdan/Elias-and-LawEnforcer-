#!/usr/bin/env bash
# Test M-J dry-run driver with the census queue (protocol v5, sec. 6): stage 1 (twelve map curves), plan, then stage 2
# and (FAIL path) the census of every map cell as ONE queue on at most MAXP processes -- the stage-2 curves first, then
# the 36 census parts in the plan's census_queue order (the closest cells first) -- each job given the scheduling hint
# (qos_set.py) at launch; then plan and collect.  Idempotent: a job whose log exists is not relaunched.
#   $1 = run number, $2 = pass|fail (MSJ_FORCE_PATH), $3 = 'reuse' to read the latest map records instead of stage 1.
#   Sigma removed; MSJ_GRID=$GRID (default 16.50,18.50); MAXP (default 12).
R=$1
FP=$2
REUSE=$3
MAXP=${MAXP:-12}
cd "<repo>/spectral_route_2026-09/scripts" || exit 1
export PYTHONIOENCODING=utf-8 MSJ_DRY=1 MSJ_NO_SIGMA=1 MSJ_GRID=${GRID:-16.50,18.50} MSJ_FORCE_PATH=$FP
unset MSJ_THETA0_SIGMA MSJ_FORCE_1B MSIG_DRY MSIG_NO_SIGMA MSIG_GRID
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
D=../notes/test_mj_2026-10-01/dry
log() { echo "$(date '+%H:%M:%S') $*"; }
logname() { if [ "$1" = "curve" ]; then echo "curve_$2"; else echo "census_$2_$3"; fi; }
launched() { [ -f "$D/msj_$1_run${R}_output.txt" ]; }
finished() { grep -qE "^done in|ABORT|Traceback|NOT DUE" "$D/msj_$1_run${R}_output.txt" 2>/dev/null; }
launch() {
  nohup "$PY" msj_run.py "$@" --run $R > /dev/null 2>&1 &
  local mp=$!
  sleep 1
  local wp=$(cat /proc/$mp/winpid 2>/dev/null)
  if [ -n "$wp" ]; then log "launched $* (pid $wp): $("$PY" qos_set.py $wp 2>&1 | tr '\n' ' ')"; else log "launched $* (no winpid)"; fi
}
MAPK="Z1 Z2 Z3 Z4 Z5 Z6 F1 F2 F3 F4 F5 F6"
if [ "$REUSE" = "reuse" ]; then
  log "run $R, path forced to $FP: stage 1 read from the latest map records"
else
  log "run $R, path forced to $FP: stage 1 (12 map cells)"
  for k in $MAPK; do if launched curve_$k; then log "curve $k already launched"; else launch curve $k; fi; done
  for k in $MAPK; do until finished curve_$k; do sleep 15; done; log "finished curve_$k: $(grep -E '^done in|ABORT|Traceback' $D/msj_curve_${k}_run${R}_output.txt | head -1)"; done
fi
"$PY" msj_run.py plan --run $R > /dev/null 2>&1
P1=$(ls -t $D/msj_plan*_run${R}.json | head -1)
log "plan: $P1"
mapfile -t JOBS < <("$PY" -c "
import json,sys,ast,re
s=json.load(open(sys.argv[1]))['state']
miss=[]
for j in s['next_jobs']:
    m=re.match(r\"stage 2: curves (\[.*?\])\", j)
    if m: miss=ast.literal_eval(m.group(1))
for k in miss: print('curve', k)
cc=s.get('census_complete') or {}
for cell, part in (s.get('census_queue') or []):
    if not cc.get(cell): print('census', cell, part)
" "$P1" | tr -d '\r')
log "path and B*: $("$PY" -c "import json,sys; s=json.load(open(sys.argv[1]))['state']; print(s['path'], s['bstar'], s.get('census_cells'))" "$P1" | tr -d '\r')"
log "the queue (${#JOBS[@]} jobs, at most $MAXP at once): ${JOBS[*]}"
RUNNING=()
for job in "${JOBS[@]}"; do
  set -- $job
  nm=$(logname "$@")
  if launched "$nm"; then log "$nm already launched"; RUNNING+=("$nm"); continue; fi
  while true; do
    still=()
    for r in "${RUNNING[@]}"; do if finished "$r"; then log "finished $r: $(grep -E '^done in|ABORT|Traceback|NOT DUE' $D/msj_${r}_run${R}_output.txt | head -1)"; else still+=("$r"); fi; done
    RUNNING=("${still[@]}")
    [ ${#RUNNING[@]} -lt $MAXP ] && break
    sleep 15
  done
  launch "$@"
  RUNNING+=("$nm")
done
while [ ${#RUNNING[@]} -gt 0 ]; do
  still=()
  for r in "${RUNNING[@]}"; do if finished "$r"; then log "finished $r: $(grep -E '^done in|ABORT|Traceback|NOT DUE' $D/msj_${r}_run${R}_output.txt | head -1)"; else still+=("$r"); fi; done
  RUNNING=("${still[@]}")
  [ ${#RUNNING[@]} -gt 0 ] && sleep 15
done
"$PY" msj_run.py plan --run $R > /dev/null 2>&1
if launched collect; then log "collect already run"; else "$PY" msj_run.py collect --run $R > /dev/null 2>&1; fi
log "collect: $(grep -E 'VERDICT|ABORT|Traceback' $D/msj_collect_run${R}_output.txt | head -2)"
log "DRIVER DONE"
