#!/bin/bash
# E3F N5: stop e3f_driver.py after its Phase A, once it has launched P-U's n_RK4 = 4 flow, and start e3f_driver2.py.
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
cd "<repo>/spectral_route_2026-09/notes/vacuum_e2e_3fam_2026-10/working"
until grep -q "path-A bracket" e3f_driver_run2_output.txt && [ -f e3f_engine_n2_run3_output.txt ]; do sleep 10; done
sleep 5
powershell.exe -NoProfile -Command "Get-CimInstance Win32_Process | Where-Object { \$_.CommandLine -match 'e3f_driver.py 2' } | ForEach-Object { Stop-Process -Id \$_.ProcessId -Force }"
BIS=$("$PY" -c "import json; d=json.load(open('e3f_driver_run2.json',encoding='utf-8')); print(';'.join(b['name'] for b in d['bisection']))")
echo "bisection names: $BIS" > handover_driver_log.txt
nohup "$PY" e3f_driver2.py 1 e3f_engine_n2_run3_output.txt "$BIS" > e3f_driver2_run1_output.txt 2>&1 &
echo "driver2 started $(date -Iseconds)" >> handover_driver_log.txt
