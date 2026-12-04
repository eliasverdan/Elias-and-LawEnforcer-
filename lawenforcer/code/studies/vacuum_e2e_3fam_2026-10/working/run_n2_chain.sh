#!/bin/bash
# E3F: the N2 flow chain (E3F F6, Q1i, Q1j, Q3). Runs after the N1 engine stage; one engine process at a time.
PY="<home>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe"
cd "<repo>/spectral_route_2026-09/notes/vacuum_e2e_3fam_2026-10/working"
while ! grep -q '^done' e3f_engine_n1_run1_output.txt; do sleep 30; done
K7="0.99,1.03,1.07,1.11,1.15,1.05,1.09"
"$PY" e3f_engine.py n2 1 P-H 1.07 4 > e3f_engine_n2_run1_output.txt 2>&1
"$PY" e3f_engine.py n2 2 P-H "$K7" 2 > e3f_engine_n2_run2_output.txt 2>&1
"$PY" e3f_engine.py n2 3 P-U 1.07 4 > e3f_engine_n2_run3_output.txt 2>&1
"$PY" e3f_engine.py n2 4 P-U "$K7" 2 > e3f_engine_n2_run4_output.txt 2>&1
"$PY" e3f_engine.py n2 5 "B(0)" "$K7" 2 > e3f_engine_n2_run5_output.txt 2>&1
"$PY" e3f_engine.py n2 6 "T2(0)" "$K7" 2 > e3f_engine_n2_run6_output.txt 2>&1
echo "chain done $(date -Iseconds)" > run_n2_chain_done.txt
