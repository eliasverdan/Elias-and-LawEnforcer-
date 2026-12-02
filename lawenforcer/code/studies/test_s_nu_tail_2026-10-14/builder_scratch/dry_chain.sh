#!/bin/bash
# Builder's development chain (Test S-nu-T): the branch dry runs 4-7 of the final code, one after the other.
S="<home>/AppData/Local/Temp/claude/<project>/<session>/scratchpad/dry_pair.sh"
bash "$S" 4 TST_SYNTH_GRID=3 TST_SYNTH_Z=2 TST_SYNTH_EMPTY=1
bash "$S" 5 TST_SYNTH_GRID=3 TST_SYNTH_Z=2 TST_SYNTH_R0_FAIL=1
bash "$S" 6 TST_SYNTH_GRID=3 TST_SYNTH_Z=2 TST_SYNTH_REPRO_FAIL=1
bash "$S" 7 TST_SYNTH_GRID=3 TST_SYNTH_Z=2 TST_SYNTH_JOB_FAIL=8
echo "chain done $(date +%H:%M:%S)"
