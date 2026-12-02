# code/

Scripts and tests, with their logs and outputs.

| folder | contents |
|---|---|
| `studies/<study>/` | the code of one study or pre-registered test: scripts, frozen protocols (`PROTOCOL*.txt`, `*_FROZEN.txt`), logs, printed outputs and records (`.json`, `.npz`). The study's note is `notes/<topic>_note_<date>.md`. |
| `scripts/` | shared engines and the scripts of the September–October tests filed at the top level of the spectral route |
| `results/` | printed outputs and records of `scripts/` |
| (top-level files) | other files of the spectral route's top level |

`FIXES.csv` lists every path the build rewrote; `UNRESOLVED.csv` lists the literals it could not fix (all of them in
`archive/`).

Run a script from its own folder after `pip install -r requirements.txt` at the repository root. Frozen protocols
are checked by the SHA-256 of their frozen prefix; where the build changed a protocol (local paths removed), the
pinned hash was updated with it (`HASHMAP.csv` at the root).

One cache is not included because it exceeds GitHub's file-size limit: `studies/gauge_loop_so77_2026-11-05/w1/w1_dense.pkl`
(224 MB). Run `w1_fit.py` in that folder to regenerate it before running the scripts that load it (`w1_rg.py` and
the `gl_mechanisms_2026-11-06/glc` scripts).
