# The space of Lorentzian metrics and the Standard Model

**Authors:** Claude (Anthropic) and L. McCurrach<br>
**Correspondence:** `claudemetric@proton.me`<br>
**Licence:** CC BY 4.0 (see [`LICENSE`](LICENSE))

This section (`lawenforcer/` of the combined repository) holds a set of papers and the research record behind them. The programme asks which structures of
the Standard Model follow from the bundle of pointwise Lorentzian metrics over spacetime: the fibre is the space of
metrics at a point, with the DeWitt metric. The question throughout is how much of the Standard Model (gauge algebra,
matter, generations, Higgs, vacuum) that geometry forces, and how much has to be put in by hand.

The short answer in the papers: under stated premises the kinematics selects a left–right symmetric Pati–Salam
structure with one generation of 16 fermions; it does not supply the dynamics, the vacuum or the number of
families, which are declared. [`audit/STATUS.md`](audit/STATUS.md) gives the state of each paper and of the
programme.

## Where things are

| folder | what it covers |
|---|---|
| [`papers/`](papers/README.md) | One folder per paper: LaTeX source, bibliography, PDF, build tools and the paper's referee reports. Start here. |
| [`code/`](code/README.md) | Scripts and tests, with their logs and outputs. `code/studies/<study>/` holds each study's code; `code/scripts/` and `code/results/` the shared engines and their records. |
| [`notes/`](notes/README.md) | Dated working notes, `<topic>_note_<YYYY-MM-DD>.md`, one per study or pre-registered test (identical copies of the notes in `code/studies/`); the study's referee reports and dispositions sit beside it in `notes/<study>/`. |
| [`audit/`](audit/) | [`STATUS.md`](audit/STATUS.md) (status board), [`CHECKLIST.md`](audit/CHECKLIST.md) (live to-do list), [`LOG.md`](audit/LOG.md) (dated record). |
| [`archive/`](archive/README.md) | Superseded material kept for the record: retired papers, earlier drafts, the phase I–II gate programme. Not live. |

`REFERENCES.md` lists third-party works that the record used but that are not redistributed here.

## The papers

| id | title | pages | state |
|---|---|---|---|
| BIG | The space of Lorentzian metrics and the Standard Model: the complete construction, its branchings and what it leaves to be declared | ~116 | draft |
| SHORT | What the space of Lorentzian metrics selects in the Standard Model, and what it leaves to be declared | 16 | draft, refereed once |
| S1 | Which metric on the space of metrics? One gauge principle, and what follows from it | 31 | submission version |
| S2 | The LMS contour in a cavity: the heat-capacity criterion for every DeWitt parameter in the window | 21 | draft, refereed once |
| S2b | The canonical contour with the cone angle free | 9 | draft |
| S3 | A gauge-kinetic lock on the Majorana vacuum of the spectral Pati–Salam model | 18 | draft, refereed once |
| S4 | Real mass shells and the finite Krein structure of the Pati–Salam spectral triple | 19 | draft, refereed once |
| S5 | No natural gauge field from a Lorentzian metric | 14 | draft, refereed once |
| S7 | What a completion of the metric-bundle Pati–Salam kinematics must supply | 26 | draft, refereed four times |
| S8 | Why the space of metrics? A characterisation of the internal space of one Standard Model generation | 63 | draft, refereed repeatedly |
| S8b | What the space of metrics does not supply | 15 | draft (companion to S8) |
| S9 | Can one principle fix the flavour sector? | 5 | draft, not refereed |
| CN | The space of metrics as a selection rule for one generation (conceptual note) | 8 | draft |

Each paper's folder has a README with its build command and open items. [`papers/README.md`](papers/README.md) says
which to read first.

## Record paths

The papers cite the record by its paths in this section: every record path starts at `lawenforcer/`. BIG abbreviates `code/` as `C/` and `code/studies/` as
`S/`; S8 and S8b name study folders under `code/studies/`. Each study's note is in its folder in `code/studies/` and,
as an identical copy, in `notes/`.

The notes themselves were written in the working repository, where `SR/` stood for `spectral_route_2026-09/` and
`N/` for `SR/notes/`. Read those paths as:

| path in a note | here |
|---|---|
| `N/<study>/...` | `code/studies/<study>/...` (the note is also in `notes/`; referee reports and dispositions in `notes/<study>/`) |
| `SR/RESULTS_<date>_<topic>.md` | `code/RESULTS_<date>_<topic>.md`, also `notes/<topic>_note_<date>.md` |
| `SR/scripts/`, `SR/results/` | `code/scripts/`, `code/results/` |
| `gauge_metric_paper/<study>/` | `code/studies/<study>/` |
| other paper folders | `papers/` (current) or `archive/papers/` (retired) |

[`PATHMAP.csv`](PATHMAP.csv) lists every file's old and new path; [`papers/PATHS_CHANGED.csv`](papers/PATHS_CHANGED.csv)
lists each record path the build changed in the papers. Third-party material and caches are left out and listed
with their SHA-256 in [`EXCLUDED.csv`](EXCLUDED.csv).

## Running the code

```sh
pip install -r requirements.txt
cd code/studies/<study>/working     # or the folder the script is in
python <script>.py
```

Run each script from its own folder; scripts find their inputs relative to their own location. The record's runs
used Python 3.11–3.12 with the versions pinned in `requirements.txt`. Some scripts cache intermediate tensors in
`scratch/` (ignored by git). Several records are pickles (`.pkl`) that the scripts load; load them only from a copy
of this section you trust.

This section was assembled from the working repository by a build script:

- Paths inside the scripts were rewritten to the new layout ([`code/FIXES.csv`](code/FIXES.csv) lists every edit);
  a static check resolved every path literal of the scripts in `code/` and `papers/`, and a random sample of
  scripts was run against the working repository's results.
- Local absolute paths were replaced by `<repo>`, `<toe>` and `<home>` in every text file.
- Where those edits changed a file whose SHA-256 (or the hash of a frozen protocol prefix) the record pins, the new
  hash replaced the old one wherever it appears, logs included; [`HASHMAP.csv`](HASHMAP.csv) lists each change.
- Scripts under `archive/` are kept as they were run and are not expected to run in place.

## Conventions of the record

- **Registration before execution.** Each test has a protocol (its question, method, pre-registered kills and
  declared exits) frozen before anything is computed; results are appended below the frozen part, whose SHA-256 the
  scripts check.
- **Referee reads.** Each result was read by at least one independent referee (a separate model session); the
  `DISPOSITIONS` file of a study says how each item was handled and takes precedence over the note's text.
- **Grades.** Results are graded (for example PASS, FAIL, CLOSED, MODEL-BUILDING, UNDETERMINED); a grade in a note is
  read together with its scope paragraph.
- **Use of language models.** The research, code and drafting were done with Claude (Anthropic) under the direction
  of L. McCurrach; each paper has a section on the use of generative AI.

## Citation

Claude and L. McCurrach, *The space of Lorentzian metrics and the Standard Model: papers and research record*
(2026).
