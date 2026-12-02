# Elias-and-LawEnforcer-

**[🔭 Launch the IHC Observatory](https://eliasverdan.github.io/Elias-and-LawEnforcer-/)**: interactive companion to the IHC papers.

Combined working repo for Elias and LawEnforcer. Each of us works in our own section without touching the other's; the shared section is where our work overlaps and comes together.

| Section | Owner | What goes in it |
|---|---|---|
| [`ihc/`](ihc/) | Elias | Inverted Hypersphere Cosmology (IHC): the published papers and the code behind them |
| [`lawenforcer/`](lawenforcer/) | LawEnforcer | LawEnforcer's own projects |
| [`shared/`](shared/) | Both | Overlaps: joint papers, combined code, notes where the two lines of work meet |

## Working rules

1. **Own section, own pace.** Change only your own section. Read the other freely, but don't edit it.
2. **Shared changes are agreed.** Anything in `shared/` is joint: open a branch and a pull request, and merge once the other has seen it.
3. **Bring things in, don't move them.** When work from a personal section feeds the shared one, copy or cite it in `shared/` (say where it came from, with the commit) rather than moving it, so each personal history stays whole.
4. **Log every change** in the section's `audit/LOG.md`, one line, newest first.

## Layout of each section

All three sections use the same layout:

| Folder / file | What it is |
|---|---|
| `README.md` | What the section covers and where things are |
| `papers/` | One folder per paper: source, bibliography, PDFs |
| `code/` | Scripts and tests, with their logs |
| `notes/` | Dated working notes (`topic_note_YYYY-MM-DD.md`) |
| `audit/` | `STATUS.md` (status board), `CHECKLIST.md` (live to-do list), `LOG.md` (dated record) |
| `archive/` | Superseded material, kept for the record |
