# Context packs

A context pack is a curated, ordered reading list for one line of work. Use one
to bring a fresh session, or another agent, up to speed without rediscovering
which of the corpus's thousands of files matter.

| pack | use it to |
|---|---|
| [`current_state`](current_state.md) | get up to speed on the whole programme in about fifteen files |
| [`spectral_route`](spectral_route.md) | continue the active research (phase III–IV) |
| [`reading_a_paper`](reading_a_paper.md) | work with the integrated Reading A manuscript (split on 22 Oct; the split documents retired as posting targets 13 Nov in favour of S3, S4 and BIG; see `submission`) |
| [`submission`](submission.md) | prepare the 13 Nov paper set for posting: BIG and SHORT, the gauge-metric paper (S1) and the standalones S2–S5 |
| [`phase2_construction`](phase2_construction.md) | work with the 7–10 Sep construction passes; includes a pass-by-pass index |
| [`gate_programme`](gate_programme.md) | work with phase I: canon, frontier gates, ledgers, tooling |
| [`monolith`](monolith.md) | edit or rebuild the 495-page monolith |

```sh
python scripts/tools/context_pack.py                         # list the packs
python scripts/tools/context_pack.py NAME                    # files in reading order, with sizes
python scripts/tools/context_pack.py NAME --cat OUT.md       # concatenate the text files into one file
python scripts/tools/context_pack.py NAME --bundle DIR       # copy the files, keeping repo paths
python scripts/tools/context_pack.py --check                 # every entry in every pack resolves
```

`--cat` inlines text files up to 400 KB (`--max-kb` changes the limit) and
lists everything else at the end, so the 2 MB monolith appears by name only.

**Format.** A list item whose first token is a backticked repo-relative path
is an entry. Globs (`*`) and directories (a trailing `/`) are allowed, and
vendored package trees are always skipped. Everything else is commentary. Keep
each pack short and ordered: read first, then as needed. When a line of work
moves on, update its pack in the same change.
