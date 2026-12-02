"""r0_make_copies.py -- proton-decay audit, 29 Oct 2026.

Copies the record's three scripts into working/record_copies/ and changes ONLY their import paths, so that they run
under the system python 3.11 without scripts/_deps (whose wheels are built for 3.12):
  - pt_engine.py: the line that puts scripts/_deps on sys.path is commented out (numpy/scipy then come from the system);
  - so10_unification_check.py: SCRIPTS points at record_copies/ (where the adapted pt_engine sits);
  - light_extras_check.py: SO10 and SCRIPTS point at record_copies/.
Every replacement is asserted to occur exactly once, and the sha256 of each original and each copy is printed, with a
unified diff, so the reader can see that nothing else changed.
"""
import difflib
import hashlib
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
SR = HERE.parents[2]                      # spectral_route_2026-09
OUT = HERE / "record_copies"
OUT.mkdir(exist_ok=True)

JOBS = [
    (SR / "scripts" / "pt_engine.py",
     [("sys.path.insert(0, str(HERE / '_deps'))",
       "pass  # AUDIT COPY: scripts/_deps not put on sys.path (python 3.11 uses the system numpy/scipy)")]),
    (SR / "studies/fourteen_directions_2026-10/so10_unification_check.py",
     [('SCRIPTS = HERE.parents[1] / "scripts"',
       'SCRIPTS = HERE  # AUDIT COPY: the adapted pt_engine.py sits next to this copy')]),
    (SR / "studies/soldering_2026-10/light_extras_check.py",
     [('SO10 = HERE.parent / "fourteen_directions_2026-10" / "so10_unification_check.py"',
       'SO10 = HERE / "so10_unification_check.py"  # AUDIT COPY'),
      ('SCRIPTS = HERE.parents[1] / "scripts"',
       'SCRIPTS = HERE  # AUDIT COPY')]),
]

for src, reps in JOBS:
    text = src.read_text(encoding="utf-8")
    new = text
    for old, rep in reps:
        assert new.count(old) == 1, (src.name, old, new.count(old))
        new = new.replace(old, rep)
    dst = OUT / src.name
    dst.write_text(new, encoding="utf-8", newline="\n")
    print(f"{src.name}: original sha256 {hashlib.sha256(src.read_bytes()).hexdigest()}")
    print(f"{' ' * len(src.name)}  copy     sha256 {hashlib.sha256(dst.read_bytes()).hexdigest()}")
    for line in difflib.unified_diff(text.splitlines(), new.splitlines(), lineterm="", n=0,
                                     fromfile="original", tofile="copy"):
        print("    " + line)
