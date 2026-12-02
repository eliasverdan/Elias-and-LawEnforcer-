#!/usr/bin/env python3
"""Build the proof-complete three-paper Y14 standalone series archive.

The archive deliberately contains no certificate on which a proof depends.
Each source has an internal hypothesis ledger and theorem-to-input map; the
supplementary scripts in the wider repository remain optional checks.
"""

from __future__ import annotations

import hashlib
from pathlib import Path
import zipfile


HERE = Path(__file__).resolve().parent
OUT = HERE / "y14_standalone_spectral_algebra_series.zip"
TOP = "y14_standalone_spectral_algebra_series"

PAPERS = (
    "y14_cartan_spin_finite_algebra",
    "y14_orbifold_aps_compression",
    "y14_flavour_majorana_activation",
)


def main() -> None:
    names = ["README.md", "STANDALONE_SERIES.md"]
    for stem in PAPERS:
        names.extend((f"{stem}.tex", f"{stem}.pdf"))

    entries = [(HERE / name, name) for name in names]
    entries.append((HERE / "package_src" / "LICENSE", "LICENSE"))
    missing = [str(path) for path, _ in entries if not path.is_file()]
    if missing:
        raise SystemExit("missing publication file(s):\n" + "\n".join(missing))

    with zipfile.ZipFile(OUT, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for path, archive_name in entries:
            archive.write(path, f"{TOP}/{archive_name}")

    digest = hashlib.sha256(OUT.read_bytes()).hexdigest()
    print(f"wrote: {OUT}")
    print(f"files: {len(entries)}")
    print(f"sha256: {digest}")


if __name__ == "__main__":
    main()
