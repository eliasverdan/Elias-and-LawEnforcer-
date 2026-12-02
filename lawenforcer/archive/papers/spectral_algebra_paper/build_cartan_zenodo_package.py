#!/usr/bin/env python3
"""Build the deterministic Zenodo deposit for the standalone Cartan paper."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import zipfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
PACKAGE_SRC = HERE / "zenodo_cartan_package_src"
TOP = "cartan_finite_algebra_zenodo_v1.0.0"
OUT = HERE / f"{TOP}.zip"
FIXED_TIME = (2026, 8, 2, 0, 0, 0)

CERTIFICATES = (
    ("403_cartan_carrier_one_realization.py", 46),
    ("404_d4_compactness_eliminative.py", 14),
    ("405_all_line_first_order_equalizer.py", 9),
    ("406_scalar_summand_nondegeneracy.py", 5),
    ("407_reality_selection_port.py", 8),
    ("408_cartan_splitting_contractible.py", 5),
)


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def main() -> None:
    sources = {
        "README.md": PACKAGE_SRC / "README.md",
        "CITATION.cff": PACKAGE_SRC / "CITATION.cff",
        ".zenodo.json": PACKAGE_SRC / ".zenodo.json",
        "ZENODO_DESCRIPTION.html": PACKAGE_SRC / "ZENODO_DESCRIPTION.html",
        "requirements.txt": PACKAGE_SRC / "requirements.txt",
        "run_all_certificates.py": PACKAGE_SRC / "run_all_certificates.py",
        "LICENSE": ROOT / "LICENSE",
        "paper/y14_cartan_spin_finite_algebra.pdf":
            HERE / "y14_cartan_spin_finite_algebra.pdf",
        "paper/y14_cartan_spin_finite_algebra.tex":
            HERE / "y14_cartan_spin_finite_algebra.tex",
        "documentation/CARTAN_PAPER_REFEREE_WORKPLAN.md":
            HERE / "CARTAN_PAPER_REFEREE_WORKPLAN.md",
    }
    for name, _ in CERTIFICATES:
        sources[f"certificates/{name}"] = ROOT / "../phase1-2/scripts" / name

    missing = [str(path) for path in sources.values() if not path.is_file()]
    if missing:
        raise SystemExit("Missing deposit file(s):\n" + "\n".join(missing))

    contents = {
        archive_name: path.read_bytes()
        for archive_name, path in sources.items()
    }

    certificate_records = []
    for name, expected in CERTIFICATES:
        data = contents[f"certificates/{name}"]
        certificate_records.append(
            {
                "file": name,
                "expected_checks": expected,
                "sha256": sha256(data),
            }
        )
    certificate_manifest = {
        "paper": "A conditional reconstruction of the Standard Model finite algebra from Lorentzian DeWitt reality",
        "release": "1.0.0",
        "total_expected_checks": 87,
        "certificates": certificate_records,
    }
    contents["certificates_manifest.json"] = (
        json.dumps(certificate_manifest, indent=2, sort_keys=True) + "\n"
    ).encode("utf-8")

    checksum_lines = [
        f"{sha256(data)}  {name}"
        for name, data in sorted(contents.items())
    ]
    contents["SHA256SUMS.txt"] = (
        "\n".join(checksum_lines) + "\n"
    ).encode("utf-8")

    with zipfile.ZipFile(
        OUT, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=9
    ) as archive:
        for name, data in sorted(contents.items()):
            info = zipfile.ZipInfo(f"{TOP}/{name}", FIXED_TIME)
            info.compress_type = zipfile.ZIP_DEFLATED
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data)

    print(f"wrote: {OUT}")
    print(f"files: {len(contents)}")
    print(f"sha256: {sha256(OUT.read_bytes())}")


if __name__ == "__main__":
    main()
