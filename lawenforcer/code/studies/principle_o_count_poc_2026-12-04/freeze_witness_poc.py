"""Freeze witness for PROTOCOL_POC.txt: sha256 of the prefix up to and including the END line (LF)."""
import hashlib
import pathlib
import datetime

here = pathlib.Path(__file__).resolve().parent
data = (here / "PROTOCOL_POC.txt").read_bytes()
marker = b"---- END OF FROZEN PREFIX ----\n"
assert b"\r\n" not in data, "CRLF found"
i = data.index(marker)
prefix = data[: i + len(marker)]
h = hashlib.sha256(prefix).hexdigest()
stamp = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
out = (
    "POC FREEZE WITNESS\n"
    f"file: PROTOCOL_POC.txt\n"
    f"prefix bytes: {len(prefix)} (through the line '---- END OF FROZEN PREFIX ----' and its LF)\n"
    f"sha256: {h}\n"
    f"computed (UTC): {stamp}\n"
    "script: freeze_witness_poc.py\n"
)
with open(here / "POC_FREEZE_WITNESS.txt", "w", newline="\n", encoding="utf-8") as f:
    f.write(out)
print(out)
