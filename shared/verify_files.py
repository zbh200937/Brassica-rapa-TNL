"""Verify the input files against the packaged SHA-256 manifest."""

import hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[1]
records = (root / "SHA256SUMS").read_text().splitlines()
for line in records:
    expected, name = line.split("  ", 1)
    path = root / name
    if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise SystemExit(f"Checksum failed for {name}")
print(f"Verified {len(records)} files.")
