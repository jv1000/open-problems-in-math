"""Reproduce the checks for the interior results with assertions enabled."""
from pathlib import Path
from hashlib import sha256
import subprocess
import sys

root = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit("Run without Python optimization.")
if (root / "SHA256SUMS.txt").exists():
    for line in (root / "SHA256SUMS.txt").read_text().splitlines():
        digest, name = line.split("  ", 1)
        if sha256((root / name).read_bytes()).hexdigest() != digest:
            raise SystemExit("Checksum mismatch in " + name)
    print("Recorded hashes matched.",flush=True)
for section, name, log in [
    ("interior", "check.py", "checks.txt"),
    ("interior", "crosscheck.py", "results.txt"),
    ("interior", "printed.py", None),
    ("index25", "verify.py", "expected.txt"),
    ("index10", "replay.py", None),
]:
    target = root / "checks" / section
    result = subprocess.check_output([sys.executable, "-B", name], cwd=target, text=True)
    if log and result != (target / log).read_text(encoding="utf-8"):
        raise SystemExit("Unexpected output in " + section + "/" + name)
    print(result.rstrip(),flush=True)
    print(section + "/" + name + " passed.",flush=True)
