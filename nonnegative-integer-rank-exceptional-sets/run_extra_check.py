"""Build and compare the additional check of all 51 sporadic exclusions."""
from pathlib import Path
import hashlib, shutil, subprocess, tempfile, sys
folder = Path(__file__).resolve().parent
checks = folder / "checks"
manifest = folder / "SHA256SUMS.txt"
if manifest.is_file():
    for line in manifest.read_text(encoding="utf-8").splitlines():
        expected, filename = line.split("  ", 1)
        if hashlib.sha256((folder / filename).read_bytes()).hexdigest() != expected:
            raise SystemExit("Checksum mismatch in " + filename)
compiler = shutil.which("g++") or shutil.which("clang++")
if compiler is None:
    raise SystemExit("This optional check requires g++ or clang++ with C++17.")
with tempfile.TemporaryDirectory() as tmp:
    binary = str(Path(tmp) / ("audit.exe" if sys.platform == "win32" else "audit"))
    subprocess.run([compiler, "-O2", "-std=c++17", "small_side29.cpp", "-o", binary],
                   cwd=checks, check=True)
    output = subprocess.check_output([binary], cwd=checks, text=True)
    if output != (checks / "small_side29.txt").read_text():
        raise SystemExit("Unexpected output for small_side29")
    print(output, end="")
    print("small_side29 matched.")
