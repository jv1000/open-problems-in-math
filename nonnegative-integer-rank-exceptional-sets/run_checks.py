"""Reproduce the finite checks. Run with normal Python assertions."""
import hashlib
from pathlib import Path
import subprocess,sys,shutil,tempfile
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit('Enable assertions.')
if (root/'SHA256SUMS.txt').exists():
    for line in (root/'SHA256SUMS.txt').read_text().splitlines():
        digest,name=line.split('  ',1)
        if hashlib.sha256((root/name).read_bytes()).hexdigest()!=digest:raise SystemExit('Checksum mismatch in '+name)
    print('Recorded hashes matched.',flush=True)
checks=root/'checks'
def run(command,log):
    result=subprocess.check_output(command,cwd=checks,text=True)
    if result!=(checks/(log+'.txt')).read_text():raise SystemExit('Unexpected output for '+log)
    print(log+' matched.',flush=True)
for name in ['prime29','complete29','boundary29','split_lattice','graphs','order4','verify32','order32','test_witnesses','zero_family','divisor32','census','ternary','early']:
    run([sys.executable,'-B',name+'.py'],'results' if name=='test_witnesses' else name)
cc=shutil.which("g++") or shutil.which("clang++")
if cc:
    with tempfile.TemporaryDirectory() as tmp:
        binary=str(Path(tmp)/('check.exe' if sys.platform=='win32' else 'check'))
        subprocess.run([cc,'-std=c++17','-O2','alternate439.cpp','-o',binary],cwd=checks,check=True)
        run([binary],'alternate439')
else:print('Optional second implementation alternate439.cpp skipped. A C++17 compiler is needed.')
