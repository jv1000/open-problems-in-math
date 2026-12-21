"""Rerun each check in a temporary directory and validate the printed data."""
import re,shutil,sys,subprocess,tempfile,hashlib
from pathlib import Path
if not __debug__:
    raise RuntimeError("Run without -O.")
from ten import data,verify,transpose,bases,dot
root=Path(__file__).resolve().parent
def run(cmd):
    return subprocess.check_output(cmd,text=True,cwd=root)
def ref(f):
    return (root/f).read_text(encoding='utf-8')
def confirm(label,actual,expected):
    if actual!=expected:raise ValueError('Discrepancy in '+label)
    print(label,'matched')
if (root/'SHA256SUMS.txt').exists():
    for line in ref('SHA256SUMS.txt').splitlines():
        digest,name=line.split('  ',1)
        assert hashlib.sha256((root/name).read_bytes()).hexdigest()==digest,name
    print('Archive manifest matched')
for f,g in [('verify.py','verification.txt'),('ten.py','ten-results.txt')]:
    confirm(f,run([sys.executable,'-B',f]),ref(g))
compiler=shutil.which('c++') or shutil.which('g++') or shutil.which('clang++')
if not compiler:raise RuntimeError('A C++17 compiler is required.')
with tempfile.TemporaryDirectory() as tmp:
    exe=str(Path(tmp)/'initial.exe')
    subprocess.run([compiler,'-std=c++17','-O2','initial.cpp','-o',exe],check=True,cwd=root)
    confirm('initial.cpp',run([exe]),ref('initial.txt'))
lines=ref('initial.txt').splitlines()
assert len(lines)==107
negative=[]
for n,line in enumerate(lines,7):
    k,result,*numbers=line.split()
    assert int(k)==n
    if result=='no':
        negative.append(n)
        continue
    assert result=='yes'
    h,v,cnt,*ab=map(int,numbers)
    assert len(ab)==24
    A=[ab[i:i+3] for i in range(0,12,3)]
    B=transpose([ab[i:i+3] for i in range(12,24,3)])
    verify(n,A,B)
assert 25 in negative and len(negative)==33 and negative[-1]==113
tex=(root.parents[1]/'src'/'main.tex').read_text(encoding='utf-8')
tex=tex.split(r'\label{thm:minimum}',1)[1].split(r'\end{proof}',1)[0]
def nums(s):
    return list(map(int,re.findall(r'\d+',s)))
listing=tex.split('the following 32 integers,')[1].split(r'\begin{gathered}')[1].split(r'\end{gathered}')[0]
confirm('Printed exceptions',[n for n in negative if n!=25],nums(listing))
rows=[nums(s) for s in tex.splitlines() if re.match(r'^\d+&\d+&\d+&\d+&\(',s)]
import contextlib,io
with contextlib.redirect_stdout(io.StringIO()):
    bank=bases()
printed=[]
for n,v,t,*B0 in data:
    A,B,s,T,V=bank[n]
    printed.append([n,dot(A[0],s),v,dot(t,s),*t,*B0])
confirm('Printed table of 13 products',printed,rows)
print('74 early products checked over the integers')
print('PASS')
