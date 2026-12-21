"""Check the actual TeX displays of Sections 16 and 17 by integer multiplication."""
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Use assertions")
source = (Path(__file__).resolve().parents[2]/'src'/'main.tex').read_text(encoding='utf-8')

def read_rows(string):
    return [[int(x.strip()) for x in row.split('&')] for row in string.split('\\\\')]

def dot(u,v):
    return sum(a*b for a,b in zip(u,v,strict=True))

def check(n,points,A,B,t,v):
    assert list(map(len,A)) == [3]*4 and list(map(len,B)) == [4]*3
    assert min(map(min,A+B)) >= 0
    assert [[dot(a,b) for b in zip(*B)] for a in A] == [
        [n+dot(x,y) for y in points] for x in points]
    assert [dot(t,b) for b in zip(*B)] == [v]*4

sect = source.split(r'\label{thm:oneentry}',1)[1].split(r'\end{proof}',1)[0]
data = re.findall(r'(\d+)\s*&\s*\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}&\s*\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}',sect)
assert [int(row[0]) for row in data] == [32,62]
for q,left,right in data:
    A,B = read_rows(left),read_rows(right)
    check(5*int(q),[(1,0),(0,1),(-2,-2),(2,4)],A,B,[1,1,1],25)
    assert min(map(min,A)) == 0
    A[3] = [d+a-b for a,b,_,d in zip(*A)]
    for row in B:
        row[3] += row[0] - row[1]
    assert min(map(min,A)) >= 0 and [row[3] for row in B] == [-1,13,13]
    pts = [(1,0),(0,1),(-2,-2),(3,3)]
    assert [[dot(a,b) for b in zip(*B)] for a in A] == [
        [5*int(q)+dot(x,y) for y in pts] for x in pts]
print("Section 16 printed products, transformations and one-entry defect passed.")

sect = source.split(r'\label{thm:main}',1)[1].split(r'\end{proof}',1)[0]
data = re.findall(r'(\d+)\s*&\(([\d,]+)\)&\\bvec\{(.*?)\}&\s*\\bvec\{(.*?)\}',sect)
assert [int(row[0]) for row in data] == [31,22,38]
for n,t,left,right in data:
    check(int(n),[(1,0),(0,1),(-1,-3),(2,4)],read_rows(left),read_rows(right),
          list(map(int,t.split(','))),5)
print("Section 17 printed products and direction identities passed.")
