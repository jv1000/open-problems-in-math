"""Independent standard-library checker. Run in checks/. No search or third party packages."""
import csv,json
from math import gcd

def check(ok):
    if not ok: raise AssertionError('invalid certificate')
def tr(A):return [list(x) for x in zip(*A)]
def mm(A,B):
    T=tr(B)
    return [[sum(i*j for i,j in zip(r,c)) for c in T] for r in A]
def load(name):
    with open('matrices/'+name+'.csv') as fi:return [list(map(int,row)) for row in csv.reader(fi)]
def nn(A,r,c):
    check(len(A)==r and all(len(row)==c and all(type(x)==int and x>=0 for x in row) for row in A))
def sm(q):
    while q>0:
        e=q
        for f in (2,3,5):
            while e%f==0:e//=f
        if e==1:return q
        q-=1
    return 0
def run(tag):
    sig,a,old=(-1,13,1782636975) if tag=='negative' else (1,15,2117791475)
    Y=[[int(i==j) for j in range(29)] for i in range(29)]+[[-1]*29,[0]*29,[int(j==a)-int(j==14) for j in range(29)]]
    G=load(tag+'_G')
    W=mm(mm(Y,G),tr(Y))
    for i in (30,31):
        for j in (30,31):W[i][j]+=sig
    check(W==load(tag+'_W') and [[v+old for v in row] for row in W]==load(tag+'_M'))
    if tag=='gram':
        T=load('gram_vectors')
        check(mm(T,tr(T))==W)
    seeds=json.load(open(tag+'_products.json'))
    by={u:[] for u in range(1,30) if gcd(u,30)==1}
    for p,q,kind,A,B in seeds:
        nn(A,32,31);nn(B,31,32)
        check(p>1 and q>=1 and kind in ('P','C'))
        check(mm(A,B)==[[z+p*q for z in y] for y in W])
        check(all(sum(y[:30])==30*q for y in tr(B)))
        check([row[-1] for row in A]==[0]*30+[1,1])
        b=p%30 if kind=='P' else p-1
        check(all(sum(y[:30])+b*y[-1]==p for y in A))
        by[p%30].append((p,q))
    L=0
    for u,v in sorted(by.items()):
        v.sort()
        check(v[0][0]==(31 if u==1 else u) and v[-1][1]==1)
        check(all(x[0]<y[0] and x[1]>y[1] for x,y in zip(v,v[1:])))
        b=max((y[0]-30)*sm(x[1]-1) for x,y in zip(v,v[1:]))
        L=max(b,L)
        print('unit',u,'bound on remaining N',b,'seeds',v)
    check(1+L+min(map(min,W))>0)
    print(tag,len(seeds),'products. Sufficient N =',L+1)
    return L+1
if __name__=='__main__':
    check(run('negative')==6087934)
    check(run('gram')==14645341)
