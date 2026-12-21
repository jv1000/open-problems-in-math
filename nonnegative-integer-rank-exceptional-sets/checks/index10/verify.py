"""Check the small finite calculations in the index-five research note.
Run with Python 3.10+ and assertions enabled. No third-party modules.
"""
from itertools import product, permutations
from fractions import Fraction as F
from collections import Counter

if not __debug__:
    raise RuntimeError("Run without -O.")

def dot(a, b):
    return sum(x*y for x,y in zip(a,b))

def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]

def area(a,b,c):
    return det(sub(b,a),sub(c,a))

def spans(V):
    return any(area(*triple) for triple in permutations(V,3))

def canonical(cols):
    return min(tuple(sorted(tuple(c[i] for i in p) for c in cols))
               for p in permutations(range(3)))

A=((1,4),(2,2),(3,0),(0,1))
B=((1,4),(3,1),(0,3),(2,0))
def lift(V):
    return [(5-x-y,x,y) for x,y in V]

def lines():
    # Single out a coefficient of weight one. The two remaining coordinates
    # must lie on a line away from zero. Test every normalized line directly.
    weights=sorted({tuple(sorted(t)) for t in product(range(1,4), repeat=3)
                    if any(dot(t,s)==5 for s in product(range(1,4),repeat=3))})
    assert weights==[(1,1,1),(1,1,2),(1,1,3),(1,2,2)]
    keys={canonical(lift(A)):'A',canonical(lift(B)):'B'}
    assert len(keys)==2
    for t in weights:
        columns=[v for v in product(range(6),repeat=3) if dot(t,v)==5]
        freq=Counter()
        for a,b in product(range(5),repeat=2):
            if a==b==0: continue
            C=[v for v in columns if (a*v[1]+b*v[2])%5==1]
            if len(C)>=4 and spans([v[1:] for v in C]):
                assert len(C)==4
                freq[keys[canonical(C)]]+=1
        print('weight',t,'noncollinear lines with >=4 points',dict(sorted(freq.items())))
        assert freq==(Counter(A=6,B=6) if t==(1,1,1) else Counter())
    for V in [A,B]:
        print('shape',V,'triangle areas (omitted point order)',
              [abs(area(*(v for j,v in enumerate(V) if j!=i))) for i in range(4)])

def affine(V,p):
    # Solve for a rational affine map by its values at vertices 0,1,3.
    a,b,c=V[0],V[1],V[3]
    d,e,f=V[p[0]],V[p[1]],V[p[3]]
    u,v=sub(b,a),sub(c,a)
    D=det(u,v)
    def row(i):
        j,k=e[i]-d[i],f[i]-d[i]
        return F(j*v[1]-k*u[1],D),F(k*u[0]-j*v[0],D)
    T=row(0),row(1)
    z=sub(d,tuple(dot(w,a) for w in T))
    if any(tuple(dot(w,x)+q for w,q in zip(T,z))!=V[p[i]] for i,x in enumerate(V)):
        return None
    assert abs(det(*T))==1
    return T,z

def maps(V):
    rational=0
    offsets=set()
    for p in permutations(range(4)):
        rec=affine(V,p)
        if rec is None: continue
        rational+=1
        T,z=rec
        if any(w.denominator!=1 for row in (*T,z) for w in row): continue
        c,d=zip(*T)
        offset=(int(det(z,d)/det(*T))%5,int(det(c,z)/det(*T))%5)
        print('  image', ''.join(str(i+1) for i in p), 'offset mod 5',offset)
        offsets.add(offset)
    return rational,offsets

def symmetries():
    print('A automorphisms')
    assert maps(A)==(2,{(0,0)})
    print('B automorphisms')
    n,O=maps(B)
    assert (n,O)==(8,{(0,0),(0,3),(2,3),(2,1)})
    assert all(area(a,b,c)%5 for a,b,c in permutations(O,3))
    print('No three offsets collinear modulo 5.')

def sharpness():
    Y=[(1,0),(0,1),(-1,-3),(2,4)]
    assert all(sum(w*y[i] for w,y in zip((1,3,1,0),Y))==0 for i in range(2))
    assert all((sum(y)-1)%5==0 for y in Y) and abs(area(*Y[:3]))==5
    assert min(dot(x,y) for x in Y for y in Y)==-14
    data=[
       (31,(1,1,1),[[6,6,7],[5,6,8],[10,7,0],[1,5,15]],
         [[3,0,2,1],[0,4,3,1],[2,1,0,3]]),
       (22,(1,1,2),[[4,5,8],[6,5,7],[0,2,15],[10,8,0]],
         [[0,1,0,1],[3,2,1,4],[1,1,2,0]]),
       (38,(1,1,1),[[7,8,8],[6,8,9],[13,6,3],[0,10,14]],
         [[1,2,3,0],[4,0,1,3],[0,3,1,2]])]
    for n,t,U,V in data:
        assert min(map(min,U+V))>=0 and min(t)>0
        assert all(dot(t,c)==5 for c in zip(*V))
        assert all(dot(row,col)==n+dot(x,y) for row,x in zip(U,Y)
                   for col,y in zip(zip(*V),Y))
        print('base',n,'residue',n%5,': 16 entries and the common increment 5 verified')
    assert {n%5 for n,t,U,V in data}=={1,2,3}

if __name__=='__main__':
    lines()
    symmetries()
    sharpness()
    print('PASS')
