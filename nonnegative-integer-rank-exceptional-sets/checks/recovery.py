"""Independent exact checks for Paper 2, Appendix B.
Run with Python 3.10+ and no third-party packages. Keep assertions enabled.
"""
from itertools import product, combinations
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O to retain the checks.")


def transpose(M):
    return tuple(zip(*M))


def mul(A, B):
    cols = transpose(B)
    assert len(A[0]) == len(B)
    return tuple(tuple(sum(x*y for x, y in zip(row, col)) for col in cols) for row in A)


def adjugate(M):
    (a, b, c), (d, e, f), (g, h, i) = M
    return ((e*i-f*h, c*h-b*i, b*f-c*e),
            (f*g-d*i, a*i-c*g, c*d-a*f),
            (d*h-e*g, b*g-a*h, a*e-b*d))


def count(sign):
    points = ((1, 0), (0, 1), (-1, -1), (-2*sign, 0), (-sign, 2*sign), (3*sign, -2*sign))
    X = tuple(tuple(30+x*u+y*v for u, v in points) for x, y in points)
    assert mul(transpose(points), points) == ((16, -7), (-7, 10))
    assert X[0][3] == 30-2*sign
    assert all(sum(row) == 180 for row in X)
    # The first three rows form a basis. Three times the barycentric coefficients:
    L = tuple((1+2*x-y, 1-x+2*y, 1-x-y) for x, y in points)
    assert mul(L, X[:3]) == tuple(tuple(3*x for x in row) for row in X)
    block = tuple(row[:3] for row in X[:3])
    assert mul(block, adjugate(block))[0][0] == 270
    candidates = [(i,j,9-i-j) for i in range(10) for j in range(10-i)]
    assert len(candidates) == 55
    accepted = []
    classes = set()
    for M in product(candidates, repeat=3):
        adj = adjugate(M)
        det = sum(M[0][i]*adj[i][0] for i in range(3))
        if not det:
            continue
        # A = LM/3 is forced since X has rank 3, and so must B.
        # Early exit on nonintegral or negative A entries.
        if any(z < 0 or z % 3 for a,b,c in L[3:] for j in range(3)
               for z in [a*M[0][j]+b*M[1][j]+c*M[2][j]]):
            continue
        A = tuple(tuple(x//3 for x in row) for row in mul(L, M))
        num = mul(adj, X[:3])
        if any(x % det or x*det < 0 for row in num for x in row):
            continue
        B = tuple(tuple(x//det for x in row) for row in num)
        assert all(sum(row)==9 and min(row)>=0 for row in A)
        assert all(sum(row)==20 and min(row)>=0 for row in B)
        assert mul(A,B) == X
        accepted.append((A,B))
        # A message corresponds to one encoder column and the matching decoder row.
        classes.add(tuple(sorted(zip(transpose(A),B))))
    print("X" + ("+" if sign==1 else "-"), len(accepted), "labeled,", len(classes), "up to renaming")
    assert (len(accepted),len(classes)) == ((6,1) if sign==1 else (0,0))
    if sign < 0:
        # Tripling the decoder draw space suffices while the encoder stays unchanged.
        A = tuple((3+x,3+y,3-x-y) for x,y in points)
        B = transpose(tuple((10+2*x-y,10+2*y-x,10-x-y) for x,y in points))
        assert all(sum(row)==9 and min(row)>=0 for row in A)
        assert all(sum(row)==60 and min(row)>=0 for row in B)
        assert mul(A,B) == tuple(tuple(3*x for x in row) for row in X)
        print("Three messages for X-/180 with draw sizes 9,60 confirmed.")


def recovery():
    from itertools import product
    def law(X):
        labs=((0,),(1,),(2,3))
        def num(word):
            v=tuple(int(i in word[0]) for i in range(4))
            for b in word[1:]:
                v=tuple(sum(v[k]*X[k][i] for k in range(4)) if i in b else 0 for i in range(4))
            return sum(v)
        return [num(w) for n in range(1,5) for w in product(labs,repeat=n)]
    for eq,r in [(True,2),(True,8),(False,8)]:
        v1=(4,4) if eq else (5,3)
        v2=(4,4) if eq else (3,5)
        paths=[]; traces=[]
        for s in range(1,r):
            X=((r-1,1,v1[0],v2[0]),(1,r-1,v1[1],v2[1]),
               (*v1,r-s,s),(*v2,s,r-s))
            assert X==transpose(X) and all(min(row)>0 and sum(row)==8+r for row in X)
            paths.append(tuple(law(X)))
            tr=sum(X[i][i] for i in range(4))
            traces.append(tr)
            assert (2*(r-1)+2*r-tr)==2*s
            rel=sum(X[0][i]*X[i][j]*X[j][0] for i in (2,3) for j in (2,3))
            assert r*(v1[0]**2+v2[0]**2)-rel==s*(v1[0]-v2[0])**2
        assert len(set(paths))==(1 if eq else r-1) and len(set(traces))==r-1
        if not eq: assert len(set(x[:39] for x in paths))==1
        print("Equal visible columns:",eq,"r:",r,"word laws to length 4:",len(set(paths)),"traces:",len(set(traces)))


def indices():
    for m in range(1,51):
        P=((1,0),(0,1),(-1,-1))
        R=((-2,0),(-1,2),(3,-2))
        for sign,expected in ((1,3),(-1,1)):
            Y=[((3*j+1)*x,(3*j+1)*y) for j in range(m) for x,y in P]+[(sign*x,sign*y) for x,y in R]
            D=[(x-1,y) for x,y in Y]
            assert gcd(*(abs(x*v-y*u) for (x,y),(u,v) in combinations(D,2)))==expected
            if sign==1: assert all((x+y)%3==1 for x,y in Y)
    print("Difference indices 3 and 1 for m=1,...,50.")


if __name__=="__main__":
    recovery()
    indices()
    count(1)
    count(-1)
