"""Section 2. Restricted margins and two alternative splits. Standard library."""
from itertools import combinations, product
from prime29 import Y, det, dot, mm, shift, tr

if not __debug__:
    raise RuntimeError("Enable assertions")

# Fourteen times each barycentric row for the enlarged triangle.
Z = [(-7, -2), (7, -2), (-7, 12)]
weights = [[5-x-y, x+7, y+2] for x,y in Y]
patterns = [[439+dot(z,y) for y in Y] for z in Z]
assert min(map(min,weights)) >= 0 and min(map(min,patterns)) > 0
assert all(sum(r)==14 for r in weights)
assert mm(weights,patterns) == [[14*v for v in r] for r in shift(439)]
print("Nonnegative rational width three at 439 verified.")

def rows():
    for a,b,c in product(range(30),repeat=3):
        if not 0 <= a+b-c <= 29:
            continue
        u,rem = divmod(3*a+25*b+c,29)
        if rem or not 1 <= u <= 27:
            continue
        x = -(a-u)-6*(b-u)
        y = -(a-u)-7*(b-u)
        if (u-439*(-7*x-8*y))%29 == 0:
            yield (a,b,c,a+b-c)

def complete(B,n):
    # Signed Cramer coefficients. Do not discard a row for a negative entry.
    R = [list(row[:3]) for row in B]
    d = det(R)
    A = []
    for target in shift(n):
        row = []
        for k in range(3):
            C = R.copy()
            C[k] = target[:3]
            q,r = divmod(det(C),d)
            assert r == 0
            row.append(q)
        A.append(row)
    assert mm(A,B) == shift(n)
    return A

pool = list(rows())
triples = [B for B in combinations(pool,3)
           if abs(det([r[:3] for r in B])) == 29**2]
assert (len(pool),len(triples)) == (13,57)
fixed = ((8,27,26,9),(9,0,2,7),(12,2,1,13))
assert fixed in triples and list(map(sum,tr(fixed))) == [29]*4
base = [[16,48,-3],[15,10,18],[16,45,-2],[15,13,17]]
for j in range(4):
    n = 439+29*j
    scores = [min(map(min,complete(B,n))) for B in triples]
    feasible = sum(v>=0 for v in scores)
    assert (max(scores),feasible) == (j-3,int(j==3))
    assert complete(fixed,n) == [[v+j for v in row] for row in base]
    print(f"N={n}  integral={len(scores)}  margin={max(scores)}  feasible={feasible}")

for P,Q,A,B in [
    (2,234, [[0,1,1],[1,0,1],[1,1,0],[0,0,2]],
     [[220,236,226,230],[318,221,307,232],[235,234,231,238]]),
    (7,71, [[2,4,1],[3,3,1],[3,4,0],[2,3,2]],
     [[25,78,34,69],[123,63,115,71],[40,76,39,77]])]:
    assert min(map(min,A+B))>=0 and mm(A,B)==shift(P*Q)
    assert abs(det(A[:3]))==P
    assert abs(det([r[:3] for r in B]))==29**2*Q
    assert max(map(max,B))>29
    print(f"Alternative split P={P}, Q={Q} verified at {P*Q}.")
