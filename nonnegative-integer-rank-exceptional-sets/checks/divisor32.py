"""Compare full and arbitrary divisors. The proof only needs a single extra product."""
from verify32 import sm
from math import isqrt,gcd
import json
def run(tag,target):
    with open(tag+'_products.json') as fp:
        seeds=[(p,q) for p,q,*_ in json.load(fp)]
    def covers(P,Q):
        return any(P>=p and (P-p)%30==0 and Q>=q for p,q in seeds)
    def any_div(P,Q):
        return any(covers(d,Q*(P//d)) for k in range(1,isqrt(P)+1) if P%k==0 for d in (k,P//k))
    # Every failure with P>1 coprime to 30 is in a gap of the original staircase.
    failures=[]
    for u in range(1,30):
        if gcd(u,30)!=1:continue
        a=sorted((p,q) for p,q in seeds if p%30==u)
        for (p,q),(p1,_) in zip(a,a[1:]):
            b=sm(q-1)
            while (p1-30)*b>=target:
                for P in range(p1-30,p-1,-30):
                    if P*b<target:break
                    assert not covers(P,b)
                    failures.append((P*b,P,b,any_div(P,b)))
                b=sm(b-1)
    print(tag,sorted(failures,reverse=True))
    assert max(k for k,p,q,t in failures if not t)==target
    if tag=='gram':
        assert len(failures)==2 and covers(37,733*540) and sm(539)==512
if __name__=='__main__':
    run('gram',14629140)
    run('negative',6087933)
