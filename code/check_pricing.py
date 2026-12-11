#!/usr/bin/env python3
"""Exact small-data check of the rounded subset-order midpoint price oracle.

No floating point and no optimizer. Compares subset DP to an independently
enumerated proxy, checks actual canonical columns and a small rational
finite-column certificate. This is not a general ellipsoid implementation.
"""
from functools import lru_cache
from fractions import Fraction as Q
from itertools import permutations


@lru_cache(None)
def log_iv(x):
    """Rational interval enclosing natural log of x >= 1."""
    assert x >= 1
    e = x.numerator.bit_length()-x.denominator.bit_length()
    if x < 2**e:
        e -= 1
    z=x/2**e
    assert 1<=z<2
    def series(v):
        y=(v-1)/(v+1)
        s=sum((2*y**(2*j+1)/Q(2*j+1) for j in range(14)), Q(0))
        return s,s+2*y**29/(29*(1-y*y))
    mesh=2**40
    zlo=Q((z*mesh).__floor__(),mesh)
    zhi=Q((z*mesh).__ceil__(),mesh)
    lo=series(zlo)[0]
    hi=series(zhi)[1]
    l2,h2=series(Q(2))
    low,high=lo+e*l2,hi+e*h2
    assert high-low < Q(1,10**8)
    return low,high


def phi(logs,a,b):
    f=sum(logs)
    m=max(logs,default=Q(0))
    s=sum(max(x,y) for x,y in zip((Q(0),)+tuple(logs),tuple(logs)+(Q(0),)))
    assert s>=m+f
    return min(a,b)*s+max(b-a,0)*f+max(a-b,0)*m


def layout(n, alpha, beta):
    F=(1<<n)-1
    nodes=tuple(range(F+1))
    arc={s:tuple((s|(1<<i),i) for i in range(n) if not s&(1<<i)) for s in nodes}
    a={0:Q(0)}; b={F:Q(0)}
    for s in nodes:
        for t,i in arc[s]:
            val=a[s]+alpha[s,i]
            a[t]=min(a.get(t,val),val)
    for s in nodes[-2::-1]:
        b[s]=min(beta[s,i]+b[t] for t,i in arc[s])
    cstar=min(a[s]+b[s] for s in nodes)
    part={s:a[s]+b[s]-cstar for s in nodes}
    af={(s,i):a[s]+alpha[s,i]-a[t] for s in nodes for t,i in arc[s]}
    bf={(s,i):beta[s,i]+b[t]-b[s] for s in nodes for t,i in arc[s]}
    assert min(tuple(af.values())+tuple(bf.values())+tuple(part.values()))>=0
    cap=max(part.values()) + n*(max(af.values())+max(bf.values()))+1
    U=4*n*(cap.__ceil__().bit_length()+n+1)
    return F,nodes,arc,af,bf,part,cstar,U


def make_round(n,U):
    step=Q(1,20*n); R=4*(U+2); rate=1+step
    @lru_cache(None)
    def round_up(s):
        assert s>=0
        if s<=R:
            return ((s/step).__ceil__())*step
        # Search rational exponents without converting large prices to float.
        lo,hi=0,1
        while R*rate**hi<s:
            lo,hi=hi,2*hi
        while lo+1<hi:
            mid=(lo+hi)//2
            if R*rate**mid<s:
                lo=mid
            else:
                hi=mid
        v=R*rate**hi
        assert s<=v<rate*s
        return v
    return round_up


def dp(n,alpha,beta,a,b):
    F,nodes,arc,af,bf,part,cstar,U=layout(n,alpha,beta)
    round_up=make_round(n,U)
    pre={s:set() for s in nodes}; pre[0].add(Q(0))
    suf={s:set() for s in nodes}; suf[F].add(Q(0))
    for s in nodes:
        for t,i in arc[s]:
            pre[t].update(round_up(x+af[s,i]) for x in pre[s])
    for s in nodes[-2::-1]:
        for t,i in arc[s]:
            suf[s].update(round_up(y+bf[s,i]) for y in suf[t])

    floors={floor for s in nodes for x in pre[s] for y in suf[s]
            if (floor:=(part[s]+x+y).__floor__())<=U+2}
    best=None
    for d in sorted(floors):
        layers={s:{} for s in nodes}
        for y in suf[0]:
            q=part[0]+y
            if q>=d:
                layers[0][Q(0),y,q<d+1,Q(0)]=(Q(0),())
        def cost(s,x,y):
            q=part[s]+x+y
            if q<d:
                return None
            log=log_iv(1+q-d)[1] if s not in (0,F) else Q(0)
            return q,log
        for s in nodes:
            for (x,y,hit,mx),(old,hist) in layers[s].items():
                _,ell=cost(s,x,y)
                for t,i in arc[s]:
                    xx=round_up(x+af[s,i])
                    for yy in suf[t]:
                        if y!=round_up(yy+bf[s,i]):
                            continue
                        row=cost(t,xx,yy)
                        if row is None:
                            continue
                        q,new=row
                        val=old+max(b-a,0)*new+min(a,b)*max(ell,new)
                        state=xx,yy,hit or q<d+1,max(mx,new)
                        key=(val,hist+(i,))
                        prior=layers[t].get(state)
                        if prior is None or key<prior:
                            layers[t][state]=key
        for (_x,_y,hit,mx),(v,hist) in layers[F].items():
            if hit:
                candidate=(cstar+d+v+max(a-b,0)*mx,hist)
                if best is None or candidate<best:
                    best=candidate
    assert best is not None
    return best[1],cstar


def raw_prices(order, alpha, beta):
    arcs=[]
    s=0
    for i in order:
        arcs.append((s,i))
        s|=1<<i
    return tuple(sum((alpha[e] for e in arcs[:k]),Q(0))
                 +sum((beta[e] for e in arcs[k:]),Q(0))
                 for k in range(len(order)+1))


def compare(n,alpha,beta,a,b):
    order,global_best=dp(n,alpha,beta,a,b)
    lower=[]; exact_min=None
    for witness in permutations(range(n)):
        costs=raw_prices(witness,alpha,beta)
        c=min(costs)
        exact_min=c if exact_min is None else min(exact_min,c)
        iv=[log_iv(1+t-c) for t in costs[1:-1]]
        lower.append(c+phi(tuple(lo for lo,_ in iv),a,b))
    assert global_best==exact_min
    c=raw_prices(order,alpha,beta)
    m=min(c)
    proxy_upper=m+phi(tuple(log_iv(1+t-m)[1] for t in c[1:-1]),a,b)
    assert proxy_upper-min(lower)<=8*n+2
    allocation=[Q(0)]+[1/(n*(1+x-m)) for x in c[1:-1]]+[Q(0)]
    allocation[c.index(m)]+=1-sum(allocation)
    assert sum(allocation)==1 and min(allocation[1:-1])>0
    actual=sum(t*v for t,v in zip(allocation,c))
    actual+=phi(tuple(log_iv(1/t)[1] for t in allocation[1:-1]),a,b)
    assert actual-proxy_upper<=4*n+2
    return order


def prices(n,size):
    # Strictly increasing complements; dual coefficients create both
    # huge and near-cancelling differences on the same subset lattice.
    alpha={}; beta={}
    for mask in range(1<<n):
        for i in range(n):
            if mask&(1<<i):
                continue
            d=Q(i-2)+sum(Q(1+(j+i)%3) for j in range(n) if mask&(1<<j))
            alpha[mask,i]=-(size*(i+1)+Q(1,16))*d
            beta[mask,i]=-(size*(i+1)+Q((i+1)*(i%2),16))*d if i!=n-1 else -size*d
    return alpha,beta


def finite_column_fixture():
    # Two states, each with two admissible columns. Weights all 1/2 give
    # exact cancellation of the two payoff rows and budget excess zero.
    # For any feasible column mixture, average of both budget coordinates
    # is at least 2, so target (2,2) cannot improve its maximum excess.
    rows=((-1,1),(2,-2),(1,-1),(-2,2))
    resource=((3,1),(1,3),(3,1),(1,3))
    state_mix=(Q(1,2),)*4
    uncond=tuple(w/2 for w in state_mix)
    assert all(sum(state_mix[k:k+2])==1 for k in (0,2))
    assert tuple(sum(w*z for w,z in zip(uncond,col)) for col in zip(*rows))==(0,0)
    assert tuple(sum(w*z for w,z in zip(uncond,col)) for col in zip(*resource))==(2,2)
    assert all(sum(row)==4 for row in resource)
    print("finite-column LP fixture: rational feasible witness, dual supporting price (1/2,1/2)")


def main():
    for n,bits in ((3,0),(4,20),(4,128)):
        alpha,beta=prices(n,2**bits)
        checked=tuple(compare(n,alpha,beta,a,b)
                      for a,b in ((Q(1),Q(0)),(Q(0),Q(1)),(Q(1,3),Q(1,6)),(Q(0),Q(0))))
        assert all(tuple(sorted(o))==tuple(range(n)) for o in checked)
        print(f"n={n}, dual scale 2^{bits}: checked four price vectors including zero")
    finite_column_fixture()


if __name__=="__main__":
    main()
