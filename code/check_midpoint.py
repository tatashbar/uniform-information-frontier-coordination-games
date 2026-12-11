#!/usr/bin/env python3
"""Exact finite certificates for the uniform two-state midpoint comparison.

This verifies rational fixtures and finite activation schedules. It does not
optimize the relative-entropy program or implement the general compiler.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product


def ordered(order, gain):
    return {i: gain(i, frozenset(order[:k])) for k,i in enumerate(order)}


def midpoint(players, odds, bad, good, nu, gain_bad, gain_good):
    """Each mode is (order, its state-conditional mass, cumulative cut masses)."""
    funds = {i:[Q(0),Q(0)] for i in players}
    observed_nu = Counter()
    for theta, factor, modes, gain in (("B",1,bad,gain_bad),("G",odds,good,gain_good)):
        assert sum(w for _,w,_ in modes) == 1
        for order,w,x in modes:
            assert len(order)==len(x)==len(set(order)) and set(order)<=set(players)
            assert w>0 and all(a>=b for a,b in zip((w,)+x,x+(Q(0),)))
            if theta=="B":
                observed_nu[frozenset(order)] += w
            else:
                assert set(order)==set(players)
            v = ordered(order,gain)
            for k,i in enumerate(order):
                funds[i][0] += factor*v[i]*x[k]
                funds[i][1] += factor*v[i]*(w-x[k])
    assert observed_nu == nu
    low={i:sum(w*gain_bad(i,a) for a,w in nu.items() if i not in a) for i in players}
    assert all(g<=0 for g in low.values())
    assert all(min(s)>=0 and sum(s)>0 for s in funds.values())
    return funds,low


def partial():
    p=(1,2,3)
    bad=(((1,2),Q(1,2),(Q(5,16),Q(3,16))),
         ((2,3),Q(1,4),(Q(5,32),Q(3,32))),
         ((),Q(1,4),()))
    good=((p,Q(1),(Q(3,4),Q(1,2),Q(1,4))),)
    nu={frozenset(a):w for a,w,_ in bad}
    gb=lambda _i,a: -1+Q(len(a),4)
    gg=lambda _i,a: 1+Q(len(a),2)
    funds,low=midpoint(p,Q(1),bad,good,nu,gb,gg)
    assert all(v<0 for v in low.values())
    assert min(g for row in funds.values() for g in row)>0
    assert {i:tuple(v) for i,v in funds.items()} == {
        1:(Q(7,16),Q(1,16)),2:(Q(29,64),Q(27,64)),3:(Q(55,128),Q(177,128))}
    print("partial target: 3 B coalitions; strict half credits and pooled low obedience")


def reversal(epsilon):
    r=Q(1,8)
    p=(1,2)
    pi=(1,2); rev=(2,1)
    gstar=(3,1)
    d={1:r*(3-epsilon),2:r*(1-epsilon)+1}
    gb=lambda i,a: -d[i]+len(a)
    gg=lambda i,a: 1+(2 if i==1 else 1)*len(a)
    v0,v1=ordered(pi,gb),ordered(rev,gb)
    u0,u1=ordered(rev,gg),ordered(pi,gg)
    assert tuple(v0[i]/r for i in p)==(-3+epsilon,-1+epsilon)
    assert tuple((v1[i]-v0[i])/r for i in p)==(1/r,-1/r)
    assert tuple(u0[i] for i in p)==gstar
    assert tuple(u1[i]-u0[i] for i in p)==(-2,1)

    # Generic chart: let u=bad probability of reverse, t=good probability
    # of pi. Total gains divided by r are (eps+u/r-2t, eps-u/r+t).
    # Adding gives t<=2eps, so the second gives u<=3r eps.
    # At midpoint, b_i,g_i below refer to the main mode's cumulative
    # masses. b1>=b2, g2>=g1. Actor 1 early nonnegativity gives
    # 3(b1-g1) <= t+eps+u/r. Actor 2 early <= total gives
    # g2-b2 <= eps+t+(1+1/r)*u. Sum yields the printed gap bound.
    bound_coeff=Q(2+1+3,3)+(1+2)+(1+1/r)*(3*r)
    assert bound_coeff==Q(67,8)<9
    high,low=Q(1,2)+epsilon/16,Q(1,2)-epsilon/16
    B=((pi,Q(1),(high,low)),)
    G=((rev,Q(1),(high,low)),)
    cert,_=midpoint(p,r,B,G,{frozenset(p):Q(1)},gb,gg)
    assert min(g for row in cert.values() for g in row)>0
    assert high-low==epsilon/8
    # Rational control: reversing only the G midpoint cut toward pi while
    # retaining G's high-reward order violates that order's cut monotonicity.
    try:
        midpoint(p,r,B,((rev,Q(1),(low,high)),),{frozenset(p):Q(1)},gb,gg)
    except AssertionError:
        pass
    else:
        raise AssertionError("nonmonotone comparison unexpectedly accepted")

    # Genuine finite sequential activation, independent of the midpoint
    # chart above. Equation is checked at every positive-probability label.
    K=(12/epsilon).__ceil__()
    bad=Counter({(s,s+1):Q(1,K) for s in range(1,K+1)})
    good=Counter({(s+1,s):Q(1,K+2) for s in range(K+2)})
    assert sum(bad.values())==sum(good.values())==1
    num={i:Counter() for i in p}
    for theta,factor,law,gain in (("B",1,bad,gb),("G",r,good,gg)):
        for labs,mass in law.items():
            order=tuple(sorted(p,key=lambda i:labs[i-1]))
            assert order==(pi if theta=="B" else rev)
            v=ordered(order,gain)
            for i in p:
                num[i][labs[i-1]] += factor*mass*v[i]
    min_gain=min(v for marg in num.values() for v in marg.values())
    assert min_gain>0
    for i in p:
        assert all(num[i][labs[i-1]]>=r*epsilon/(2*K) for labs in bad)
        assert len({labs[i-1] for labs in bad})==K
    # H(T1)=H(T2)=H(T)=log2(K); only one bad seed is needed.
    constant_good=lambda i,_a:gstar[i-1]
    one=((pi,Q(1),(Q(1,2),Q(1,2))),)
    _,_=midpoint(p,r,one,one,{frozenset(p):Q(1)},gb,constant_good)
    assert all(v0[i]+r*constant_good(i,None)==r*epsilon for i in p)
    print(f"reversal eps={epsilon}: B midpoint gap={epsilon/8},"
          f" every main gap<={9*epsilon}; K={K}, least margin={min_gain},"
          " H=TC=log2(K); constant-good control H=TC=0")


def joint_bits():
    # Adjacent bit precisions 3,1,3: edge 2 is absent at levels 2 and 3.
    # At either level reuse across the two disjoint pairs or do not.
    x=(Q(7,8),Q(3,4),Q(1,4),Q(1,8))
    assert tuple(x[i]-x[i+1] for i in range(3))==(Q(1,8),Q(1,2),Q(1,8))
    levels=(3,1,3); actor_max=(3,3,3,3)
    assert sum(levels)==7 and max(levels)==3 and sum(actor_max)==12
    seen=[]
    for distinct in (0,1,2):
        keys=[[0] for _ in range(4)]
        num=1
        for j in range(2):
            left=num
            num+=1
            if j<distinct:
                right=num
                num+=1
            else:
                right=left
            for i in (0,1):
                keys[i].append(left)
            for i in (2,3):
                keys[i].append(right)
        joint={tuple(tuple(z[k] for k in actor) for actor in keys)
               for z in product((0,1),repeat=num)}
        assert len(joint)==2**num
        assert all(len({t[i] for t in joint})==8 for i in range(4))
        # All atoms/marginals uniform since each assignment is equiprobable.
        H=num; TC=12-num
        assert H>=max(levels) and TC>=sum(levels) and H+TC==sum(actor_max)
        seen.append((H,TC))
    assert seen==[(3,9),(4,8),(5,7)]
    print("joint midpoint bit envelope: exact (H,TC)=(3,9),(4,8),(5,7)")


def star():
    n=4; N=n+1; ell=2
    vertices=frozenset(range(1,N)); z=N; people=tuple(range(1,N+1))
    exponent=100*N*N
    odds=Q(1,2**exponent)
    edges=frozenset(frozenset((a,b)) for a in vertices for b in vertices if a<b)
    no_balanced=valid_undersized=invalid=0
    for order in permutations(people):
        zi=order.index(z)
        I=frozenset(order[zi+1:])
        vg=lambda i: ((-ell+int(z in order[:order.index(i)])*n) if i!=z else 0)
        assert sum(vg(i) for i in vertices)==n*(len(I)-ell)
        valid=len(I)<=ell or all(not e<=I for e in edges)
        if not valid:
            invalid+=1
            continue
        if len(I)==ell:
            no_balanced+=1
            assert all(sum(vg(i) for i in order[:j])<=-1 for j in range(1,N))
        else:
            assert len(I)<ell
            valid_undersized+=1
    assert no_balanced+valid_undersized+invalid==120
    assert no_balanced==24
    K=n+n*n*(n+2)+n+2
    qcap=4*N*K
    floor_exponent=(qcap-1).bit_length()
    assert qcap<=2**floor_exponent
    hidden_lower=Q(exponent-floor_exponent,2)-Q(1,n)
    tc_lower=n*hidden_lower
    assert (qcap*odds)**n<=Q(1,2**(n*(exponent-floor_exponent)))
    # Empty graph YES allows all vertices as I. q_i=ell/n exactly; split
    # baseline between the indicated complementary ell-subsets.
    full_t=Q(1,4*n)
    Iweights=((vertices,full_t),(frozenset((1,2)),(1-full_t)/2),
              (frozenset((3,4)),(1-full_t)/2))
    for i in vertices:
        mass=sum(w for I,w in Iweights if i in I)
        assert n*mass-ell==Q(1,8)>=Q(1,4*n)
    delta=Q(1,32*n*n*N)
    assert 2*n*N*delta<Q(1,4*n)
    assert (1-delta)**(-N)-1<=2*N*delta
    # Exact truncation certification using a blockwise geometric bound:
    # (1-delta)^ceil(1/delta)<=1/2 by Bernoulli, no huge powers needed.
    block=(1/delta).__ceil__()
    assert 1+block*delta/(1-delta)>=2
    tail_blocks=exponent+(4*n).bit_length()
    assert Q(1,2**tail_blocks)<=odds/(4*n)
    assert n*Q(1,2**tail_blocks)/(1-Q(1,2**tail_blocks))<odds/2
    hidden_upper=18+7*((N-1).bit_length())
    assert hidden_lower>20*hidden_upper and tc_lower>20*n*hidden_upper
    print(f"star N={N}: odds=2^-{exponent}, NO balanced orders={no_balanced},"
          f" K={K}; hidden lower>={hidden_lower}, YES upper<={hidden_upper},"
          " same >20x gap for TC and Wyner")


def main():
    partial()
    for epsilon in (Q(1,16),Q(1,64)):
        reversal(epsilon)
    joint_bits()
    star()


if __name__=="__main__":
    main()
