#!/usr/bin/env python3
"""Exact finite arithmetic checks for the conditional Hurwitz manuscript.

Requires SymPy; all operations use Q and cyclotomic quotient fields.
No evaluation of transcendental zeta or L-values is used.
"""
import argparse
from fractions import Fraction
from functools import cache
from itertools import product
from math import gcd,lcm,factorial
from sympy import QQ, CRootOf, Symbol, Poly, bernoulli, cancel, cyclotomic_poly, diff
from sympy.polys.matrices import DomainMatrix

X=Symbol('x')

@cache
def units(n):
    return (1,) if n==1 else tuple(j for j in range(1,n) if gcd(j,n)==1)

def mul(a,b,n):
    return (a*b)%n if n>1 else 1

@cache
def divisors(n):
    return tuple(d for d in range(1,n+1) if n%d==0)

@cache
def characters(n):
    """Characters encoded as exponents of a primitive |G|-th root."""
    U=units(n)
    D=len(U)
    tables=[{1:0}]
    H={1}
    for a in U:
        if a in H:
            continue
        p=a;r=1
        while p not in H:
            p=mul(p,a,n)
            r+=1
        exps=[];newH=set()
        for old in tables:
            for t in range(D):
                if (r*t-old[p])%D:
                    continue
                new={}
                z=1
                for i in range(r):
                    for h in H:
                        new[mul(h,z,n)]=(old[h]+i*t)%D
                    z=mul(z,a,n)
                assert len(new)==r*len(H)
                exps.append(new)
                newH.update(new)
        tables,H=exps,newH
    assert len(tables)==len(U)==len(H)
    assert len({tuple(t[u] for u in U) for t in tables})==len(tables)
    for t in tables:
        assert all((t[a]+t[b]-t[mul(a,b,n)])%D==0 for a,b in product(U,repeat=2))
    return tables

def conductor(t,n):
    return next(d for d in divisors(n)
                if all(t[u]==0 for u in units(n) if (u-1)%d==0))

def subset(t,n,qs,eps):
    D=len(units(n))
    return (2*t[(-1)%n if n>1 else 1] % (2*D)==(0 if eps==1 else D)
            and any(q%conductor(t,n)==0 for q in qs))

def gen_subgroup(n,*gens):
    H={1}
    todo=[1]
    while todo:
        a=todo.pop()
        for b in gens:
            z=mul(a,b,n)
            if z not in H:
                H.add(z);todo.append(z)
    return tuple(sorted(H))

@cache
def field(n):
    if n==1:
        return QQ,QQ.one
    if n==2:
        return QQ,-QQ.one
    K=QQ.algebraic_field(CRootOf(cyclotomic_poly(n,X),0,radicals=False))
    z=K.unit
    assert z**n==K.one and all(z**d!=K.one for d in divisors(n) if d<n)
    return K,z

@cache
def R_parts(k):
    r=1/(X-1)
    for _ in range(k-1):
        r=cancel(X*diff(r,X))
    r=cancel((-1)**(k-1)*r/factorial(k-1))
    a,b=r.as_numer_denom()
    return tuple(Poly(a,X).all_coeffs()),tuple(Poly(b,X).all_coeffs())

def evalp(K,w,cs):
    val=K.zero
    for c in cs:
        val=val*w+K.convert(c)
    return val

@cache
def R(n,k,a):
    K,z=field(n)
    if n==1:
        # Normalized bilateral span element defined by the even zeta
        # formula; for odd k the critical space is zero.
        return K.convert(-bernoulli(k)/factorial(k) if k%2==0 else 0)
    p,q=R_parts(k)
    w=z**(a%n)
    ans=evalp(K,w,p)/evalp(K,w,q)
    return ans

def critical_rank(qs,k,H):
    n=lcm(*qs)
    K,_=field(n)
    labels=tuple((q,a) for q in qs for a in units(q))
    M=[[R(n,k,h*a*(n//q)) if q>1 else K.convert(R(1,k,1))
        for q,a in labels] for h in H]
    return DomainMatrix(M,(len(H),len(labels)),K).rank()

def counts(qs,k,H):
    n=lcm(*qs)
    ts=characters(n);eps=(-1)**k
    C={tuple(t[h] for h in H) for t in ts if subset(t,n,qs,eps)}
    A=[t for t in ts if subset(t,n,qs,-eps)]
    return len(A),len(C)

def apply_tau(f,p,q):
    return {a:f[mul(p,a,q)] for a in units(q)}

def add(f,g,t):
    return {u:x+t*g[u] for u,x in f.items()}

def prime_divisors(n):
    for p in range(2,n+1):
        if n%p==0 and all(p%d for d in range(2,1+int(p**.5))):
            yield p

def euler_inverse_tests(q,N,k):
    U=units(q)
    assert N%q==0
    total=0
    for b in U:
        f={a:Fraction(a==b) for a in U}
        g=f.copy()
        ps=[p for p in prime_divisors(N) if q%p!=0]
        for p in ps:
            a=Fraction(1,p**k)
            cur=g
            u=mul(1,p,q);j=1
            while u!=1:
                u=mul(u,p,q);j+=1
            for i in range(1,j):
                cur=apply_tau(cur,p,q)
                g=add(g,cur,a**i)
            g={z:c/(1-a**j) for z,c in g.items()}
        for p in ps:
            g=add(g,apply_tau(g,p,q),-Fraction(1,p**k))
        assert g==f
        total+=1
    return total

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--wide',action='store_true')
    args=p.parse_args()
    tables=((1,), (2,), (3,), (4,), (5,), (6,), (8,), (9,),
            (3,5), (3,4,6), (4,6,12), (5,10), (3,9,18),
            (3,5,6), (5,6,15), (4,5,10), (4,9,12))
    if args.wide:
        tables+=((5,7), (8,9), (8,10,15), (6,10,15), (3,4,5,6,10,12,15))
    nchecks=nEuler=0
    for qs in tables:
        n=lcm(*qs)
        U=units(n)
        assert all(R(n,k,(-a)%n)==(-1)**k*R(n,k,a)
                   for a in U for k in (2,3,4))
        subgroups={U,(1,),gen_subgroup(n,(-1)%n if n>1 else 1)}
        subgroups.update(gen_subgroup(n,g) for g in U[:3])
        for H,k in product(sorted(subgroups),(2,3,4)):
            noncrit,crit=counts(qs,k,H)
            assert critical_rank(qs,k,H)==crit,(qs,k,H,crit)
            nchecks+=1
        for q in qs:
            nEuler+=euler_inverse_tests(q,n,3)
    for qs,k,h in [((5,),2,(1,)),((5,),2,units(5)),((3,5),2,(1,4,11,14)),
                    ((3,5),2,units(15)),((3,4,6),3,units(12))]:
        n=lcm(*qs)
        h=gen_subgroup(n,*h)
        a,b=counts(qs,k,h)
        print(f"q={qs} k={k} H={h}: opposite={a} critical={b} total={a+b}")
    print(f"PASS: {nchecks} critical character-restriction ranks, "
          f"{nEuler} rational Euler inversion basis tests.")

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Do not use -O")
    main()
