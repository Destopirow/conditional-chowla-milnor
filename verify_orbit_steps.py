#!/usr/bin/env python3
"""Exact checks for the ordinary-endpoint orbit reduction, not its inputs."""
from fractions import Fraction
from itertools import product
from math import gcd, lcm, prod
from verify_cyclotomic import (
    characters, conductor, divisors, field, prime_divisors, units,
)

def mobius_squarefree(n):
    ps = tuple(prime_divisors(n))
    return (-1)**len(ps) if prod(ps) == n else 0

def check_gauss(q):
    g = len(units(q))
    n = lcm(q,g)
    K,z = field(n)
    zq = z**(n//q)
    zc = z**(n//g)
    nq = [zq**j for j in range(q)]
    nc = [zc**j for j in range(g)]
    mcount = 0
    for t in characters(q):
        f = conductor(t,q)
        zf = z**(n//f)
        table = {}
        for a in units(q):
            r = a%f
            if r in table:
                assert nc[t[a]] == table[r]
            table[r] = nc[t[a]]

        def psi(a):
            return table.get(a%f,K.zero)

        tau = sum((psi(b)**(-1)*zf**(b%f) for b in units(f)),K.zero)
        assert tau != K.zero
        mob = tuple((d,mobius_squarefree(d),q//(d*f))
                    for d in divisors(q) if gcd(d,f)==1)
        assert all(q%(d*f)==0 for d,_,_ in mob)
        for m in range(q):
            lhs = sum((nc[(-t[a])%g]*nq[(a*m)%q] for a in units(q)),K.zero)
            rhs = tau*sum((mu*r*(psi(d)**(-1))*psi(m//r)
                           for d,mu,r in mob if m%r==0 and mu),K.zero)
            assert lhs == rhs, (q,f,m,t)
            mcount += 1

    for k in (3,5,7,9):
        trivial_fourier = Fraction(1,q**(k-1))*prod(1-p**(k-1) for p in prime_divisors(q))
        assert abs(trivial_fourier) < 1
        reference = g*(Fraction(1,2**(k-1))-1)
        assert abs(reference) >= Fraction(3,2)
        assert trivial_fourier - reference != 0
    return mcount

def checks_winding(q,a,k):
    alpha = Fraction(a,q)-Fraction(1,2)
    w = [prod(((-alpha-j)/Fraction(i-j) for j in range(k) if i!=j),start=Fraction(1))
         for i in range(k)]
    return sum(check_moment(w,alpha,power) for power in range(k))

def check_moment(w,alpha,power):
    assert sum(c*(j+alpha)**power for j,c in enumerate(w))==int(power==0)
    return 1

def main():
    qs=(3,4,5,6,8,9,10,12,15,16,18)
    ng=sum(check_gauss(q) for q in qs)
    nw=sum(checks_winding(q,a,k) for q in qs for a,k in product(units(q),range(2,11)))
    print(f"PASS: {ng} finite Gauss formulas, including imprimitive and conductor 1; "
          f"{4*len(qs)} strict odd trivial-character comparisons; "
          f"{nw} rational winding moments.")

if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Do not use -O")
    main()

