"""
CSIDH isogeny computations.

This module implements Vélu's formulas for computing isogenies between Montgomery curves, which is the core operation in CSIDH key exchange.

The Vélu formulas follow the simplified version from:
[Costello, Hisil 2017]: "A simple and compact algorithm for SIDH with arbitrary degree isogenies"
"""

import math
from montgomery_elliptic_curves import MontgomeryCurve
from csidh_primes import li_primes

def modular_inverse(a,p):
    """Return a⁻¹ mod p."""
    return(pow(a,-1,p))

def velu_isogeny(A,p,l,twist):
    """
    Compute an l-isogeny using Vélu's formulas.
    
    Given a Montgomery curve E: y² = x³ + A*x² + x over F_p and a kernel of order l, returns the A' coefficient of the target curve.
    
    If twist == 0, then the isogeny is associated to the kernel of order l in E_A(F_p) (forward direction on graph).
    If twist == 1, then the isogeny is associated to the kernel of order l in E_A(F_{p^2} \ F_p) (backward direction on graph).
    """
    d = (l-1)//2
    x_values = MontgomeryCurve(A,p).kernel_x_values(l,twist)
    XX = pow(math.prod((x_values[i].X) % p for i in range(d)),2,p)
    ZZ = pow(math.prod((x_values[i].Z) % p for i in range(d)),2,p)

    T = [(x.X * x.Z) % p for x in x_values]
    XZ = math.prod(t for t in T) % p
    #Prefix products
    pre = [1]
    for i in range(d):
        pre.append((pre[-1] * T[i]) % p)
    # pre has d+1 elements: pre[0]=1, pre[1]=T[0], ..., pre[d]=product of all T
    
    #Suffix products
    suf = [1] * (d + 1)
    for i in range(d-1, -1, -1):
        suf[i] = (suf[i+1] * T[i]) % p
    
    #P_j for each j
    P = []
    for j in range(d):
        P_j = (pre[j] * suf[j+1]) % p
        P.append(P_j)

    A_prime_num = (XX*(A*XZ + (6*sum((pow(x_values[i].Z,2,p) - pow(x_values[i].X,2,p)) * P[i] for i in range(d)))%p )) % p 
    A_prime_den = (XZ * ZZ) % p
    A_prime = (A_prime_num * modular_inverse(A_prime_den,p)) % p
    return A_prime 


def velu_isogeny_repeated(A,p,l,k):
    """
    Starting from E_A / F_p, apply k isogenies of degree l.
    
    Positive k: apply forward isogenies (using points on y^2 = x^3 + A^2 x^2 + x)
    Negative k: apply backward isogenies (using points on -y^2 = x^3 + A^2 x^2 + x)
    Zero: return A
    """
    steps = abs(k)
    if k == 0:
        return A
    if k > 0:
        A_new = A
        for _ in range(steps):
            A_new = velu_isogeny(A_new,p,l,0)    
            if p < 10000:
                print(f"    Next Alice goes to A = {A_new}")
        return A_new
    if k < 0:
        A_new = A
        for _ in range(steps):
            A_new = velu_isogeny(A_new,p,l,1)    
            if p < 10000:
                print(f"    Next Alice goes to A = {A_new}")
        return A_new     

def isogeny_walk(p,T):
    """
    Complete CSIDH isogeny walk.
    
    Starting from the supersingular curve y² = x³ + x (A=0), apply isogenies according to the list T. 
    For each i in range T, apply T[i] isogenies of degree l_i.
    """
    li_primes_list = sorted(list(li_primes(p)))
    n = len(li_primes_list)
    T = [int(T[i]) for i in range(n)]
    A_new = 0
    if p < 10000:
            print("Alice starts at A = 0.")
    for i in range(n):
        if p < 10000:
            print(f"  l_i = {li_primes_list[i]}")
        A_new = velu_isogeny_repeated(A_new,p,li_primes_list[i],T[i])
    return A_new