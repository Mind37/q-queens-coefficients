"""Exact proof of gamma_0..gamma_9 for q = 2..8, and so of every c_{k,t}, k <= 8, t <= 10 - k (paper, Section 3).

Integer polynomial division only: P_q/D_q minus the generating function of the tabulated terms has all poles of order
at most max(0, 2q - 9). First written during an AI-assisted review of the paper.
Usage: python3 exact_check.py [gamma_to_9.json] [directory of gf_q*.txt]      Python 3.10+, assertions enabled.
"""
from math import factorial, comb, lcm
from fractions import Fraction as F
from pathlib import Path
from functools import cache
import sys,json
if not __debug__:raise RuntimeError('Run with assertions enabled')
data=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent/'gamma_to_9.json'
folder=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).resolve().parent/'data'/'queens'
theta=json.loads(data.read_text())['theta']
def trim(p):
    while p and not p[-1]:p.pop()
    return p
def divide(p,f):
    # Exact integer polynomial division, constant term first.
    assert abs(f[-1])==1
    a=p.copy()
    q=[0]*(len(p)-len(f)+1)
    nz=[(i,b) for i,b in enumerate(f) if b]
    for j in reversed(range(len(q))):
        t=a[j+len(f)-1]*f[-1]
        if t:
            q[j]=t
            for i,b in nz:a[i+j]-=t*b
    return None if any(a) else trim(q)
@cache
def phi(m):
    p=[-1]+[0]*(m-1)+[1]
    for j in range(1,m):
        if not m%j:p=divide(p,phi(j))
    return p
def conv(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):c[i+j]+=x*y
    return c
def verify():
    for q in range(2,9):
        P,D=[trim(list(map(int,line.split()))) for line in (folder/f'gf_q{q}.txt').read_text().splitlines()[:2]]
        d=2*q+1
        b=max(0,2*q-9)
        A=[[sum(F(row[m])/factorial(q-m) for m in range(q+1)) for row in th[:d]] for th in theta]
        scale=lcm(*(x.denominator for row in A for x in row))
        A=[[int(x*scale) for x in row] for row in A]
        # Numerator V for the scaled proposed top part. Each residue is a polynomial
        # of degree < d, so its dth difference vanishes from index 60*d onwards.
        U=[0]*(60*d+1)
        for j in range(d+1):U[60*j]=(-1)**j*comb(d,j)
        S=[sum(a*n**(2*q-i) for i,a in enumerate(A[n%60])) for n in range(60*d)]
        V=conv(U,S)[:60*d]
        left=conv(U,[scale*x for x in P])
        right=conv(D,V)
        R=trim([x-y for x,y in zip(left+[0]*len(right),right+[0]*len(left))])
        # Cancel every denominator factor above the permitted pole order b.
        rest=D[:]
        checks=0
        for m in range(1,61):
            f=phi(m)
            e=d if 60%m==0 else 0
            while (quot:=divide(rest,f)) is not None:
                rest=quot
                e+=1
            for _ in range(max(0,e-b)):
                checks+=len(f)-1
                R=divide(R,f)
                assert R is not None,(q,m)
        assert rest in ([1],[-1]),(q,rest)
        print(f'q={q} residual pole order <= {b}, required divisor degree {checks}, PASS')

if __name__=="__main__":verify()
