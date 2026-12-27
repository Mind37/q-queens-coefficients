"""Leading coefficients c_{k,0} = [n^(k+1)] C_k(n) for queens, k <= K, exactly, without enumerating flats.

Only trees of same-line blocks have the maximal dimension k + 1 (paper, Lemma 4), and a block of b pieces has
Moebius factor (-1)^(b-1) (b-1)!. Summing over trees gives, with t marking pieces and 1/(1 + I) the sum over the
blocks (or none) in one direction through a piece,

    I_d(line) = integral over the line of  t * prod_{e != d} 1/(1 + I_e),
    k c_{k,0} / k! = [t^k] integral_0^1 R/(1 + R) dy.

R(y) is I for rows and columns, D(u) for the diagonals at offset u (even in u). The t^o coefficients are piecewise
polynomials of degree <= o with breakpoints in 2^(-e) Z (paper, Lemma 6; exponents() below), so interpolating
them on a grid of 1/M is exact when 2^e | M. Arithmetic is modulo three primes, then rational reconstruction.

Usage: python3 c9_leading.py [K] [M]     defaults 9 8, about 20 s on three cores. Compares k <= 8 with the
eight-queens engine and exits with status 1 on a mismatch.
"""
import sys
from fractions import Fraction as F
from math import factorial
K=int(sys.argv[1]) if len(sys.argv)>1 else 9
M=int(sys.argv[2]) if len(sys.argv)>2 else 8
N=K+3   # nodes per cell; degrees < N; dyadic grid 1/M
PR=[2**61-1,2**89-1,2**107-1]
def run(p):
    fm=lambda q:q.numerator*pow(q.denominator,-1,p)%p
    inv=[0]+[pow(i,-1,p) for i in range(1,2*N+2)]
    # Lagrange on nodes 0..N-1 of local coord s*(N-1)
    w=[]
    for i in range(N):
        d=1
        for j in range(N):
            if j!=i:d=d*(i-j)%p
        w.append(pow(d,-1,p))
    def basis(s):
        s%=p; out=[]
        for i in range(N):
            v=w[i]
            for j in range(N):
                if j!=i:v=v*(s-j)%p
            out.append(v)
        return out
    # exact integration weights on nodes 0..N-1 of [0,1]
    import functools
    q=[]
    for i in range(N):
        c=[1]
        for j in range(N):
            if j!=i:
                c=[( (c[a-1] if a else 0)-(j*c[a] if a<len(c) else 0))%p for a in range(len(c)+1)]
        q.append(w[i]*sum(cc*pow(N-1,a,p)*inv[a+1] for a,cc in enumerate(c))%p)
    # f[order][cell][node]
    R=[[[0]*N for _ in range(M)] for _ in range(K+1)]; D=[[[0]*N for _ in range(M)] for _ in range(K+1)]
    @functools.lru_cache(None)
    def loc(x,c): return basis(fm((x*M-c)*(N-1)))
    def ev(f,x,mid,o):   # series up to order o at x, cell chosen by midpoint of piece
        c=int(mid*M); b=loc(x,c)
        return [0]+[sum(u*v for u,v in zip(b,f[j][c]))%p for j in range(1,o+1)]
    def invs(a):         # 1/(1+a)
        r=[1]
        for n in range(1,len(a)): r.append(-sum(a[j]*r[n-j] for j in range(1,n+1))%p)
        return r
    def coef(a,b,c,o):
        ab=[sum(a[i]*b[n-i] for i in range(n+1))%p for n in range(o+1)]
        return sum(ab[i]*c[o-i] for i in range(o+1))%p
    G=[F(i,M) for i in range(M+1)]; GG=sorted({s*g for g in G for s in(1,-1)})
    def integ(br,lo,hi,fs,o):
        br=sorted({b for b in br if lo<b<hi}|{lo,hi}); tot=0
        for a,b in zip(br,br[1:]):
            m=(a+b)/2; mids=[abs(g(m)) for g,_ in fs]; s=0
            for i in range(N):
                x=a+(b-a)*F(i,N-1)
                vs=[invs(ev(f,abs(g(x)),mm,o)) for (g,f),mm in zip(fs,mids)]
                s+=q[i]*coef(*vs,o)
            tot+=s*fm(b-a)
        return tot%p
    for o in range(1,K+1):
        nR=[[0]*N for _ in range(M)]; nD=[[0]*N for _ in range(M)]
        for c in range(M):
            for i in range(N):
                y=(c+F(i,N-1))/M
                if c<M//2 or M==1:
                    nR[c][i]=integ(G+[y+g for g in GG]+[1-y+g for g in GG],F(0),F(1),
                      [(lambda x:x,R),(lambda x:x-y,D),(lambda x:x+y-1,D)],o-1)
                    if M>1:nR[M-1-c][N-1-i]=nR[c][i]
                if y<1:
                    nD[c][i]=integ(G+[y+g for g in G]+[(y+1+g)/2 for g in GG],y,F(1),
                      [(lambda x:x,R),(lambda x:x-y,R),(lambda x:2*x-y-1,D)],o-1)
        R[o]=nR; D[o]=nD
    res=[]
    for k in range(1,K+1):
        s=0
        for c in range(M):
            for i in range(N):
                a=[0]+[R[j][c][i] for j in range(1,k+1)]
                s+=q[i]*(-invs(a)[k])
        res.append(s*fm(F(1,M))*fm(F(factorial(k),k))%p)
    return res
def recon(rs):
    m=1;x=0
    for p,r in zip(PR,rs): x+=m*((r-x)*pow(m,-1,p)%p); m*=p
    a,b,u,v=m,x%m,0,1
    while b*b*2>m: qq=a//b; a,b,u,v=b,a-qq*b,v,u-qq*v
    return F(b,v)


def exponents(K):
    """Breakpoints of the t^o coefficients of R and D lie in 2^(-eR[o]) Z and 2^(-eD[o]) Z."""
    eR, eD = {1: 0}, {1: 0}
    for o in range(2, K + 1):
        eR[o] = max(eR[o - 1], eD[o - 1], eD[o - 2] + 1 if o >= 3 else 0)
        eD[o] = max(eR[o - 1], eD[o - 1])
    return eR, eD


if __name__ == '__main__':
    import os
    from multiprocessing import Pool
    eR, eD = exponents(K)
    e = max(eR[K], eD[K])
    assert M % 2 ** e == 0, f'grid 1/{M} too coarse: need 2^{e} | M'
    print(f'K = {K}, grid 1/{M} (proved sufficient: 2^{e} | M)')
    with Pool(3) as P:
        A = P.map(run, PR)
    vals = [recon([a[k] for a in A]) for k in range(K)]
    os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    sys.path.insert(0, '.')
    from gamma_from_connected import top_coeff
    ok = True
    for k, v in enumerate(vals, 1):
        note = ''
        if 2 <= k <= 8:
            same = top_coeff(k) == v
            ok &= same
            note = '  = engine' if same else f'  MISMATCH: engine {top_coeff(k)}'
        print(f'c_{{{k},0}} = {v}{note}', flush=True)
    sys.exit(0 if ok else 1)
