"""Exact input to the theorem on Phi_6, Phi_7, Phi_8 (paper, Section 7), in Q[x]/(Phi_m).

For q = 2..8: exponents of every Phi_m in D_q; and, for m = 6, 7, 8, the component A_q of gamma_11 at the primitive m-th
roots of unity satisfies A_6 != 0 and (q - 6)! A_q = A_6 for q = 6, 7, 8.
First written during an AI-assisted review of the paper. Same optional arguments as exact_check.py.
"""
from exact_check import divide, phi, conv, trim, folder, comb, factorial
def order(poly,m):
    e=0
    while (a:=divide(poly,phi(m))) is not None:
        poly=a
        e+=1
    return e
def residue(poly,m):
    f=phi(m)
    a=poly+[0]*len(f)
    for j in reversed(range(len(f)-1,len(a))):
        w=a[j]
        for i,c in enumerate(f):a[j-len(f)+1+i]-=c*w
    return a[:len(f)-1]
def shift(x,m,k):
    return residue([comb(i,k)*(-1)**k*c for i,c in enumerate(x)],m)
baseamp={}
for q in range(2,9):
    P,D=[trim(list(map(int,line.split()))) for line in (folder/f'gf_q{q}.txt').read_text().splitlines()[:2]]
    rest=D
    for m in range(1,61):
        e=order(D,m)
        for _ in range(e):rest=divide(rest,phi(m))
        if m<6:continue
        if q<6 or m>8:
            assert e<=max(0,2*q-11)
            continue
        assert e==2*q-10
        A=shift(P,m,0)
        B=[x*factorial(e-1) for x in shift(D,m,e)]
        assert any(A) and any(B)
        if q==6:baseamp[m]=(A,B)
        a,b=baseamp[m]
        assert residue([x*factorial(q-6) for x in conv(A,b)],m)==residue(conv(B,a),m)
        print('q',q,'order',m,'pole',e,'amplitude times (q-6)! agrees')
    assert rest in ([1],[-1])
print('PASS')
