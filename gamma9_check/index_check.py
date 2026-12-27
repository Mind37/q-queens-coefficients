# Random test of the minor bounds in the lemma on c_{k,2} and c_{k,3} (paper, Section 7): 60000 direction-labelled trees.
import random
from math import gcd
from itertools import combinations
from fractions import Fraction as F
D=[(1,0),(0,1),(1,1),(1,-1)]
forms=[(1,0),(0,1),(1,1),(1,-1)]
random.seed(1); mx={}
for trial in range(60000):
    k=random.randint(3,10); dirs=[None]+[random.choice(D) for _ in range(k-1)]
    path=[{}]
    for v in range(1,k):
        p=dict(path[random.randrange(v)]); p[v]=1; path.append(p)
    def diff(a,b,l):
        r=[0]*k
        for e in path[a]: r[e]+=l[0]*dirs[e][0]+l[1]*dirs[e][1]
        for e in path[b]: r[e]-=l[0]*dirs[e][0]+l[1]*dirs[e][1]
        return r
    ax=random.choice(D[:2])
    a,b=random.sample(range(k),2); c,d=random.sample(range(k),2)
    rows={'s1r2':(diff(a,b,random.choice(forms)),diff(c,d,ax))}
    if k>=3:
        a,b,c=random.sample(range(k),3); rows['s0r3']=(diff(a,b,ax),diff(a,c,ax))
    for n,(r,s) in rows.items():
        m=[abs(r[i]*s[j]-r[j]*s[i]) for i,j in combinations(range(1,k),2)]
        mx.setdefault(n,set()).update(m)
print(mx)
assert mx['s1r2'] <= {0, 1, 2} and mx['s0r3'] <= {0, 1}
