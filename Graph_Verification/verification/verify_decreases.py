"""Independent legal decreases from stress states, plus threshold probe simulation.
Starts at arbitrary valid heights, not claimed reachable from zero. Python 3.10+.
"""
import json,random,runpy,itertools
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from math import ceil
assert __debug__
env=runpy.run_path(str(Path(__file__).with_name('verify_graph.py')))
graph,distances,partition,bound,solve=[env[x] for x in ['graph','distances','partition','bound','exact_min_search']]
rng=random.Random(534161)
out=Counter()
theta=F(1); eta=theta/64; q=1+eta; grid=theta/4096
p=[F(1,64)]; b=p.copy()
while p[-1]<1000:
    p.append(q*p[-1]+F(1,64))
    b.append(grid*ceil((q*b[-1]+F(1,64))/grid))
    assert p[-1]<=b[-1]<=q*p[-1]
for trial in range(180):
    n=rng.randrange(6,41)
    mode=trial%4
    if mode==0:edges=[(x,x+1) for x in range(n-1)]
    if mode==1:edges=[(0,x) for x in range(1,n)]
    if mode==2:edges=[(x,y) for x in range(n//2) for y in range(n//2,n)]
    if mode==3:edges=[e for e in itertools.combinations(range(n),2) if rng.random()<.13]
    g=graph(n,edges); D=distances(g)
    key=list(range(n));rng.shuffle(key)
    start=next(j for j,x in enumerate(p) if x>10*n)
    h=[start+rng.randrange(7) for v in g]
    C,S,A=partition(D,h,key)
    for v,P in enumerate(C):
        s=len(P);E,I=bound(g,P);z=h[v]
        assert 4*s+2*len(E)<=q*sum(b[z:z+4])
        for a in (1,4):
            lim=s if a==1 else 4*s-2*len(I)
            assert lim<=(1-2*eta)*sum(b[z-a:z])
            new=h.copy();new[v]-=a
            C1,T,B=partition(D,new,key)
            local=solve(g,C,S,A,v,new,key)
            assert local=={x:(T[x],B[x]) for x in P}
            assert all((S[x],A[x])==(T[x],B[x]) for x in range(n) if x not in P)
            loss=sum(S)-sum(T)
            assert loss<=lim and sum(p[z-a:z])-loss>=eta/64
            out['D'+str(a)+'_active' if P else 'D'+str(a)+'_empty']+=1
            out['changed_owner_vertices']+=sum(x!=y for x,y in zip(A,B))
            out['tie_owner_changes']+=sum(S[x]==T[x] and A[x]!=B[x] for x in P)
# Build the whole two-cell graph, use only its boundary for the oracle.
p=3;T=8*p+8
cols=list(range(p));rows=list(range(p,p*2));probe=list(range(p*2,p*3))
private,rstar,hub,other=range(p*3,p*3+4)
pad=list(range(p*3+4,p*3+4+T));n=11*p+12
assert max(pad)==n-1
base=list(zip(rows,probe))+[(private,rstar),(hub,other)]
base+=[(a,b) for a in [hub,other] for b in cols+probe+pad+[private]]
base+=[(other,r) for r in rows+[rstar]]
for M in range(1<<(p*p)):
    E=[(c,r) for i,r in enumerate(rows) for c in cols if M>>(p*i+c)&1]
    g=graph(n,base+E)
    for vec in range(1<<p):
        C={hub}|{c for c in cols if vec>>c&1}
        def diff():
            return len(bound(g,C)[0])-len(C)
        assert diff()>0
        for t,x in enumerate(pad):
            C.add(x)
            if diff()<=0:break
        assert t>=1 and diff() in [0,-1]
        C.remove(pad[t]);C.add(private)
        if diff()>0:C.remove(private)
        else:C.remove(pad[t-1])
        assert diff()==2
        out['calibrations']+=1
        for i,r in enumerate(rows):
            C.add(probe[i])
            assert (diff()<=0)==any((c,r) in E and vec>>c&1 for c in cols)
            C.remove(probe[i])
            out['product_bits']+=1
print(json.dumps(out,indent=2,sort_keys=True))
