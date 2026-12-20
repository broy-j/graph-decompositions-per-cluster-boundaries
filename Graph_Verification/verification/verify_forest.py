"""Protected decreases in Section 8. Exact tests on constructed forest states.
These verify move mechanics, not reachability or the dynamic cut data structure.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import ceil
import json
assert __debug__
theta=F(1,16);eta=theta/64;q=1+eta;unit=65536
# Upward-rounded marginal on the 1/65536 grid. eps=1.
pbar=[1024]
for _ in range(8200):
    pbar.append((1025*pbar[-1]+1023)//1024+1024)
cbar=[0]
for x in pbar:cbar.append(cbar[-1]+x)
@lru_cache(None)
def cost(h):return ((q**(h+1)-q)/eta-h)/theta
def B(h):return F(cbar[h],unit)
def P(h):return B(h+4)-B(h)
def check(parent,h,witnesses,step,scheduled=False):
    n=len(parent);assert parent[0]==-1 and step in [1,4]
    kids=[set() for _ in range(n)]
    value=[h]
    for x,par in enumerate(parent[1:],1):
        assert 0<=par<x
        kids[par].add(x);value.append(value[par]-1)
    assert min(value)>=0
    k=len(witnesses);assert k==len(set(witnesses))
    assert (step==4 or k==0)
    assert (n<=(1-2*eta)*F(pbar[h-1],unit) if step==1 else 4*n-2*k<=(1-2*eta)*P(h-4))
    if scheduled:
        # Root and all star leaves touch the same external hub at height h-1.
        # The second star has the same size and no other crossing edges.
        assert n>(1-2*eta)*F(pbar[h-1],unit)
        assert n>(1-2*eta)*F(pbar[h-2],unit)
        assert 4*n+2<=q*P(h)
        assert all(abs(v-(h-1))<=1 for v in value)
        assert n+1>n and k==n//16+1
    marks=set(witnesses);counts=[int(x in marks) for x in range(n)]
    size=[1]*n
    for x in reversed(range(1,n)):
        size[parent[x]]+=size[x];counts[parent[x]]+=counts[x]
    cut=[];front=[0];prefix=set()
    while front:
        x=front.pop()
        if x and B(value[x])<=step*size[x]-2*counts[x]:
            cut.append(x);kids[parent[x]].remove(x);continue
        prefix.add(x);front.extend(kids[x])
    assert sum(size[x] for x in cut)+len(prefix)==n
    updated=[v-step if x in prefix else v for x,v in enumerate(value)]
    assert min(updated)>=0
    shifted=set();events=skips=0
    for x in witnesses:
        if updated[x]>=value[x]-2:skips+=1;continue
        assert x in prefix and x not in shifted
        # Original outside endpoint has compatible score.
        outside=h-1 if scheduled else max(value[x]-1,0)
        rise=(outside-1)-updated[x]
        assert rise>=2
        if x:kids[parent[x]].remove(x)
        front=[x];events+=1
        while front:
            u=front.pop()
            assert u in prefix and u not in shifted
            shifted.add(u)
            updated[u]+=rise
            front.extend(kids[u])
    assert min(updated)>=0 and all(updated[x]>=value[x]-2 for x in witnesses)
    assert all(updated[x]==updated[y]+1 for x in range(n) for y in kids[x])
    after=(cost(h-step) if 0 not in shifted else 0)+sum(cost(value[x]) for x in cut)
    gain=sum(updated)-sum(value)+cost(h)-after
    assert gain>=eta*(cost(h)-cost(h-step)) and gain>=eta*n*(1 if step==1 else 2)
    return dict(size=n,step=step,protected=len(cut),first_protected_score=max((value[x] for x in cut),default=None),grafts=events,skips=skips,transferred=len(shifted),root_moved=0 in shifted)
out={}
path=[-1]+list(range(8192))
out["figure_5"]=check(path,8192,[],1)
assert out["figure_5"]["first_protected_score"]==122
for i,ids in enumerate([list(range(0,8193,7)),list(reversed(range(0,8193,7))),[8080,8192,6500,2401,4500,3000,55,3]]):
    out["path_D4_"+str(i)]=check(path,8192,ids,4)
for h in (4900,5335,6120):
    n=ceil(F(pbar[h-1],unit))
    for j in range(3):
        ids=list(range(n//16+1))
        if j==1:ids.reverse()
        if j==2:ids=[x+1 for x in ids]
        out["two_stars_"+str(h)+"_"+str(j)]=check([-1]+[0]*(n-1),h,ids,4,True)
print(json.dumps(out,indent=2,sort_keys=True))
