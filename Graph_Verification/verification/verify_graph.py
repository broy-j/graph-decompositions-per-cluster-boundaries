"""Adversarial finite checks of height dynamics and the Saha--Xu--Ye application.
Independent slow reference code. Run using Python >=3.10 with assertions on.
Only the finite instances exercised here are covered.
"""
import itertools, random, json
from math import ceil, log
from fractions import Fraction as F
from collections import Counter
from heapq import heappush, heappop
assert __debug__
rng=random.Random(1202026)
stats=Counter()
def graph(n,edges):
    g=[set() for _ in range(n)]
    for x,y in edges:
        g[x].add(y);g[y].add(x)
    return g
def bfs(g,x,allowed=None):
    d=[10**8]*len(g);d[x]=0;todo=[x]
    for a in todo:
        for b in g[a]:
            if (allowed==None or b in allowed) and d[b]>d[a]+1:
                d[b]=d[a]+1;todo.append(b)
    return d
def distances(g):
    return [bfs(g,v) for v in range(len(g))]
def partition(D,h,key):
    n=len(h);C=[set() for _ in h];s=[];A=[]
    for x in range(n):
        z,v=min((D[x][u]-h[u],key[u]) for u in range(n))
        v=key.index(v)
        C[v].add(x);A.append(v);s.append(-z)
    return C,s,A
def bound(g,C):
    return set().union(*(g[x] for x in C))-C,{x for x in C if g[x]-C}
def verify(g,C,D,h):
    for v,P in enumerate(C):
        if not P:continue
        assert v in P
        d=bfs(g,v,P)
        assert all(d[x]==D[x][v] and d[x]<=h[v] for x in P)
def short(g,D,stress=False):
    n=len(g);h=[0]*n;key=list(range(n));up=down=0
    for _ in range(10000):
        C,S,A=partition(D,h,key)
        verify(g,C,D,h)
        high=[v for v,P in enumerate(C) if P and h[v]>0 and 33**(h[v]-1)>len(P)*32**(h[v]-1)]
        if high:
            v=high[0];step=-1;down+=1
        else:
            bad=[v for v,P in enumerate(C) if P and len(bound(g,P)[0])>len(P)]
            if bad:
                v=bad[0];step=4;up+=1
            else:
                assert down<=4*up and sum(h)==4*up-down
                stats['stress_short' if stress else 'graphs_short']+=1
                return [c for c in C if c]
        z=h[v];h[v]+=step
        t=sum(partition(D,h,key)[1])-sum(S)
        gain=t-32*(F(33,32)**h[v]-F(33,32)**z)
        assert gain>(0 if step<0 else 1)
        stats[('stress_' if stress else 'short_')+('decreases' if step<0 else 'raises')]+=1
    raise AssertionError('short did not finish')
def batched_dist(g,D,cells,src):
    # Direct Boolean row unions on the neighborhood rectangle.
    # Indexing and threshold choices are implemented naively.
    n=len(g);k=len(src);Q=range(len(cells))
    assert set.union(*cells)==set(range(n)) and sum(map(len,cells))==n
    width=[len(c)+len(bound(g,c)[0]) for c in cells]
    assert sum(width)<=2*n
    active={s:{s} for s in src};nxt={s:set() for s in src}
    dd={s:[0 if x==s else 10**8 for x in range(n)] for s in src}
    count=Counter();hops={s:0 for s in src}
    while active:
        cand=[]
        for i in Q:
            a=[s for s in active if active[s]&cells[i]]
            if 4*n*len(a)>len(active)*width[i]:cand.append((i,a))
        i,group=rng.choice(cand)
        t=width[i]
        r=max(1,k*t//n)
        stats['batches']+=1
        for offset in range(0,len(group),r):
            stats['direct_rows' if k*t<n else 'rectangles']+=1
            for s in group[offset:offset+r]:
                count[s,i]+=1
                X=active[s]&cells[i]
                assert X
                for y in set().union(*(g[x] for x in X)):
                    if dd[s][y]>hops[s]+1:
                        nxt[s].add(y);dd[s][y]=hops[s]+1
                active[s]-=X
                if not active[s]:
                    if nxt[s]:
                        active[s],nxt[s]=nxt[s],set();hops[s]+=1
                    else:del active[s]
    for s in src:
        assert dd[s]==D[s]
        for i in Q:
            assert count[s,i]<=1+max(D[x][y] for x in cells[i] for y in cells[i])
    stats['mssp_source_rows']+=k

def exact_min_search(g,C,S,own,v,h,key):
    # Recompute only the former cell, using its old incoming edge seeds.
    V=C[v];heap=[];fixed={}
    for x in V:
        heappush(heap,(-h[x],key[x],x,x))
        for y in g[x]-V:
            heappush(heap,(1-S[y],key[own[y]],own[y],x))
    while heap:
        score,k,u,x=heappop(heap)
        if x in fixed:continue
        fixed[x]=(-score,u)
        for y in g[x]&V:
            if y not in fixed:heappush(heap,(score+1,k,u,y))
    return fixed
def increase_front(g,S,v):
    d={};heap=[(S[v],v)]
    while heap:
        cost,x=heappop(heap)
        if x in d:continue
        d[x]=cost
        for y in g[x]:
            if y not in d:heappush(heap,(cost+1+S[y]-S[x],y))
    return d
def radius_one(g,w,theta):
    n=len(g);D=distances(g);W=sum(w);eta=theta/64;q=1+eta
    p=[F(1,64)];b=[F(1,64)];grid=theta/4096
    while p[-1]<W*5+3:
        p.append(p[-1]*q+F(1,64))
        b.append(grid*ceil((q*b[-1]+F(1,64))/grid))
        assert p[-1]<=b[-1]<=q*p[-1]
    bar4=[sum(b[j:j+4]) for j in range(len(b)-3)]
    h=[0]*n;key=list(range(n));high=n
    def mass(A):return sum(w[x] for x in A)
    batch=None
    for t in range(30000):
        C,S,A=partition(D,h,key)
        gains=[];loss=[]
        for v,P in enumerate(C):
            E,I=bound(g,P);m=mass(P);z=h[v]
            if 4*m+2*mass(E)>q*bar4[z]:gains.append(v)
            if z>=1 and m<=(1-2*eta)*b[z-1]:loss.append((v,-1))
            if z>=4 and 4*m-2*mass(I)<=(1-2*eta)*bar4[z-4]:loss.append((v,-4))
        if gains:
            if batch not in gains:
                batch=rng.choice(gains);front=increase_front(g,S,batch)
                stats['positive_batches']+=1
            v=batch;step=4;key[v]=high;high+=1
        elif loss:
            batch=None;v,step=rng.choice(loss)
        else:
            verify(g,C,D,h)
            for v,P in enumerate(C):
                E,I=bound(g,P)
                assert mass(E)+mass(I)<=F(9,14)*theta*mass(P)
            stats['weighted_local_instances']+=1
            return
        old=h[v];h[v]+=step
        C1,S1,A1=partition(D,h,key)
        if step>0:
            assert C1[v]=={x for x in front if front[x]<h[v]}
        else:
            fixed=exact_min_search(g,C,S,A,v,h,key)
            assert fixed=={x:(S1[x],A1[x]) for x in C[v]}
            assert all((S[x],A[x])==(S1[x],A1[x]) for x in range(n) if x not in C[v])
        ds=sum((u-l)*z for u,l,z in zip(S1,S,w))
        dc=sum(p[old:h[v]])-sum(p[h[v]:old])
        assert ds-dc>=eta/64
        stats['local_delta_'+str(step)]+=1
    raise AssertionError('radius one did not finish')

def all_radii(g,eps):
    n=len(g);D=distances(g);vs=range(n);theta=eps/4;eta=theta/64;q=1+eta
    R=1
    while (1+eps)**R<n+1:R+=1
    p=[F(1,64)]
    while p[-1]<n:p.append(q*p[-1]+F(1,64))
    H=len(p)-1+4*R
    for i in range(8*R+5):p.append(q*p[-1]+F(1,64))
    c=list(itertools.accumulate(p,initial=F(0)))
    h=[0]*n;key=list(vs);vari=0
    for t in range(10000):
        C,S,A=partition(D,h,key)
        moves=[]
        for v in vs:
            margins=[S[x]-max([h[u]-D[x][u] for u in vs if u!=v]+[-10**8]) for x in C[v]]
            for a in [1]+list(range(4,4*R+1,4)):
                if a<=h[v]:
                    lost=sum(min(a,m) for m in margins)
                    if lost<=(1-eta)*(c[h[v]]-c[h[v]-a]):moves.append((v,-a,-lost))
                if a>1:
                    gained=sum(max(0,h[v]+a-S[x]-D[x][v]) for x in vs)
                    if gained>(1+eta)*(c[h[v]+a]-c[h[v]]):moves.append((v,a,gained))
        if not moves:break
        v,a,expected=rng.choice(moves);old=h[v];h[v]+=a
        if a>0:key[v]=n+t
        assert 0<=h[v]<H
        B,U,Z=partition(D,h,key)
        assert sum(U)-sum(S)==expected
        assert expected+c[old]-c[h[v]]>=eta/64
        vari+=sum(abs(u-s) for u,s in zip(U,S))
        assert vari<=2*n*H/eta
        stats['all_radii_moves']+=1
    else:raise AssertionError('all radii did not finish')
    verify(g,C,D,h)
    for v,P in enumerate(C):
        if not P:continue
        for r in range(R+1):
            cnt=sum(any(D[x][y]<=r for y in vs if (x in P)!=(y in P)) for x in vs)
            assert cnt<=((1+eps)**r-1)*len(P)
            stats['all_radii_tests']+=1
    stats['all_radii_instances']+=1

def main():
    for n in range(1,7):
        pairs=list(itertools.combinations(range(n),2))
        for code in range(1<<len(pairs)):
            g=graph(n,(edge for i,edge in enumerate(pairs) if code>>i&1))
            D=distances(g);cells=short(g,D)
            batched_dist(g,D,cells,list(range(n)))
    for n in (12,23,40,80):
        g=graph(n,((x,x+1) for x in range(n-1)))
        short(g,distances(g),True)
    for t in range(60):
        n=rng.randrange(4,17)
        g=graph(n,(p for p in itertools.combinations(range(n),2) if rng.random()<(t%7+1)/10))
        radius_one(g,[rng.randrange(1,12) for _ in g],F(1,2**(t%3)))
        if t<12:all_radii(g,F(1,2**(t%2)))
    for n in [39,87,153,247]:
        g=graph(n,((i,i+1) for i in range(n-1)))
        P=[set(range(i,min(i+3,n))) for i in range(0,n,3)]
        if len(P[-1])==1:
            end=P.pop();P[-1].update(end)
        D=distances(g)
        for k in (1,5,n//2,n):batched_dist(g,D,P,rng.sample(range(n),k))
    print(json.dumps(stats,sort_keys=True,indent=2))
if __name__=='__main__':main()
