"""Additional finite tests for this edition. Run with ordinary Python 3.11+.
The path calculation uses high-precision decimals. It is a diagnostic only.
All other arithmetic here is exact. No external input or service is required.
"""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import ceil
import json
getcontext().prec = 56

def path_optima():
    # The best contiguous block of length s has a median center and
    # value max_h(s*h - c(h)) - floor(s^2/4). Optimizing a partition
    # of a path by this formula is independent of the perturbation proof.
    nmax = 1200
    trials = cells = nontrivial = boundary_tests = perturbations = 0
    for den in (1,2,4,8):
        eps = D(1)/den
        tau = (1+eps).ln()
        la = tau/16
        sizes = range(1,nmax+1)
        h = [D(0)] + [(1+tau*s).ln()/la for s in sizes]
        value = [D(0)] + [(s+1/tau)*h[s]-s/la-(s*s//4) for s in sizes]
        dp = [D(0)]
        last = [0]
        for n in sizes:
            opt,s = max((dp[n-j]+value[j],j) for j in range(1,n+1))
            dp.append(opt)
            last.append(s)
        for n in (1,2,3,4,8,16,31,64,127,200,333,512,777,1000,1200):
            trials += 1
            parts=[]
            t=n
            while t>0:
                s=last[t]
                parts.append((t-s,t,(t-s)+(s-1)//2,h[s]))
                t-=s
            nontrivial += int(len(parts)>1)
            cells+=len(parts)
            scores=[[H-abs(x-c) for x in range(n)] for _,_,c,H in parts]
            best=[max(col) for col in zip(*scores)]
            assert min(best)>0
            for k,(l,u,c,H) in enumerate(parts):
                s=u-l
                assert D(s-1)<64/eps*(1+eps*s).ln()
                if len(parts)==1:
                    continue
                assert tau*s>1
                gaps=[]
                for x in range(n):
                    if l<=x<u:
                        gap=scores[k][x]-max(q[x] for j,q in enumerate(scores) if j!=k)
                    else:
                        gap=best[x]-scores[k][x]
                    assert gap>0
                    gaps.append(gap)
                # Only the right endpoint of an equal-gap run can be tight.
                gaps.sort()
                for m,a in enumerate(gaps,1):
                    if m<n and gaps[m]==a:
                        continue
                    if a<=2*(1+D(n)/s).ln()/tau+D('1e-40'):
                        assert m<=((tau*a/2).exp()-1)*s+D("1e-42")
                    perturbations+=1
                for r in range(0,n+1):
                    ext=min(l,r)+min(n-u,r)
                    interior=min(s,r*((l>0)+(u<n)))
                    # Exact radius check once the interval is fixed.
                    assert (ext+interior+s)*den**r <= s*(den+1)**r
                    boundary_tests+=1
                    if ext+interior==n:
                        break
    assert nontrivial>0
    return dict(paths=trials, cells=cells, multicell_paths=nontrivial, radius_tests=boundary_tests,
                critical_gap_tests=perturbations, decimal_digits=getcontext().prec)

def figures():
    for j in range(9):
        assert (5-j>j-4)==(j<=4)
        assert (abs((5-j)-(j-4))<=4)==(3<=j<=6)
    assert (6<=2*(2*2-1) and F(6,4)<3)
    rows=((1,1,0),(0,1,0),(0,0,1))
    assert [int(any(i*z for i,z in zip(row,(1,0,1)))) for row in rows]==[1,0,1]
    th=F(1,16); eta=th/64; q=1+eta; grid=th/4096
    a=F(1,64); cost=0; at={}
    for t in range(8193):
        if cost<=t+1:
            top=t
        if t in (122,123):
            at[t]=str(cost)
        if t==8191:
            assert (1-2*eta)*a>=8193
        cost+=a
        a=grid*ceil((q*a+F(1,64))/grid)
    assert top==122
    return dict(first_affordable=top,rounded_path_costs=at)

if __name__=='__main__':
    print(json.dumps({'figures':figures(),'paths':path_optima()},indent=2,sort_keys=True))
