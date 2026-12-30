"""Construct all subdivisions, interpolation coefficients and jobs from definitions."""
from fractions import Fraction as F
from collections import defaultdict
import json
from pathlib import Path
from itertools import product
H=sorted(2**a*3**b for a,b in product(range(4),repeat=2))
assert len(H)==len(set(H))==16
low,high=F(1,48),F(1,15)
tiny=F(1,4096)
def basegrid():
    v={tiny}
    for d in H:
        v.update(F(i,96*d) for i in range(33))
    k=3
    while k<4096:
        v.add(F(1,k))
        k+=max(1,k//24)
    a=sorted(v)
    return sorted(v|{(s+t)/2 for s,t in zip(a,a[1:]) if s>=F(1,55)})
def grid(m):
    x=basegrid()
    if m==1:return x
    return sorted({F(1,k) for k in range(15,49)}|
                  {t/i for t in x for i in (1,5,7) if i<=m and low<=t/i<=high})
def density(m,t):
    if m==1:
        if low<t<high:return F(0)
        a=F(1,5) if low<t/5<high else 0
        b=F(4,35) if low<t/7<high else 0
        return 1-a-b
    return F(1,5) if m==5 else F(4,5)
def work():
    plan=defaultdict(lambda:[F(0),F(0)])
    for m in [1,5,7]:
        x=grid(m)
        cuts=sorted({F(1,k) for k in range(3,4097)} | {low*h for h in (1,5,7)} | {high})
        for a,b in zip(x,x[1:]):
            # No relevant progression changes its interpolation segment.
            for h in H:
                for k in (1,5,7):
                    if k<=m:assert 96*h*k*a>=32 or int(96*h*k*a)+1>=96*h*k*b
            from bisect import bisect_right,bisect_left
            sub=[a]+cuts[bisect_right(cuts,a):bisect_left(cuts,b)]+[b]
            for l,r in zip(sub,sub[1:]):
                t=(l+r)/2
                scale=density(m,t)
                if r<=tiny:
                    pieces=[(700,F(1,700),-1)]
                else:
                    k=int(1/t)
                    pieces=[(k,-1,k+1),(k+1,1,-k)]
                for L,p,q in pieces:
                    v=p+q*l
                    w=p+q*r
                    assert min(v,w)>=0
                    # Integrate the two barycentric endpoint weights
                    for y,vl,vr in [(a,b-l,b-r),(b,l-a,r-a)]:
                        c=(r-l)*((2*v+w)*vl+(2*w+v)*vr)/(6*(b-a))
                        assert c>0
                        job=plan[m,y,L]
                        if m==1:job[0]+=c
                        job[1]+=scale*c
    return plan
def prices():
    table={}
    for x,y,rows in json.loads(Path('raw/four-transfers.json').read_text()):
        t=F(x,y)
        assert t not in table
        for g,d,m,v in rows:
            assert g in H and 4*g in H and 4*g*d in H
            assert (d,m) in [(2,4),(2,7),(3,4),(3,5)]
            assert len(v)==2**(m-1) and all(isinstance(z,int) and abs(z)<=10000 for z in v)
        table[t]=rows
    return table
if __name__=='__main__':
    W=json.loads(Path('raw/four-weights.json').read_text())
    assert W['N']==32 and len(W['channels'])==3
    for row in W['channels']:
        assert len(row)==33 and all(type(x)==int and 0<=x<=10000 for x in row)
        print(*row)
    for z in zip(*W['channels']):assert 2*max(z)<=sum(z)<=20000
    table=prices()
    P=work()
    groups=defaultdict(list)
    for (m,t,L),weights in P.items():
        assert 0<t.denominator<=10**7 and 3<=L<=4096
        if m!=1:assert 15<=L<=48
        groups[m,t].append((L,int(L<=62 and weights[1]>0)))
    assert set(table)<=set(grid(1))
    print(len(groups))
    for (m,t),jobs in sorted(groups.items(),key=lambda z:(z[0][0],-z[0][1])):
        rows=table.get(t,[]) if m==1 else []
        print(m,t.numerator,t.denominator,len(jobs),len(rows))
        for L,need in sorted(jobs): print(L,need)
        for g,d,s,v in rows:print(g,d,s,*v)
