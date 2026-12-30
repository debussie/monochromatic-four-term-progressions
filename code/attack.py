"""Test the discrete estimates against direct counts and deliberate faults."""
from fractions import Fraction as F
from collections import Counter
from pathlib import Path
from itertools import product
import json
W=json.load(open('raw/four-weights.json'))['channels']
prices={(a,b):v for a,b,v in json.load(open('raw/four-transfers.json'))}
primary={}
for row in open('minima.dat'):
    m,x,y,L,u,v,b,w,n=map(int,row.split())
    assert (m,x,y,L) not in primary
    primary[m,x,y,L]=u,v,b,w
exact={}
for row in open('second.dat'):
    m,x,y,L,u,v,b,n=map(int,row.split())
    a=primary[m,x,y,L]
    assert a[:2]==(u,v) and (a[2]<0 or b==a[2])
    if b>=0:exact[m,x,y,L]=b
assert len(primary)==10024 and len(exact)==1622
print('matched individual plain and signed minima at all ordinary endpoints and every shared optimum')
# Fixed order for each absolute string. Positive and negative placements recovered
# from different strides must refer to precisely the same admissible starting positions.
def windows(L,p,q,m):
    return sorted(a+j*p for a in range(p) for j in range((L+p-1-a)//p-(m-1)*q))
kinds={(g,q,m) for v in prices.values() for g,q,m,z in v}
total=0
for g,q,m in sorted(kinds):
    width=g*q*(m-1)
    for L in [*range(1,width+g*q+3),700,4095,4096]:
        pos=windows(L,g,q,m); neg=windows(L,g*q,1,m)
        assert pos==neg==list(range(L-width))
        total+=len(pos)
print('shapes',len(kinds),'paired starts',total)
def transfer(z,k,D,m,s):
    ref=s[k+D*(m-1)]
    mask=sum((s[k+D*(m-1-i)]!=ref)<<(i-1) for i in range(1,m))
    return z[mask]
checks=bad=0
for idx,((x,y),v) in enumerate(prices.items()):
    L=700 if x*4096<=y else max(1,y//x)
    s=[(j*1729+idx*423+7).bit_count()%2 for j in range(L)]
    for g,q,m,z in v:
        D=g*q
        paid=sum(transfer(z,k,D,m,s) for k in windows(L,g,q,m))
        lanes=[s[k::D] for k in range(D)]
        refund=sum(transfer(z,k,1,m,u) for u in lanes for k in range(len(u)-m+1))
        assert paid==refund
        checks+=1
        # omit the window ending on the last letter when present
        if L>D*(m-1):
            bad+=bool(transfer(z,L-1-D*(m-1),D,m,s))
assert bad
print('transfer tables tested',checks,'dropped-last-window errors detected',bad)
def families(m):
    return sorted({2**a*3**b*k for a in range(4) for b in range(4) for k in [1,5,7] if k<=m})
def base(t):
    for p in (2,3):
        r=0
        while not t%p:t//=p;r+=1
        if r%4:return False
    return True
def splits(n,wrong=False):
    roots=[t for t in range(1,1+(n-1)//3) if base(t)]
    main={t:(7 if wrong or t%5 else 5) for t in roots if 15*t<=n<=48*t}
    omit={t*p for t in main for p in (5,7) if p<=main[t]}
    for t in roots:
        if t not in omit:yield t,main.get(t,1)
def check(n,wrong=False):
    active=Counter()
    for q,m in splits(n,wrong):
        k,r=divmod(n,q)
        for h in families(m):
            if 3*h*q>=n:break
            active[h*q]+=1
            assert r*max(k+1-3*h,0)+(q-r)*max(k-3*h,0)==n-3*h*q
    return active
ns=sorted(set(range(1,601))|{4095,4096,4097,7777,35001,99991,196608,210000})
for n in ns:
    a=check(n)
    assert set(a)==set(range(1,(n-1)//3+1)) and set(a.values())<={1}
for n in range(1,200):
    bad=[d for d,c in check(n,True).items() if c!=1]
    if bad:break
assert bad
print('partitions',len(ns),'wrong partner test',n,bad)
def coeff(h,a,b):
    j,r=divmod(96*h*a,b)
    return [(b-r)*z[min(32,j)]+r*z[min(32,j+1)] for z in W]
def Q4(x,y,z,t,A,B,C):
    return (x*y+z*t)*A+(x*z+y*t)*B+(x*t+y*z)*C
def literal(s,i,h,w):
    x,y,z,t=s[i:i+3*h+1:h]
    return 40000*den*int(x==y==z==t)-Q4(x,y,z,t,*w)
# Brute checks at a selection of endpoints, and illegal +1 assertions for every witness
exhausted=0
for (m,x,den,L),bound in exact.items():
    _,_,proven,word=primary[m,x,den,L]
    E=[(h,coeff(h,x,den)) for h in families(m) if 3*h<L]
    def val(s):return sum(literal(s,k,h,w) for h,w in E for k in range(L-3*h))
    if proven>=0:
        s=[1-2*((word>>j)&1) for j in range(L)]
        assert val(s)==bound and val(s)<bound+1
    if L in (4,7,9,12,15,16) and (m,L) not in globals().setdefault('seen',set()):
        seen.add((m,L))
        assert min(val((1,)+v) for v in product((-1,1),repeat=L-1))==bound
        exhausted+=1
print('exhausted',exhausted,'cases',sorted(seen))
# Direct Q decomposed as original progressions and rebuilt as six separate pairs.
def finite(s):
    n=len(s)
    Q=mono=R=0
    V=[coeff(d,1,n) for d in range(n)]
    for d in range(1,1+(n-1)//3):
        for a in range(n-3*d):
            x,y,z,t=s[a:a+3*d+1:d]
            mono+=x==y==z==t
            Q+=Q4(x,y,z,t,*V[d])
    q2=0
    for x,y in ((x,y) for x in range(n) for y in range(x+1,n)):
        for h in [1,2,3]:
            d,r=divmod(y-x,h)
            if r:continue
            for i in range(4-h):
                if x>=i*d and y+(3-h-i)*d<n:
                    q2+=s[x]*s[y]*V[d][2 if h==1 and i==1 else h-1]
    assert Q==q2
    for q,m in splits(n):
        for a in range(q):
            u=s[a::q]
            for h in families(m):
                if 3*h>=len(u):break
                for i in range(len(u)-3*h):
                    x,y,z,t=u[i:i+3*h+1:h]
                    r=40000*n*int(x==y==z==t)-Q4(x,y,z,t,*V[q*h])
                    assert r>=0
                    R+=r
    assert 40000*n*mono==R+Q
for n in range(1,10):
    for s in product((-1,1),repeat=n):finite(s)
for n in (15,47,48,49,95,96,105,106,107,239,240,241,575,576,577):
    for s in [[1]*n,[1-2*(x%2) for x in range(n)],[1-2*(x.bit_count()%2) for x in range(n)]]:finite(s)
print('exact signed finite identities at 1022 small words and 45 boundary patterns')
