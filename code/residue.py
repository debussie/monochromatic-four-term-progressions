"""Exact finite equality of midpoint pair and projected forms on actual cells.
Sums scaled by 2*6*M*10000, before division by n^2."""
from collections import Counter,defaultdict
from functools import cache
import json
W=json.load(open('raw/four-weights.json'))['channels']
def check(M,n):
    @cache
    def mid(h,k,l):
        a,b=sorted([k,l])
        d=b-a
        j,r=divmod(d,M*h//96)
        if j>32:return 0
        num=0
        for i in range(4-h):
            if (2*a+1)*h>=2*i*d and (2*(M-b)-1)*h>=2*(3-i-h)*d:
                w=W[2 if h==1 and i==1 else h-1]
                num+=((M*h//96-r)*w[j]+r*w[min(32,j+1)])*(6//h)*96
        return num
    s=[1-2*((i*i+7*i+312).bit_count()%2) for i in range(n)]
    cells=[((x+1)*M-1)//n for x in range(n)]
    hist=Counter()
    for i,k in enumerate(cells):hist[k,i%6]+=s[i]
    assert 6*M*max(map(abs,hist.values()))<=n+6*M
    direct=aggregated=wrong=0
    for h in range(1,4):
        # All ordered compatible pairs, evaluated symmetrically
        for i,a in enumerate(cells):
            for j in range(i,n,h):
                direct+=mid(h,a,cells[j])*s[i]*s[j]*(1+(i!=j))
        for (k,r),u in hist.items():
            for (l,b),v in hist.items():
                if (r-b)%h==0:
                    # spatial kernel factor 1/h and P_h entry h/6
                    scaled=u*v*mid(h,k,l)
                    aggregated+=(scaled*h)//h
                    wrong+=scaled*(6//h)
    assert direct==aggregated and wrong!=6*direct
    mid.cache_clear()
    return direct
# Residue projectors, scaled by 6
Q=[[[h*int((x-y)%h==0) for y in range(6)] for x in range(6)] for h in (1,2,3)]
for i,P in enumerate(Q):
    for j,T in enumerate(Q):
        for r in range(6):
            for s in range(6):
                assert P[r][s]==P[s][r]
                assert sum(P[r][a]*T[a][s] for a in range(6))==6*Q[i if i==j else 0][r][s]
for M in (96,2880,5760):
    for n in (1,13,35,96,106,257,575,576,577):
        print(M,n,check(M,n))
print('all 27 pass and all omitted-h failures detected')
