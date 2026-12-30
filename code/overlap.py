"""Second calculation of each absolute error using true mass + discrete mass - twice their overlap.
Sum across all midpoint-valid cells before integration, no enumerated polygons."""
import json
from fractions import Fraction as F
Z=json.load(open('raw/four-weights.json'))['channels']
def calc(m,h,i,ch):
    W=Z[ch]
    # continuous mass via integrated interpolation basis (knot hats)
    exact=F(95*W[0]+W[-1]+sum(6*(32-j)*W[j] for j in range(1,32)),6*32*96*10000)
    area=common=0
    B=12*m*h//96
    def coeff(t):
        a,b=divmod(t,B)
        return B*W[32] if a>=32 else (B-b)*W[a]+b*W[a+1]
    for g in range(m):
        # k+1/2 >= i*g/h, k+1/2 <= m-(3-i)*g/h
        first=(2*i*g+h-1)//(2*h)
        stop=min(m-g,1+(2*m*h-2*(3-i)*g-h)//(2*h))
        if stop<=first:continue
        center=coeff(12*g)
        area+=(stop-first)*center*(1 if g==0 else 2)
        start=0 if g==0 else -12
        for r in range(start,13):
            # displacement z=r/12, scaled length 12h, each allowed x-cell has
            # footprint [k+max(0,-z),k+min(1,1-z)] before clipping
            t=12*g+r
            lower=i*t
            upper=12*h*m-(3-i)*t
            if upper<=lower:continue
            off=max(0,-r)*h
            width=(12-abs(r))*h
            def measure(pos):
                s=min(max(pos-first*12*h,0),(stop-first)*12*h)
                n,j=divmod(s,12*h)
                return n*width+min(max(0,j-off),width)
            length=measure(upper)-measure(lower)
            assert length>=0
            sim=1 if r in (start,12) else (4 if r%2 else 2)
            common+=sim*length*min(center,coeff(t))
    scale=m*m*h*B*10000
    mid=F(area,2*scale)
    keep=F(common,36*12*h*scale)
    assert 0<=keep<=min(mid,exact)
    return exact,mid,exact+mid-2*keep
if __name__=='__main__':
    for m in (96,2880,5760):
        result={(h,i):calc(m,h,i,ch) for h,labels in [(3,[2]),(2,[1,1]),(1,[0,2,0])] for i,ch in enumerate(labels)}
        print(m,'independent sum',sum(z[2] for z in result.values()),flush=True)
        for s in open('area%d.log'%m):
            if s.startswith('total'):continue
            h,i,a,b,x,y=map(F,s.split())
            assert result.pop((h,i))==(x,y,a+b)
        assert not result
        print('all six true masses, midpoint masses and absolute errors agree')
