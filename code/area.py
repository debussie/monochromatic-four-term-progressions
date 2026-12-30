"""Exact polygon areas and first difference moments for each side of each cell gap."""
from fractions import Fraction as F
from functools import cache
import json,sys
from pathlib import Path
W=json.loads(Path('raw/four-weights.json').read_text())['channels']
ZERO=F(0)
@cache
def section(h,i,a,b,sign):
    # z is right offset minus left offset. u is left offset.
    # width = positive part of lower envelope of upper bounds - upper envelope of lower bounds.
    lo=[(0,0),(0,-h),(-a,i)]
    hi=[(h,0),(h,-h),(b,i-3)]
    l,r=(0,1) if sign==1 else (-1,0)
    cuts={F(l),F(r)}
    lines=lo+hi
    for c,d in lines:
        for e,f in lines:
            if f!=d:
                z=F(c-e,f-d)
                if l<z<r:cuts.add(z)
    pts=sorted(cuts)
    def width(z):
        lower=max(c+d*z for c,d in lo)
        upper=min(c+d*z for c,d in hi)
        return max(ZERO,(upper-lower)/h)
    I=J=ZERO
    for s,t in zip(pts,pts[1:]):
        x=width(s);y=width(t)
        I+=(t-s)*(x+y)/2
        J+=(t-s)*(x*(2*s+t)+y*(s+2*t))/6
    assert 0<=I<=F(1,2) and 0<=sign*J<=F(1,6)
    return I,J
def ceildiv(x,y):return -((-x)//y)
def groups(M,g,h,i):
    # a and b can be clamped once the corresponding inequality is automatic.
    j=3-i
    start=max(0,ceildiv(i*g-i-h,h))
    end=min(M-g-1,(M*h-j*g+j)//h)
    if start>end:return
    first=max(start,ceildiv(i*g+i,h))
    last=min(end,(M*h-j*g-j-h)//h)
    if first<=last:
        yield i,h+j,last-first+1
        ids=(*range(start,first),*range(last+1,end+1))
    else:ids=range(start,end+1)
    for k in ids:
        yield min(i,k*h-i*g),min(h+j,(M-k)*h-j*g),1
def interpolate(tab,g,B):
    j,r=divmod(g,B)
    return (B-r)*tab[min(32,j)]+r*tab[min(32,j+1)]
def integrate(M,h,i,brute=False):
    tab=W[2 if h==1 and i==1 else h-1]
    assert M%96==0
    B=M*h//96
    total=smooth=jump=calc=mid=ZERO
    for g in range(M if brute else min(M,1+M*h//3)):
        # units 1/(B*10000)
        v=interpolate(tab,g,B)
        def simple():
            for k in range(M-g):
                a=k*h-i*g;b=(M-k)*h-(3-i)*g
                if a>=-h-i and b>=-(3-i):
                    yield min(i,a),min(h+3-i,b),1
        cells=list(simple() if brute else groups(M,g,h,i))
        for s in ([1] if g==0 else [1,-1]):
            slope=s*(interpolate(tab,g+s,B)-v)
            for a,b,n in cells:
                base=(2*a+h>=0 and 2*b-h>=0)
                I,J=section(h,i,a,b,s)
                cost=v*I+slope*J
                calc+=n*cost
                if base:
                    mid+=F(n*v,2)
                    jump+=n*v*(F(1,2)-I)
                    smooth+=n*abs(slope*J)
                else:
                    jump+=n*cost
    unit=F(1,B*10000*M*M*h)
    smooth*=unit;jump*=unit;calc*=unit;mid*=unit
    # Entire validity integral via coordinates (start,step), Jacobian h.
    area=sum(F((32-k)*(2*a+b)+(31-k)*(a+2*b),32*6*96*10000)
             for k,(a,b) in enumerate(zip(tab,tab[1:])))
    assert calc==area and abs(calc-mid)<=smooth+jump
    return smooth,jump,calc,mid
if __name__=='__main__':
    M=int(sys.argv[1])
    tot=ZERO
    for h in [1,2,3]:
        for i in range(4-h):
            q=integrate(M,h,i)
            if M==96:assert q==integrate(M,h,i,True)
            print(h,i,*q,flush=True)
            tot+=q[0]+q[1]
    print('total',tot,float(tot))
