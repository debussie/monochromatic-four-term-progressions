"""Regenerate endpoints without the first mesh code, then combine by Simpson on all splits."""
from fractions import Fraction as F
import sys,json
from collections import defaultdict,Counter
def valid(x):
    for p in [2,3]:
        for _ in range(3):
            if x%p==0:x//=p
    return x==1
H=list(filter(valid,range(1,217)))
Q={F(i,h*96) for i in range(33) for h in H}
j=3
while True:
    Q.add(F(1,min(j,4096)))
    if j>=4096:break
    j+=max(1,j//24)
s=sorted(Q)
Q.update((x+y)/2 for x,y in zip(s,s[1:]) if x*55>=1)
def extra(m):
    p=[1] if m==1 else ([1,5] if m==5 else [1,5,7])
    return {i*j for i in H for j in p}
def grid(m):
    if m==1:return sorted(Q)
    g={F(1,i) for i in range(15,49)}
    for p in (1,5,7):
        if p<=m:
            g.update(q/p for q in Q if q*48>=p and q*15<=p)
    return sorted(g)
def lens(x,y):
    if y<=F(1,4096):return [700]
    return range(int(1/y),-(-1//x)+1)
def prepare():
    prices={F(a,b):v for a,b,v in json.load(open('raw/four-transfers.json'))}
    W=json.load(open('raw/four-weights.json'))['channels']
    for m in [1,5,7]:
        g=grid(m)
        for j,t in enumerate(g):
            L=set()
            if j:L.update(lens(g[j-1],t))
            if j+1<len(g):L.update(lens(t,g[j+1]))
            d=t.denominator
            print(m,t.numerator,d,len(L),*sorted(L))
            def v(h,c):
                z=96*h*t
                a=int(z)
                r=z-a
                value=((1-r)*W[c][min(32,a)]+r*W[c][min(32,a+1)])*d
                assert value.denominator==1
                return int(value)
            E=sorted(h for h in extra(m) if 3*h<max(L) or m==1)
            print(len(E))
            for h in E:
                a,b,c=[v(h,i) for i in range(3)]
                # relative mask 1,2,4 and 7 have a single minority.
                print(h,40000*d-2*(a+b+c),0,0,2*(a+b-c),0,2*(a+c-b),2*(b+c-a),0)
            T=prices.get(t,[]) if m==1 else []
            print(len(T))
            for p,q,l,V in T:print(p,q,l,*[d*x for x in V])
def solve():
    R={}
    for line in open('second.dat'):
        m,a,b,l,c,u,v,n=map(int,line.split())
        assert (v>=0)==(l<=62)
        R[m,F(a,b),l]=(max(c,u),v,b)
    # Compare after both runs, no output of the first used in the second search
    compared=0
    for row in open('minima.dat'):
        m,a,b,l,c,u,v,w,n=map(int,row.split())
        s,t,d=R[m,F(a,b),l]
        assert (s,d)==(max(c,u),b) and (v<0 or v==t)
        compared+=1
    assert len(R)==compared
    print('compared',compared)
    def category(x,r):
        if 1<=48*x and 15*x<=1:return 7 if r%5 else 5
        if not r%5 and 48*x>5 and 15*x<5:return 0
        if not r%7 and r%5 and 48*x>7 and 15*x<7:return 0
        return 1
    total=F(0)
    for m in [1,5,7]:
        g=grid(m)
        val=F(0)
        for a,b in zip(g,g[1:]):
            sub=[a]+sorted({F(1,l) for l in lens(a,b) if a<F(1,l)<b}|{t for t in (F(5,48),F(7,48)) if a<t<b})+[b]
            for x,y in zip(sub,sub[1:]):
                mid=(x+y)/2
                coefficient=sum(category(mid,r)==m for r in range(35))
                if not coefficient:continue
                def G(t):
                    def word(k):
                        def cost(u):
                            c,v,d=R[m,u,k]
                            return F(c if v<0 else v,10000*d)
                        return ((t-a)*cost(b)+(b-t)*cost(a))/(b-a)
                    if mid*4096<1:return (F(1,700)-t)*word(700)
                    k=int(1/mid)
                    return ((k+1)*t-1)*word(k)+(1-k*t)*word(k+1)
                val+=coefficient*(y-x)*(G(x)+4*G(mid)+G(y))/6
        total+=val
    result=total*F(9,3500)
    print('second gross',float(result))
    assert result==F(next(s.split()[-1] for s in open('total5760.log') if s.startswith('gross exact')))
    print('complete rational agreement')
if __name__=='__main__':
    if len(sys.argv)==1:prepare()
    else:solve()
