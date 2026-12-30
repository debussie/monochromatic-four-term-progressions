"""Post-computation comparisons only. No thresholds are used to drive either search."""
from fractions import Fraction as F
# Independently sum the ordinary component from the second search.
from second import grid,lens
T={}
U={}
for row in open('second.dat'):
    m,a,b,L,h,k,e,n=map(int,row.split())
    if m==1:
        T[L,F(a,b)]=F(max(h,k),10000*b)
        U[L,F(a,b)]=F(max(h,k,e),10000*b)
def integral(T):
    S=F(0)
    g=grid(1)
    for l,r in zip(g,g[1:]):
        cells=sorted({l,r}|{F(1,a) for a in lens(l,r) if l<F(1,a)<r})
        for s,t in zip(cells,cells[1:]):
            def price(k,x):return ((r-x)*T[k,l]+(x-l)*T[k,r])/(r-l)
            if t<=F(1,4096):
                def f(x):return price(700,x)*(F(1,700)-x)
            else:
                k=int(2/(s+t))
                def f(x):return price(k,x)*((k+1)*x-1)+price(k+1,x)*(1-k*x)
            S+=(t-s)*(f(s)+4*f((s+t)/2)+f(t))/6
    S*=F(9,100)
    return S
S=integral(T)
J=integral(U)
def field(name):
    return F(next(x.split()[-1] for x in open('total5760.log') if x.startswith(name)))
G=field('gross exact')
Y=field('net rational')
# Eq. (2) and (3) from public statement. These are display comparisons only.
D=F(188723,120000000)
A=F(767623829,2985984000000)
e=F(4516220857,17915904000000)
assert e<A and Y==G-(D+e)/4
for label,q in [('ordinary',S),('shared ordinary words',J),('with partners',G),('short word increment',J-S),('partner increment',G-J)]:
    print(label,float(q),int(10**15*q))
for txt,res in [('public reconstructed',S-(D+A)/4),('singleton refined',S-(D+e)/4),
                ('rebuilt using public loss',G-(D+A)/4),('full',Y),
                ('word gain',G-S),('error gain',(A-e)/4),('above 1/158',Y-F(1,158))]:
    print(txt,float(res),'floor x10^15',int(res*10**15))
public=S-(D+A)/4
print('relative to reconstructed public percent',float(100*(Y/public-1)))
assert int(10**15*public)==5777842920327
assert int(10**15*(G-(D+A)/4))==6352329602746
assert Y>F(6353578801739,10**15)>F(1,158)

# Verify the gain directly, at the joining base's scale, with no removal bands.
from bisect import bisect_left
single=grid(1)
def ordinary(x,L):
    if L<4 or 3*x>1:
        return F(0)
    i=bisect_left(single,x)
    a,b=single[i-1:i+1]
    if b==x:
        return U[L,b]
    return (U[L,a]*(b-x)+U[L,b]*(x-a))/(b-a)
joint={}
for row in open('second.dat'):
    m,a,b,L,h,k,e,n=map(int,row.split())
    if m!=1:
        assert e>=0
        joint[m,F(a,b),L]=F(e,10000*b)
added=F(0)
for m,strides,frequency in [(5,[1,5],F(1,5)),(7,[1,5,7],F(4,5))]:
    def gap(t,L):
        z=joint[m,t,L]
        for s in strides:
            a,r=divmod(L,s)
            z-=(s-r)*ordinary(t*s,a)
            if r:z-=r*ordinary(t*s,a+1)
        assert z>=0
        return z
    assert gap(F(1,16),16)==F(6350,10000)
    knots=grid(m)
    assert all(x/s in knots for s in strides for x in single if F(1,48)<=x/s<=F(1,15))
    count=positive=0
    amount=F(0)
    for lo,hi in zip(knots,knots[1:]):
        k=int(2/(lo+hi))
        assert F(1,k+1)<=lo<hi<=F(1,k)
        for L,u,v in [(k,(k+1)*lo-1,(k+1)*hi-1),(k+1,1-k*lo,1-k*hi)]:
            left,right=gap(lo,L),gap(hi,L)
            count+=2
            positive+=int(left>0)+int(right>0)
            amount+=(hi-lo)*(left*(2*u+v)+right*(u+2*v))/6
    amount*=F(9,100)*frequency
    assert amount>0
    added+=amount
    print('list',m,'positive endpoints with multiplicity',positive,'of',count,'gain',float(amount))
assert added==G-J
assert 100*(G-S)>99*(Y-public)
print('integrated excess equals partner increment exactly')
