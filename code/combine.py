"""Evaluate scores only from regenerated jobs and regenerated matrix checks."""
from plan import F,work,Path,H,json
from collections import Counter
import sys
from fractions import Fraction
def assemble():
    W=json.loads(Path('raw/four-weights.json').read_text())['channels']
    def actual(m,L,x,y,word):
        bits=[(1 if (word>>j)&1 else -1) for j in range(L)]
        assert word>>L==0 and word%2==0
        cost=0
        for k in (1,5,7):
            if k>m:continue
            for b in H:
                d=b*k
                if d*3>=L:break
                j,r=divmod(96*d*x,y)
                A,B,C=[tab[min(32,j)]*(y-r)+tab[min(32,j+1)]*r for tab in W]
                for i in range(L-3*d):
                    p,q,s,t=bits[i:i+3*d+1:d]
                    cost+=(40000*y if p==q==s==t else 0)-A*(p*q+s*t)-B*(p*s+q*t)-C*(p*t+q*s)
        return cost
    jobs=work()
    counts=Counter()
    solo=plain=F(0)
    grouped=Counter()
    for line in open('minima.dat'):
        m,x,y,L,a,b,c,w,n=map(int,line.split())
        before,after=jobs.pop((m,F(x,y),L))
        assert a>=0 and (c>=0)==(L<=62 and after>0)
        if c>=0:
            assert c==actual(m,L,x,y,w)
            assert c>=max(a,b)
            counts[m]+=1
        unit=F(9,100*10000*y)
        solo+=before*unit*max(a,b)
        plain+=after*unit*max(a,c)
        grouped[m]+=after*unit*max(a,b,c)
    assert not jobs
    print('verified witnesses',counts)
    for m,v in grouped.items():print('family',m,float(v))
    G=sum(grouped.values())
    print('base',float(solo),'without prices',float(plain),'gross',float(G))
    print('gross exact',G)
    return G,solo,plain
def penalty(M):
    log=Path('gram%d.log'%M).read_text().splitlines()
    seen=set()
    for row in log:
        if row.startswith('M '):
            a=row.split()
            assert int(a[1])==M and int(a[9])<int(a[11])==((30000*M)**2//(50000 if M==2880 else 2000000))**2
            seen.add(int(a[3]))
    assert seen=={1,2,3} and 'corruption rejected' in log
    err=F(Path('area%d.log'%M).read_text().splitlines()[-1].split()[1])
    diag=F(17,10000) if M==2880 else F(sum(json.loads(Path('raw/four-weights.json').read_text())['diagonal']),12*10**7)
    print('diagonal',diag,'error',err,'total loss',float((err+diag)/4))
    return (err+diag)/4
if __name__=='__main__':
    M=int(sys.argv[1])
    gross,reference,plain=assemble()
    pay=penalty(M)
    print('same mesh reference',float(reference-pay),'ablation',float(plain-pay))
    result=gross-pay
    print('net rational',result)
    print('net decimal',float(result),'floor at scale 1e15',int(result*10**15))
    assert result>F(6,1000)
