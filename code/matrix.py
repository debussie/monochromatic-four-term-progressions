"""Generate a candidate integer square root. Only gram.cpp accepts it."""
import numpy as np, json, sys,subprocess,hashlib,time
from pathlib import Path
raw=json.loads(Path('raw/four-weights.json').read_text())
W=raw['channels']
def suggest(m,mode,slack):
    # Place each directed separation along its diagonal.
    X=np.zeros((m,m))
    for h,labels in [(1,[0,2,0]),(2,[1,1]),(3,[2])]:
        if mode not in (1,h):continue
        for gap in range(min(m,1+m*h//3)):
            j,rem=divmod(gap,m*h//96)
            for before,ch in enumerate(labels):
                after=len(labels)-1-before
                # Count cell centres strictly below before*gap/h.
                first=(2*before*gap+h-1)//(2*h)
                end=m-gap-(2*after*gap+h-1)//(2*h)
                if end<=first:continue
                a,b=W[ch][j],W[ch][min(j+1,32)]
                value=(a+(b-a)*rem/(m*h//96))/(20000*h*m)
                idx=np.arange(first,end)
                X[idx+gap,idx]+=value
    diag=raw['diagonal']
    penalty=np.full(m,0.0017) if m==2880 else np.repeat(diag+diag[::-1],m//24)/1e7
    X[np.diag_indices(m)]+=penalty-slack/(30000*m)**2
    # Numpy cholesky only accesses the lower triangle.
    T=np.linalg.cholesky(X)
    del X
    T*=30000*m
    assert np.isfinite(T).all() and abs(T).max()<2e7
    np.rint(T,out=T)
    return T.astype(np.int32)
def submit(L,m,mode,slack,bad=False):
    header=' '.join(map(str,[m,mode,slack]+sum(W,[])+raw['diagonal']))+'\n'
    with subprocess.Popen(['./gram'],stdin=subprocess.PIPE) as p:
        p.stdin.write(header.encode())
        p.stdin.write(memoryview(L).cast('B'))
        p.stdin.close()
        code=p.wait()
        assert code==(1 if bad else 0)
if __name__=='__main__':
    m=int(sys.argv[1])
    assert m in [2880,5760] and sys.byteorder=='little'
    slack=(30000*m)**2//(50000 if m==2880 else 2000000)
    for mode in [2,3,1]:
        start=time.monotonic()
        L=suggest(m,mode,slack)
        print('candidate',m,mode,slack,hashlib.sha256(memoryview(L).cast('B')).hexdigest(),flush=True)
        submit(L,m,mode,slack)
        if mode==2:
            L[0,0]=0
            submit(L,m,mode,slack,True)
            print('corruption rejected')
        del L
        print('seconds',time.monotonic()-start,flush=True)
