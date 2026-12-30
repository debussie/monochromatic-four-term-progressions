"""Exhaust the 16-letter example from Section 2 using the unscaled knot rows."""
import json
from itertools import product
from collections import Counter
from pathlib import Path

def example():
    weights=json.loads(Path('raw/four-weights.json').read_text())['channels']
    def cost(s,h):
        A,B,C=[v[6*h] for v in weights]
        total=0
        for j in range(16-3*h):
            a,b,c,d=s[j:j+3*h+1:h]
            total+=40000*int(a==b==c==d)-A*(a*b+c*d)-B*(a*c+b*d)-C*(a*d+b*c)
        return total
    best={}
    counts=Counter()
    for other in product((1,-1),repeat=15):
        s=(1,)+other
        x=sum(cost(s,h) for h in range(1,5))
        y=cost(s,5)
        for k,z in [('ordinary',x),('extra',y),('joint',x+y),('forced zero',x if y==0 else None)]:
            if z is None:continue
            if k not in best or z<best[k][0]:
                best[k]=(z,x,y,''.join('+' if v==1 else '-' for v in s))
                counts[k]=0
            if best[k][0]==z:counts[k]+=1
    for k in best:print(k,*best[k],counts[k])
    difference=best['joint'][0]-best['ordinary'][0]-best['extra'][0]
    print("gap in units 1/10000",difference)
    assert difference>0

if __name__=='__main__':example()
