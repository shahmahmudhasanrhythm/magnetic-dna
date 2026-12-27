# Reverse-complement test: longest field pulse (h = 0.2) each word survives, found by bisection from identical starting states.
from job import *
import itertools,json
W=['+'+''.join(x)+'+' for x in itertools.product('+-',repeat=3)]
def alive(w,tau): 
    r=run(w,[(0,tau,0,[(0,0,900,900,.2)]),(0,250,0,[])],t=6,s=2,h0=.1,relax=600,every=2,NX=72,NY=72,dt=.1,quench=100);return all(y['b'] for y in r['final'][1:-1])
def crit(w):
    lo,hi=0,400
    while hi-lo>2:
        m=(lo+hi)/2
        if alive(w,m): lo=m
        else: hi=m
    return (lo+hi)/2
if __name__=='__main__':
    out={}
    for w,r in zip(W,pmap(crit,W)): out[w[1:-1]]=r;print(w[1:-1],r,flush=True)
    json.dump(out,open('../results/reverse_complement.json','w'))
