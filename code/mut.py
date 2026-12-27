from proto import *
import json,itertools
W=['+'+''.join(x)+'+' for x in itertools.product('+-',repeat=3)]
def f(j):
    w,rs,s=j;p=slow(.1,ds=.05,dc=.06,rs=rs,rc=600,T=.01);p.append((0,900,.01,[]))
    r=run(w,p,[(0,0,3)],t=6,s=2,h0=.1,relax=600,every=8,NX=160,NY=72,seed=s)
    F=[sorted(y['b'],key=lambda b:b['x']) for y in r['final']]
    if not all(len(y)==2 for y in F): return [len(y) for y in F]
    return [[(b[d]['hand'],b[d]['q']) for b in F[1:4]] for d in (0,1)]
def lab(x): return ''.join('+' if h>.8 and abs(q+1)<.1 else '-' if h<-.8 and abs(q+1)<.1 else '?' for h,q in x)
if __name__=='__main__':
    J=[(w,rs,1) for rs in (60,40) for w in W];out=[]
    for j,r in zip(J,pmap(f,J)):
        print(j[0][1:4],j[1],[lab(x) for x in r] if isinstance(r[0],list) else r, r if isinstance(r[0],list) and '?' in lab(r[0])+lab(r[1]) else '',flush=True);out.append((j,r))
    json.dump(out,open('../results/fast_pull.json','w'))
