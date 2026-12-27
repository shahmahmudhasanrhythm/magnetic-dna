# Fast cutting: which letters are damaged, for all eight words.
from mut import *
def f(j):
    w,rs,rc,s=j;r=run(w,slow(.1,ds=.05,dc=.06,rs=rs,rc=rc,T=.01),[(0,0,3)],t=6,s=2,h0=.1,relax=600,R=14,every=8,NX=160,NY=72,seed=s)
    F=[sorted(y['b'],key=lambda b:b['x']) for y in r['final']]
    return [lab([(b[d]['hand'],b[d]['q']) for b in F[1:-1]]) for d in (0,1)] if all(len(y)==2 for y in F) else None
if __name__=='__main__':
    J=[(w,150,rc,1) for rc in (75,40) for w in W];out=[]
    for j,r in zip(J,pmap(f,J)): print(j[0][1:4],'rc',j[2],r,flush=True);out.append((j,r))
    json.dump(out,open('../results/fast_cut.json','w'))
