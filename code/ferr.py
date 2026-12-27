from mut import *
def f(j):
    w,rs,rc=j;r=run(w,slow(.1,ds=.05,dc=.06,rs=rs,rc=rc,T=.01),[(0,0,3)],t=6,s=2,h0=.1,relax=600,R=14,every=4,NX=160,NY=72,seed=1,SC=2,dt=.2)
    F=[sorted(y['b'],key=lambda b:b['x']) for y in r['final']]
    return [lab([(b[d]['hand'],b[d]['q']) for b in F[1:-1]]) for d in (0,1)] if all(len(y)==2 for y in F) else [len(y) for y in F]
J=[('++-++',40,600),('+-+-+',40,600),('++-++',150,40),('+-+-+',150,40),('+-+++',40,600),('+++-+',150,40)]
for j,r in zip(J,pmap(f,J)): print('SC2',j,r,flush=True)
