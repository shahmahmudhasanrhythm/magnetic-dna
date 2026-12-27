from mut import *
# single layer: whole-film check of the "one layer is enough" claim, slow protocol, both grids
def f(j):
    w,sc,h,s=j;r=run(w,slow(.09,ds=.05,dc=.06,rs=150,rc=600,T=.01),[(0,0,h)] if h else [],t=20,s=0,h0=.09,relax=600,R=10,every=8,NX=160,NY=72,seed=s,SC=sc,dt=.1 if sc==1 else .2)
    return show(r)
for j,r in zip([('+',1,3,1),('-',1,3,1),('+',1,0,1),('+',2,3,1),('-',2,3,1),('+',2,0,1)],pmap(f,[('+',1,3,1),('-',1,3,1),('+',1,0,1),('+',2,3,1),('-',2,3,1),('+',2,0,1)],1)): print(j,r,flush=True)
