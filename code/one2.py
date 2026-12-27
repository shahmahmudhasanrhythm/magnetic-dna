from mut import *
def f(j):
    a,s,h=j;w='+-'[s%2]
    p=slow(.09,ds=.05,dc=.06,rs=150,rc=600,T=.01);p[0]=(400,)+p[0][1:]
    return w+' '+show(run(w,p,[(0,0,h)] if h else [],t=20,s=0,h0=.09,relax=800,R=12,every=8,NX=160,NY=72,seed=s,alpha=a))
J=[(a,s,3) for a in (.05,.1,.2) for s in (1,2)]+[(.1,1,0)]
for j,r in zip(J,pmap(f,J)): print(j,r,flush=True)
