from mut import *
import numpy as np
def geom(NX,NY):
    P=NX+2
    while P%16: P+=1
    return P,P*(NY+2)
def load(fn,L,NX,NY):
    P,SZ=geom(NX,NY);a=np.fromfile(fn,np.float32).reshape(3,L,NY+2,P);return a[:,:,1:NY+1,1:NX+1].copy()
def store(fn,m):
    _,L,NY,NX=m.shape;P,SZ=geom(NX,NY);a=np.zeros((3,L,NY+2,P),np.float32);a[:,:,1:NY+1,1:NX+1]=m;a.tofile(fn)
def transplant(fin,fout,L,b,NX=160,NY=72,rh=3,R=27):
    """move one daughter (centre b.x,b.y) onto the hole of a fresh film"""
    m=load(fin,L,NX,NY);m=np.roll(m,(-int(round(b['y'])),-int(round(b['x']))),(2,3))
    y,x=np.mgrid[0:NY,0:NX];r=np.hypot(x-NX//2,y-NY//2)
    far=r>R;m[0][:,far]=0;m[1][:,far]=0;m[2][:,far]=1
    n=np.sqrt((m**2).sum(0));bad=n<.5;m[2][bad]=-1;m[:]=m/np.sqrt((m**2).sum(0))
    m[:,:,r<=rh]=0;store(fout,m)
C=dict(t=6,s=2,h0=.1,every=8,NX=160,NY=72)
def copy(w,rs,seed,tag,load_=None,rc=600,T=.01):
    fin=f'/tmp/st_{tag}'
    p=slow(.1,ds=.05,dc=.06,rs=rs,rc=rc,T=T);k=dict(C)
    # the state is saved after a final zero-field settling step by re-running from the saved end state
    r=run(w,p,[(0,0,3)],relax=600 if not load_ else 300,seed=seed,load=load_,end=fin,**k)
    F=[sorted(y['b'],key=lambda b:b['x']) for y in r['final']]
    if not all(len(y)==2 for y in F): return None,fin,F,r
    return [(lab([(b[d]['hand'],b[d]['q']) for b in F[1:-1]]),F[len(F)//2][d]) for d in (0,1)],fin,F,r
if __name__=='__main__':
    def job(a):
        w,rs,s=a;tag=f'{w[1:-1]}_{rs}_{s}'.replace('+','p').replace('-','m');out=[]
        D,f,F,_=copy(w,rs,s,tag)
        if D is None: return [w,'no split']
        out.append((w[1:-1],[d[0] for d in D]))
        for i,(l,b) in enumerate(D):
            t=tag+f'_{i}';transplant(f,'/tmp/tp_'+t,len(w),b)
            E,g,G,rr=copy(w,150,s+10,t,load_='/tmp/tp_'+t)
            P=lab([(y['b'][0]['hand'],y['b'][0]['q']) for y in rr['parent'][1:-1]]) if all(y['b'] for y in rr['parent']) else '???'
            out.append((l,'on hole:',P,'->',[e[0] for e in E] if E else [len(x) for x in G]))
        return out
    J=[('++-++',60,1),('+--++',150,1),('+++-+',60,1),('+++++',40,1)]
    J=[('++-++',60,1),('++-++',150,1),('+++-+',60,1),('+++++',40,1)]
    for j,r in zip(J,pmap(job,J)): print(j,*r,sep='\n   ',flush=True)
