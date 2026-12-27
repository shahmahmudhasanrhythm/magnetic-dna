# Evolution experiment. Every copy, heat pulse and season is an explicit spin simulation. The schedule is fixed in advance.
# One generation: (1) every bubble is copied slowly over a hole; (2) a heat pulse with the current off, so mutation is blind to the climate;
# (3) a season: current on, field raised to a set value, held for 600 units, lowered again. Bubbles that collapse are dead;
# (4) at most K survivors are kept, drawn at random.
# Usage: python3 evolution.py climate|neutral|nomutation|control|toohot SEED      (about 2.5 minutes per generation on two cores)
from chain import *
import time,random,sys,json,os,shutil
L=5;BOX=(96,96);E=dict(t=6,s=2,h0=.11,NX=96,NY=96,every=4,dt=.2,relax=0);TMP=os.environ.get('TMPDIR','/tmp')
def recentre(fin,fout,b,src,dst,rh=0,R=27):
    m=load(fin,L,*src);m=np.roll(m,(-int(round(b['y'])),-int(round(b['x']))),(2,3));NX,NY=dst
    M=np.zeros((3,L,NY,NX),np.float32);M[2]=1;cy,cx=src[1]//2,src[0]//2
    for dy in range(-R,R+1):
        for dx in range(-R,R+1):
            if dx*dx+dy*dy<=R*R and abs(dy)<src[1]//2: M[:,:,NY//2+dy,NX//2+dx]=m[:,:,cy+dy,cx+dx]
    n=np.sqrt((M**2).sum(0));bad=n<.5;M[2][bad]=-1;M/=np.sqrt((M**2).sum(0))
    y,x=np.mgrid[0:NY,0:NX]
    if rh: M[:,:,np.hypot(x-NX//2,y-NY//2)<=rh]=0
    store(fout,M)
def read(r,tag='final'): return lab([(y['b'][0]['hand'],y['b'][0]['q']) if len(y['b'])==1 else (0,0) for y in r[tag][1:-1]])
def ok(r,tag): return all(len(y['b'])==1 for y in r[tag][1:-1])
def pos(r,tag='final'): return r[tag][2]['b'][0]
def birth(a):
    f,b,seed,out=a;recentre(f,out+'_h',b,BOX,(160,72),rh=3)
    r=run('+++++',slow(.1,ds=.05,dc=.06,rs=150,rc=600,T=.01),[(0,0,3)],t=6,s=2,h0=.1,every=4,dt=.2,NX=160,NY=72,relax=200,seed=seed,load=out+'_h',end=out+'_c')
    F=[sorted(y['b'],key=lambda b:b['x']) for y in r['final']]
    if not all(len(y)==2 for y in F[1:-1]): return []
    kids=[]
    for d in (0,1): recentre(out+'_c',f'{out}_{d}',F[2][d],(160,72),BOX);kids.append((f'{out}_{d}',lab([(b[d]['hand'],b[d]['q']) for b in F[1:-1]])))
    for x in ('_h','_c'): os.remove(out+x)
    return kids
def mutate(a):
    f,Th,seed=a;ph=[(100,300,.01,[]),(20,200,Th,[]),(100,200,.2,[]),(100,300,.01,[])] if Th else [(100,600,.01,[])]
    r=run('+++++',ph,load=f,end=f+'m',seed=seed,quench=60,**E);os.remove(f)
    return (f+'m',read(r),pos(r)) if ok(r,'final') else None
def season(a):
    f,c,h,s=a
    r=run('+++++',[(200,600,.01,[(0,0,900,900,h)]),(200,300,.01,[])],wires=[(0,0,40)],cur0=0,cur=[c*1600,0],load=f,end=f+'s',seed=s,quench=60,stopdead=1,**E)
    return (f+'s',read(r),pos(r)) if ok(r,'final') else None
def evolve(name,start,sched,K=6,seed=1):
    rnd=random.Random(seed);d=f'{TMP}/evolution_{name}';shutil.rmtree(d,ignore_errors=True);os.makedirs(d);R=lambda:rnd.randrange(1,10**6);pop=[]
    for i,w in enumerate(start):
        e=dict(E);e['relax']=1000
        if i and w==start[0]: shutil.copy(f'{d}/s0',f'{d}/s{i}');pop.append((f'{d}/s{i}',w,pop[0][2]));continue
        r=run('+'+w+'+',[],R=15,quench=0,save=f'{d}/s{i}',**e);pop.append((f'{d}/s{i}',w,pos(r,'parent')))
    hist=[dict(gen=0,pop=[p[1] for p in pop])]
    for g,(c,h,Th) in enumerate(sched,1):
        B=list(pmap(birth,[(p[0],p[2],R(),f'{d}/g{g}_{i}') for i,p in enumerate(pop)]))
        kids=[(p[1],k) for p,ks in zip(pop,B) for k in ks]
        M=list(pmap(mutate,[(k[0],Th,R()) for _,k in kids]))
        S=list(pmap(lambda m:season((m[0],c,h,R())) if m else None,M))
        rec=[dict(parent=a,born=k[1],mutated=m[1] if m else None,after=x[1] if x else None) for (a,k),m,x in zip(kids,M,S)]
        new=[x for x in S if x];rnd.shuffle(new);new=new[:K]
        hist.append(dict(gen=g,current=c,field=h,heat=Th,births=rec,pop=[b[1] for b in new]));json.dump(hist,open(f'../results/evolution_{name}.json','w'))
        print(time.strftime('%H:%M'),name,g,'c',c,'h',h,' '.join(f"{x['parent']}>{x['born']}>{x['mutated']}>{x['after']}" for x in rec),'=>',[b[1] for b in new],flush=True)
        keep={b[0] for b in new}
        for q in os.listdir(d):
            if os.path.join(d,q) not in keep: os.remove(os.path.join(d,q))
        pop=new
        if not pop: print(name,'extinct',flush=True);break
if __name__=='__main__':
    n=sys.argv[1];s=int(sys.argv[2]);T=.34;LV=json.loads(sys.argv[3]) if len(sys.argv)>3 else [.110,.110,.111,.111,.112,.113,.114,.115,.115]
    if n=='climate': evolve(f'climate{s}',['---']*6,[(.001,h,T) for h in LV]+[(-.001,h,T) for h in LV],seed=s)
    if n=='neutral': evolve(f'neutral{s}',['---']*6,[(0,min(h,.112),T) for h in LV],seed=s)
    if n=='nomutation': evolve(f'nomutation{s}',['---']*6,[(.001,h,0) for h in LV],seed=s)
    if n=='toohot': evolve(f'toohot{s}',['+++']*6,[(.001,.115,.42)]*6,seed=s)
    if n=='control': evolve(f'control{s}',['+++']*6,[(.001,.115,T)]*6,seed=s)
