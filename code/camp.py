from proto import *
import sys,json,itertools
BASE=dict(ds=.05,dc=.06,rs=150,rc=600,T=.01)
def score(r,w):
    """each inner letter in each daughter: 1 right, 0 lost/unclear, -1 flipped"""
    F=r['final'];out=[]
    two=all(len(y['b'])==2 for y in F)
    if not two: return dict(two=False,letters=None,n=[len(y['b']) for y in F])
    for d in (0,1): out.append([ (1 if abs(b['hand'])>.8 and abs(b['q']+1)<.1 and (b['hand']>0)==(w[i]=='+') else -1 if abs(b['hand'])>.8 and abs(b['q']+1)<.1 else 0) for i in range(1,len(w)-1) for b in [sorted(F[i]['b'],key=lambda b:b['x'])[d]]])
    P=r['parent'];pok=[P[i]['b'][0]['hand']*(1 if w[i]=='+' else -1)>.8 if P[i]['b'] else False for i in range(1,len(w)-1)]
    return dict(two=True,letters=out,parent_ok=pok)
def one(j):
    j=dict(j);w=j['w'];p=dict(BASE);p.update({k:j[k] for k in BASE if k in j});rh=j.get('hole',3)
    s=dict(t=6,s=2,h0=.1,relax=600,every=8,NX=160,NY=72,SC=1,seed=1,alpha=.5);s.update({k:j[k] for k in j if k not in BASE and k not in ('w','hole','exp')})
    s['dt']=s.get('dt',.1 if s['SC']<1.5 else .2)
    r=run(w,slow(s['h0'],**p),[(0,0,rh)] if rh else [],**s);return dict(j,**score(r,w),hands=[[b['hand'] for b in sorted(y['b'],key=lambda b:b['x'])] for y in r['final']])
if __name__=='__main__':
    E={}
    W=['+'+''.join(x)+'+' for x in itertools.product('+-',repeat=3)]
    E['words']=[dict(w=w,seed=s) for s in (1,2,3) for w in W]
    E['speed']=[dict(w='++-++',rs=rs,seed=s) for rs in (15,30,60,100,250) for s in (1,2,3)]
    E['cut']=[dict(w='++-++',rc=rc,seed=s) for rc in (75,150,300) for s in (1,2,3)]
    E['hole']=[dict(w='++-++',hole=h,seed=s) for h in (0,1,2,4,5,6) for s in (1,2)]
    E['alpha']=[dict(w='++-++',alpha=a,seed=s) for a in (.05,.1,.2) for s in (1,2,3)]
    E['temp']=[dict(w='++-++',T=T,seed=s) for T in (.03,.1) for s in (1,2,3)]
    E['fine']=[dict(w=w,SC=2,seed=1) for w in ('+++++','++-++','+--++','+-+-+')]
    for e in sys.argv[1:]:
        with open(f'../results/{e}.jsonl','w') as f:
            for r in pmap(one,[dict(x,exp=e) for x in E[e]]): f.write(json.dumps(r)+'\n');f.flush()
