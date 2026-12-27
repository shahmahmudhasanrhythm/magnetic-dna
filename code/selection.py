# Selection by a current through the stack.
#   python3 selection.py ladder     field at which each word collapses, with no current and with a current
#   python3 selection.py prepare    the same for three starting sizes and both current directions
#   python3 selection.py fine       who survives a season on a mesh twice as fine
from evolution import *
import itertools
W3=[''.join(x) for x in itertools.product('+-',repeat=3)]
def collapse(a,h0=.112,h1=.125,n=26,dur=80):
    w,c,seed,R,relax=a;B=c*2500;ph=[(dur,0,.01,[(0,0,900,900,h0+(h1-h0)*(i+1)/n)]) for i in range(n)]
    r=run('+'+w+'+',ph,wires=[(0,0,50)],cur0=B,cur=[B]*n,relax=relax,h0=.11,seed=seed,t=6,s=2,NX=128,NY=128,every=4,dt=.2,R=R,quench=0)
    for i in range(n):
        if not all(y['b'] for y in r[f'phase{i+1}'][1:-1]): return round(h0+(h1-h0)*(i+1)/n,5)
def survives(a):
    w,c,h,sc=a;F=dict(E);F.update(SC=sc,relax=700)
    r=run('+'+w+'+',[(200,600,.01,[(0,0,900,900,h)]),(150,150,.01,[])],wires=[(0,0,40)],cur0=0,cur=[c*1600,0],R=15,seed=5,quench=20,stopdead=1,**F)
    return bool(ok(r,'final'))
if __name__=='__main__':
    m=sys.argv[1]
    if m=='ladder': f,J=collapse,[(w,c,1,15,1000) for c in (0,.001) for w in W3]
    if m=='prepare': f,J=collapse,[(w,c,s,R,rx) for c in (.001,-.001) for w in ('+++','+-+','--+','---') for s,R,rx in ((1,15,600),(2,12,300),(3,18,200))]
    if m=='fine': f,J=survives,[(w,.001,h,2) for h in (.113,.115) for w in ('+++','++-','+--','---')]+[('---',-.001,.115,2),('+++',-.001,.113,2)]
    out=[]
    for j,r in zip(J,pmap(f,J)): print(j,r,flush=True);out.append((j,r))
    json.dump(out,open(f'../results/selection_{m}.json','w'))
