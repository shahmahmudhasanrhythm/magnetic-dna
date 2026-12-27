# Direct measurement of the critical speeds: the two walls of a long straight domain are moved at constant speed v.
# A layer has broken down when the handed part of its wall changes sign (all layers start as +).
import subprocess,os,json,sys
HERE=os.path.dirname(os.path.abspath(__file__));BIN=HERE+'/'+'stack'
lo,hi=-.10,.32
def call(ph,**p):
    s='word +++++\n'+''.join(f'{k} {v}\n' for k,v in p.items())+''.join('phase %g %g %g 1 0 0 %g 900 %g\n'%(a,b,T,W,lo) for a,b,T,W in ph)
    o=subprocess.run([BIN],input=s,capture_output=True,text=True).stdout
    return [list(map(float,l.split()[1:])) for l in o.splitlines() if l.startswith('W')]
base=dict(t=6,s=2,h0=hi,NX=256,NY=16,dt=.2,every=4,relax=0,quench=0)
def settle(W,seed):
    f=f'/tmp/st1_{W}_{seed}';r=call([(0,600,0,W)],alpha=8,stripe=W,seed=seed,end=f,**dict(base,dt=.05,every=8));r=call([(0,300,.01,W)],alpha=.5,stripe=W,seed=seed,load=f,end=f+'b',**base);return f+'b',r[-1]
def go(a):
    v,out,seed=a;W0,sg=(30,1) if out else (80,-1);f,_=settle(W0,seed);ph=[(0,60,.01,W0)];W=W0
    for i in range(50): W+=sg;ph.append((round(1/(v*min(1,(i+1)/8)),3),0,.01,W))
    R=call(ph,alpha=.5,stripe=W0,seed=seed,load=f,**base);res=[]
    for l in (1,2,3):
        k=next((i for i,r in enumerate(R) if r[3*l]<0),None);res.append(None if k is None else k)
    return res,[round(R[25][3*l],2) for l in (1,2,3)],[R[-1][3*l+2] for l in (1,2,3)]
if __name__=='__main__':
    print('settled',[ (round(settle(W,1)[1][3*l],2),round(settle(W,1)[1][3*l+1],2)) for W in (30,) for l in range(5)])
    V=[.02,.03,.035,.04,.045,.05,.06,.07,.08,.09,.1,.11,.12,.14,.16,.18,.2,.22,.24,.27,.3];out=[]
    for o in (1,0):
        for v in V: r=go((v,o,1));print('pull' if o else 'cut',v,'step at which bottom,middle,top broke',r[0],'mid-run',r[1],'end x',r[2],flush=True);out.append((v,o,r))
    json.dump(out,open('../results/wall_speeds.json','w'))
