# Independent check with magnum.np (Bruckner et al., Sci. Rep. 13, 12054 (2023)): full 3D micromagnetics, garnet-like SI parameters.
import sys,json,time,torch,math
torch.set_default_dtype(torch.float32);torch.set_num_threads(int(sys.argv[4]) if len(sys.argv)>4 else 2)
from magnumnp import *
torch.set_default_dtype(torch.float32)
word=sys.argv[1]; hole=float(sys.argv[2]); tag=sys.argv[3]
A=3.7e-12;Ms=1.3e5;mu0=4e-7*math.pi;g=1.7609e11
a=math.sqrt(.3*2*A/(mu0*Ms**2)); Ku=.5*A/a**2; tu=.3/(g*mu0*Ms); hu=Ms/.3
NX,NY=96,96; L=len(word); nz=3*L+(L-1)          # layer = 3 cells of 2a, spacer = 1 cell of 2a
mesh=Mesh((NX,NY,nz),(a,a,2*a),pbc=(2,2,0))
state=State(mesh)
X=(torch.arange(NX)-NX/2)[:,None,None];Y=(torch.arange(NY)-NY/2)[None,:,None]
r=torch.sqrt(X**2+Y**2.)
lay=torch.tensor([(k//4 if k%4<3 else -1) for k in range(nz)])
mag=(lay>=0)[None,None,:].expand(NX,NY,nz)&~((r<=hole)&(hole>0))
f=mag.to(torch.get_default_dtype()).unsqueeze(-1)
state.material={"Ms":Ms*f,"A":A*f,"Ku":Ku*f,"Ku_axis":[0,0,1],"alpha":.5}
sg=torch.tensor([1. if (l>=0 and word[l]=='+') else -1. for l in lay])[None,None,:]
R=15.;th=torch.where(r<2*R,math.pi*(1-r/(2*R)),torch.zeros_like(r));ph=torch.atan2(Y.expand(NX,NY,1)*1.,X.expand(NX,NY,1)*1.)
P=ph+sg*math.pi/2; m=torch.stack([torch.sin(th)*torch.cos(P),torch.sin(th)*torch.sin(P),(torch.cos(th)*torch.ones_like(P))],-1)
state.m=torch.where(f>0,m,torch.zeros_like(m)).to(torch.get_default_dtype())
h0=.11
cc=float(sys.argv[5]);hs=float(sys.argv[6])
ox=(-Y*1.).expand(NX,NY,1)[:,:,0];oy=(X*1.).expand(NX,NY,1)[:,:,0];rr_=torch.sqrt(ox**2+oy**2).clamp(min=1e-3);sc_=torch.where(rr_>40,1600/rr_**2,torch.ones_like(rr_))*cc
# finite number of periodic images: measure the missing demagnetising field of a uniform film and compensate it
_dem=DemagField();_m=state.m.clone();state.m=torch.where(f>0,torch.tensor([0.,0.,1.]).expand_as(_m),torch.zeros_like(_m))
_h=_dem.h(state)[...,2]/Ms;_c=(X[:,:,0].abs()<50)&(Y[:,:,0].abs()<30);_g=(mag[:,:,1]&_c&(r[:,:,0]>12))
dh=.3*float(1+torch.stack([_h[:,:,4*l+1][_g].mean() for l in range(L)]).mean());print('field compensation',dh,flush=True);state.m=_m
def fmap(gs):
    return torch.full((NX,NY),gs if gs else h0)
cur=fmap([]);src=cur.clone();dst=cur.clone();t0=0;ramp=1;con=[0.,0.]
def hext(state):
    s=min(1.,max(0.,(float(state.t)/tu-t0)/ramp)); v=src+s*(dst-src)
    H=torch.zeros(NX,NY,nz,3);H[...,2]=((v-dh)*hu)[:,:,None]
    k=con[0]+s*(con[1]-con[0]);H[...,0]=(k*ox*sc_*hu)[:,:,None];H[...,1]=(k*oy*sc_*hu)[:,:,None];return H
llg=LLGSolver([_dem,ExchangeField(),UniaxialAnisotropyField(),ExternalField(hext)],compile_rhs=False)
def report():
    out=[]
    for l in range(L):
        mm=state.m[:,:,4*l+1,:];s=''
        row=[]
        for side in (0,1):
            half=mm[:NX//2] if side==0 else mm[NX//2:];xs=X[:NX//2,:,0] if side==0 else X[NX//2:,:,0]
            neg=(half[...,2]<0).float();A_=neg.sum().item()
            if A_<20: row.append(None);continue
            cx=(neg*xs).sum().item()/A_;cy=(neg*Y[:,:,0]).sum().item()/A_
            dx=X[:,:,0]-cx;dy=Y[:,:,0]-cy;rr=torch.sqrt(dx**2+dy**2)+1e-6;w=(rr<20).float()
            mx,my=mm[...,0],mm[...,1];ch=(w*(dx*my-dy*mx)/rr).sum().item();n=(w*torch.sqrt(mx**2+my**2)).sum().item()
            row.append(dict(x=round(cx,1),y=round(cy,1),A=int(A_),hand=round(ch/n,3)))
        out.append(row)
    return out
def run(T):
    global t0
    n=max(1,int(T//50))
    for i in range(n): llg.step(state,T/n*tu)
import numpy as np
def size(): return [int((state.m[:,:,4*l+1,2]<0).sum()) for l in range(L)]
def hand():
    o=[]
    for l in range(L):
        mm=state.m[:,:,4*l+1,:];w=((X[:,:,0]**2+Y[:,:,0]**2)<900).float();rr=torch.sqrt(X[:,:,0]**2+Y[:,:,0]**2.)+1e-6
        o.append(round(float((w*(X[:,:,0]*mm[...,1]-Y[:,:,0]*mm[...,0])/rr).sum()/(w*torch.sqrt(mm[...,0]**2+mm[...,1]**2)).sum()),2))
    return o
print(word,'current',cc,'season field',hs);run(500);print('settled size',size(),'handed',hand(),flush=True)
src=fmap(None);dst=fmap(hs);t0=float(state.t)/tu;ramp=200;con=[0.,1.]
for i in range(14):
    run(100);print('time',(i+1)*100,'size',size(),'handed',hand(),flush=True)
    if min(size()[1:-1])==0: print('collapsed');break
else: print('survived')
