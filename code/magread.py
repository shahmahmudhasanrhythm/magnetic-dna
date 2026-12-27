import torch,numpy as np,math
m=torch.load('../results/independent_hole.pt').float().numpy() # NX,NY,nz,3
from scipy import ndimage
def q(v):
    a=v;b=np.roll(v,-1,0);c=np.roll(b,-1,1);d=np.roll(v,-1,1)
    def t(x,y,z): return 2*np.arctan2((x*np.cross(y,z)).sum(-1),1+(x*y).sum(-1)+(y*z).sum(-1)+(z*x).sum(-1))
    return (t(a,b,c)+t(a,c,d))/(4*math.pi)
for k in range(m.shape[2]):
    v=m[:,:,k]
    if abs(v).sum()==0: continue
    L,n=ndimage.label(v[...,2]<0);Q=q(v);o=[]
    for i in range(1,n+1):
        I=np.argwhere(L==i)
        if len(I)<20: continue
        cx,cy=I.mean(0);X,Y=np.mgrid[0:v.shape[0],0:v.shape[1]];dx,dy=X-cx,Y-cy;r=np.hypot(dx,dy)+1e-6;w=r<20
        o.append((round(cx-80,1),round(cy-36,1),len(I),'hand %.2f'%((w*(dx*v[...,1]-dy*v[...,0])/r).sum()/(w*np.hypot(v[...,0],v[...,1])).sum()),'q %.2f'%Q[w].sum()))
    print('layer',k//4,'sub',k%4,'Q %.2f'%Q.sum(),o)
