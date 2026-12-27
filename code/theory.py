# One-dimensional wall model of the whole stack, no fitted numbers.
# Each layer's wall spin has an angle psi_i from the wall normal. Stray fields give a coupling matrix N_ij between the
# in-plane parts and a field H_i from the up/down domains. All walls move together at speed v; the gyrotropic term gives
#   2 v = -d(sigma)/d(psi_i) for a wall moving outward at v (from dm/dt = -m x H),  sigma = D*Delta*sum_ij N_ij cos psi_i cos psi_j - pi*Delta*sum_i H_i cos psi_i .
# Solved by raising v slowly and following every angle until it runs away (Walker breakdown of that layer).
import numpy as np
D,K,t,s,L=.3,.25,6.,2.,5
def coeff(Dl,half=None,N=16384,dx=.25):
    x=(np.arange(N)-N//2)*dx;ks=2*np.pi*np.fft.rfftfreq(N,dx);k=np.abs(ks);w=half or 400.
    sech=lambda u:1/np.cosh(np.clip(u,-300,300));mz=np.tanh((np.abs(x)-w)/Dl);mx=sech((x-w)/Dl)
    kt=np.maximum(k*t,1e-12);g=(1-np.exp(-kt))/kt;S=(1-np.exp(-kt))**2/(2*kt);Mz=np.fft.rfft(mz);Mx=np.fft.rfft(mx)
    H=np.zeros(L);Nm=np.zeros((L,L))
    for i in range(L):
        for j in range(L):
            if i==j: a=1-g
            else:
                e=S*np.exp(-k*((abs(i-j)-1)*(t+s)+s));a=e
                h=-D*np.fft.irfft(1j*np.sign(ks)*(1 if i>j else -1)*e*Mz,N);H[i]+=(h*mx).sum()/mx.sum()
            Nm[i,j]=(np.fft.irfft(Mx*a,N)*mx).sum()/(mx**2).sum()
    return H,Nm
def sweep(H,Nm,Dl,word,out,vmax=.6,dv=.0005,alpha=.5):
    psi=np.array([np.pi/2 if c=='+' else -np.pi/2 for c in word]);psi[0]=.3*np.sign(psi[0]);psi[-1]=np.pi-.3 if psi[-1]>0 else -(np.pi-.3)
    vc={};s0=np.sign(np.sin(psi));rest=None
    for v in np.arange(0,vmax,dv):
        for _ in range(400 if v else 20000):
            c,q=np.cos(psi),np.sin(psi);dE=Dl*(-2*D*q*(Nm@c)+np.pi*H*q)
            psi+=.05*(-(dE)/Dl-2*(v if out else -v)/Dl)
        if rest is None: rest=(np.round(np.cos(psi),2),np.round(np.sin(psi),2))
        for i in range(1,L-1):
            if i not in vc and np.sign(np.sin(psi[i]))!=s0[i] : vc[i]=round(float(v),4)
        if len(vc)==L-2: break
    return vc,rest
if __name__=='__main__':
    for Dl in (1.9,2.2,2.5):
        for half in (17,400):
            H,Nm=coeff(Dl,half);print('width',Dl,'half',half,'H',np.round(H,3),'N0j',np.round(Nm[0],3))
            for out in (1,0): vc,rest=sweep(H,Nm,Dl,'+++++',out);print('   +++','pull' if out else 'cut','critical speed bottom,middle,top',[vc.get(i) for i in (1,2,3)],'at rest radial',rest[0],'handed',rest[1])
