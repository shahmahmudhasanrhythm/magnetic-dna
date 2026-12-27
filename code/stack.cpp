// Micromagnetic model of a stack of thin magnetic layers with full stray-field coupling and optional through-holes.
// Units: exchange J=1, base cell a=1, spin length 1, time 1/(gamma J). SC refines the mesh at fixed physics.
// Reads a job from stdin: key value lines, then "phase ramp hold ngate" followed by gates "xc yc W H value".
// Build: g++ -O3 -march=native -ffast-math -DPOCKETFFT_NO_MULTITHREADING stack.cpp -o stack
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>
#include <map>
#include <array>
#include <complex>
#include <iostream>
#include "pocketfft_hdronly.h"
typedef std::complex<float> cf; typedef std::vector<float> vf;
static int N,M,L,P,SZ; // P = padded row length, SZ = padded layer size
static float SC=1,K=.25f,D=.3f,al=.5f,T=0,dt=.1f,h0=.09f,tl=20,sp=0,Jz=0,hx0=0;
static vf n[3],k1[3],k2[3],m2[3],H[3],hd[3],hz,mask,rx; static bool stray=true;static vf ux,uy;static float Iw=0;static std::vector<float> lcur; static int every=4;
static inline int I(int l,int y,int x){return l*SZ+(y+1)*P+x+1;}
static uint32_t rs[4][16];
static void seedr(uint64_t s){uint64_t z=s*0x9E3779B97F4A7C15ULL+1;for(int i=0;i<4;i++)for(int j=0;j<16;j++){z+=0x9E3779B97F4A7C15ULL;uint64_t q=z;q=(q^(q>>30))*0xBF58476D1CE4E5B9ULL;q=(q^(q>>27))*0x94D049BB133111EBULL;rs[i][j]=(uint32_t)(q>>32)|1;}}
static void noise(float*o,int c,float sg){ // uniform variates with unit variance: enough for weak convergence of the Langevin scheme
 sg*=sqrtf(12.f)/4294967296.f;for(int i=0;i+16<=c;i+=16){uint32_t r[16];for(int j=0;j<16;j++){r[j]=rs[0][j]+rs[3][j];uint32_t t=rs[1][j]<<9;rs[2][j]^=rs[0][j];rs[3][j]^=rs[1][j];rs[1][j]^=rs[2][j];rs[0][j]^=rs[3][j];rs[2][j]^=t;rs[3][j]=(rs[3][j]<<11)|(rs[3][j]>>21);}
  for(int j=0;j<16;j++)o[i+j]=sg*(float)(int32_t)r[j];}}
static void ghost(vf*a){for(int c=0;c<3;c++)for(int l=0;l<L;l++){float*b=a[c].data()+l*SZ;for(int y=1;y<=M;y++){b[y*P]=b[y*P+N];b[y*P+N+1]=b[y*P+1];}memcpy(b,b+M*P,P*4);memcpy(b+(M+1)*P,b+P,P*4);}}
// ---- stray field: exact for layers uniform through their thickness ----
static std::vector<cf> X; static vf kx_,ky_,kk,gs,sk; static int NC;
static void stray_init(){NC=N/2+1;X.resize((size_t)3*L*M*NC);kx_.resize(M*NC);ky_=kk=gs=sk=kx_;float t=tl*SC;for(int j=0;j<M;j++)for(int i=0;i<NC;i++){int p=j*NC+i;float kx=6.2831853f*i/N,ky=6.2831853f*(j<=M/2?j:j-M)/M,k=sqrtf(kx*kx+ky*ky);kk[p]=k;kx_[p]=k>0?kx/k:0;ky_[p]=k>0?ky/k:0;if(i==N/2)kx_[p]=0;if(j==M/2)ky_[p]=0;double kt=k*t;gs[p]=k>0?(1-exp(-kt))/kt:1;sk[p]=k>0?(1-exp(-kt))*(1-exp(-kt))/(2*kt):0;}}
// sk*exp(-k*gap) with gap = face-to-face distance; equals 2 sinh^2(kt/2)/(kt) * exp(-k*centre distance)
static std::vector<vf> ex;
static void strayfield(vf*a){int A=N*M,B=M*NC;pocketfft::shape_t sh{(size_t)M,(size_t)N},ax{0,1};pocketfft::stride_t sr{(long)(4*P),4},sc{(long)(8*NC),8};
 if(ex.empty())for(int d=1;d<L;d++){vf e(B);float gap=((d-1)*(tl+sp)+sp)*SC;for(int p=0;p<B;p++)e[p]=sk[p]*expf(-kk[p]*gap);ex.push_back(e);}
 for(int l=0;l<L;l++)for(int c=0;c<3;c++)pocketfft::r2c(sh,sr,sc,ax,true,a[c].data()+I(l,0,0),X.data()+(l*3+c)*B,1.f);
 static std::vector<cf> Y;Y.assign(X.size(),cf(0,0));float f=-D/A;
 for(int l=0;l<L;l++){cf*xl=X.data()+l*3*B,*yl=Y.data()+l*3*B;
  for(int p=0;p<B;p++){cf q=kx_[p]*xl[p]+ky_[p]*xl[B+p];cf ip=q*(1-gs[p]),z=xl[2*B+p]*gs[p];yl[p]+=ip*kx_[p];yl[B+p]+=ip*ky_[p];yl[2*B+p]+=z;}
  for(int j=0;j<L;j++)if(j!=l){const float*e=ex[abs(l-j)-1].data();cf*xj=X.data()+j*3*B;float sg=l>j?1.f:-1.f; // layer l above j: sg=+1
   for(int p=0;p<B;p++){float w=e[p];if(w<1e-7f)continue;float qr=kx_[p]*xj[p].real()+ky_[p]*xj[B+p].real(),qi=kx_[p]*xj[p].imag()+ky_[p]*xj[B+p].imag();float zr=xj[2*B+p].real(),zi=xj[2*B+p].imag();
    // potential above: amplitude (m_z - sg*i q)*w ; H_z = +D amp, H_par = -i sg kh amp ... with overall minus in f
    float ar=zr+sg*qi,ai=zi-sg*qr; // amp = mz - i*sg*q
    yl[2*B+p]-=cf(ar*w,ai*w);          // H_z = +D*w*amp
    float br=-sg*ai*w,bi=sg*ar*w;      // i*sg*amp
    yl[p]+=cf(br*kx_[p],bi*kx_[p]);yl[B+p]+=cf(br*ky_[p],bi*ky_[p]);}}} // H_par = -D*kh*i*sg*w*amp
 for(auto&v:Y)v*=f;
 for(int l=0;l<L;l++)for(int c=0;c<3;c++)pocketfft::c2r(sh,sc,sr,ax,false,Y.data()+(l*3+c)*B,hd[c].data()+I(l,0,0),1.f);}
static vf nz[3];static void field(vf*a){ghost(a);for(int c=0;c<3;c++)for(int l=0;l<L;l++)for(int y=0;y<M;y++){const float*b=a[c].data()+I(l,y,0),*d=hd[c].data()+I(l,y,0),*u=l?b-SZ:nullptr,*w=l<L-1?b+SZ:nullptr;float*h=H[c].data()+I(l,y,0);const float*z=hz.data()+I(0,y,0);
  const float*nn=nz[c].data()+I(l,y,0);if(T>0)for(int x=0;x<N;x++)h[x]=b[x+1]+b[x-1]+b[x+P]+b[x-P]+d[x]+nn[x];else for(int x=0;x<N;x++)h[x]=b[x+1]+b[x-1]+b[x+P]+b[x-P]+d[x];if(c==2){float k=2*K;for(int x=0;x<N;x++)h[x]+=k*b[x]+z[x];}if(c==0&&hx0!=0)for(int x=0;x<N;x++)h[x]+=hx0;if(c<2&&Iw!=0){const float*q=(c?uy:ux).data()+I(0,y,0);float q0=Iw*lcur[l];for(int x=0;x<N;x++)h[x]+=q0*q[x];}if(Jz!=0){if(u)for(int x=0;x<N;x++)h[x]+=Jz*u[x];if(w)for(int x=0;x<N;x++)h[x]+=Jz*w[x];}}}
static void rhs(vf*a,vf*d){float g=-1/(1+al*al),A=al;for(int l=0;l<L;l++)for(int y=0;y<M;y++){int s=I(l,y,0);const float*X=a[0].data()+s,*Y=a[1].data()+s,*Z=a[2].data()+s,*hx=H[0].data()+s,*hy=H[1].data()+s,*h=H[2].data()+s;float*p=d[0].data()+s,*q=d[1].data()+s,*r=d[2].data()+s;
  #pragma GCC ivdep
  for(int x=0;x<N;x++){float cx=Y[x]*h[x]-Z[x]*hy[x],cy=Z[x]*hx[x]-X[x]*h[x],cz=X[x]*hy[x]-Y[x]*hx[x];p[x]=g*(cx+A*(Y[x]*cz-Z[x]*cy));q[x]=g*(cy+A*(Z[x]*cx-X[x]*cz));r[x]=g*(cz+A*(X[x]*cy-Y[x]*cx));}}}
static long tick=0;
static void addnoise(){if(T<=0)return;for(int c=0;c<3;c++)for(size_t i=0;i<H[c].size();i++)H[c][i]+=nz[c][i];}
static void step(){if(stray&&tick++%every==0)strayfield(n);if(T>0){float s=sqrtf(2*al*T/dt);for(int c=0;c<3;c++){noise(nz[c].data(),nz[c].size(),s);}}
 field(n);rhs(n,k1);size_t V=n[0].size();
 {float*a=n[0].data(),*b=n[1].data(),*c=n[2].data(),*p=k1[0].data(),*q=k1[1].data(),*r=k1[2].data(),*u=m2[0].data(),*v=m2[1].data(),*w=m2[2].data();
  #pragma GCC ivdep
  for(size_t i=0;i<V;i++){float x=a[i]+dt*p[i],y=b[i]+dt*q[i],z=c[i]+dt*r[i],s=1/sqrtf(x*x+y*y+z*z+1e-20f);u[i]=x*s;v[i]=y*s;w[i]=z*s;}}
 field(m2);rhs(m2,k2);
 {float*a=n[0].data(),*b=n[1].data(),*c=n[2].data(),*p=k1[0].data(),*q=k1[1].data(),*r=k1[2].data(),*u=k2[0].data(),*v=k2[1].data(),*w=k2[2].data(),h=.5f*dt;
  #pragma GCC ivdep
  for(size_t i=0;i<V;i++){float x=a[i]+h*(p[i]+u[i]),y=b[i]+h*(q[i]+v[i]),z=c[i]+h*(r[i]+w[i]),s=1/sqrtf(x*x+y*y+z*z+1e-20f);a[i]=x*s;b[i]=y*s;c[i]=z*s;}}}
static double energy(){strayfield(n);ghost(n);double E=0;for(int l=0;l<L;l++)for(int y=0;y<M;y++)for(int x=0;x<N;x++){int i=I(l,y,x);if(mask[I(0,y,x)]==0)continue;double e=0;for(int c=0;c<3;c++){float d=n[c][i+1]-n[c][i],g=n[c][i+P]-n[c][i];if(mask[I(0,y,(x+1)%N)]>0)e+=.5*d*d;if(mask[I(0,(y+1)%M,x)]>0)e+=.5*g*g;e-=.5*hd[c][i]*n[c][i];}e+=K*(1-n[2][i]*n[2][i])-hz[I(0,y,x)]*n[2][i]-Iw*lcur[l]*(ux[I(0,y,x)]*n[0][i]+uy[I(0,y,x)]*n[1][i]);E+=e;}return E;}
static double dens(int l,int y,int x){int q[4]={I(l,y,x),I(l,y,(x+1)%N),I(l,(y+1)%M,(x+1)%N),I(l,(y+1)%M,x)};int t[2][3]={{0,1,2},{0,2,3}};double Q=0;for(int k=0;k<2;k++){double v[3][3];for(int j=0;j<3;j++)for(int e=0;e<3;e++)v[j][e]=n[e][q[t[k][j]]];double tr=v[0][0]*(v[1][1]*v[2][2]-v[1][2]*v[2][1])-v[0][1]*(v[1][0]*v[2][2]-v[1][2]*v[2][0])+v[0][2]*(v[1][0]*v[2][1]-v[1][1]*v[2][0]);double a=0,b=0,c=0;for(int e=0;e<3;e++){a+=v[0][e]*v[1][e];b+=v[1][e]*v[2][e];c+=v[2][e]*v[0][e];}Q+=2*atan2(tr,1+a+b+c);}return Q/(4*M_PI);}
static void report(const char*tag){printf("@%s\n",tag);std::vector<int> lab(N*M),st;for(int l=0;l<L;l++){std::fill(lab.begin(),lab.end(),-1);int nb=0;double QT=0;for(int y=0;y<M;y++)for(int x=0;x<N;x++)QT+=dens(l,y,x);printf("L%d Q %.2f",l,QT);
  for(int p=0;p<N*M;p++)if(lab[p]<0&&n[2][I(l,p/N,p%N)]<0){st.assign(1,p);lab[p]=nb;double sx=0,sy=0;int c=0,x0=p%N,y0=p/N;while(!st.empty()){int q=st.back();st.pop_back();int x=q%N,y=q/N,dx=x-x0,dy=y-y0;if(dx>N/2)dx-=N;if(dx<-N/2)dx+=N;if(dy>M/2)dy-=M;if(dy<-M/2)dy+=M;sx+=dx;sy+=dy;c++;int nn[4]={y*N+(x+1)%N,y*N+(x+N-1)%N,((y+1)%M)*N+x,((y+M-1)%M)*N+x};for(int r:nn)if(lab[r]<0&&n[2][I(l,r/N,r%N)]<0){lab[r]=nb;st.push_back(r);}}
    nb++;if(c<20*SC*SC)continue;double cx=x0+sx/c,cy=y0+sy/c,ch=0,ra=0,w=0,q=0;int R=(int)(20*SC);for(int dy=-R;dy<=R;dy++)for(int dx=-R;dx<=R;dx++){int xi=((int)lround(cx)+dx+4*N)%N,yi=((int)lround(cy)+dy+4*M)%M;double X_=dx+lround(cx)-cx,Y_=dy+lround(cy)-cy,r=sqrt(X_*X_+Y_*Y_);if(r<.5||r>R)continue;int i=I(l,yi,xi);double a=n[0][i],b=n[1][i];ch+=(X_*b-Y_*a)/r;ra+=(X_*a+Y_*b)/r;w+=sqrt(a*a+b*b);q+=dens(l,yi,xi);}
    printf(" | x %.1f y %.1f size %.0f hand %.2f rad %.2f q %.2f",(fmod(cx+N,N)-N/2)/SC,(fmod(cy+M,M)-M/2)/SC,c/(SC*SC),ch/w,ra/w,q);}printf("\n");}fflush(stdout);}
static void ppm(const std::string&f){FILE*o=fopen(f.c_str(),"wb");int cols=L>1?2:1,rows=(L+cols-1)/cols;std::vector<unsigned char> im(3*N*cols*M*rows,255);for(int l=0;l<L;l++)for(int y=0;y<M;y++)for(int x=0;x<N;x++){int i=I(l,y,x);unsigned char*c=&im[3*(((l/cols)*M+M-1-y)*N*cols+(l%cols)*N+x)];if(mask[I(0,y,x)]==0){c[0]=c[1]=c[2]=128;continue;}float r=.5f*(1+n[2][i]),hx=n[0][i],hy=n[1][i],ip=sqrtf(hx*hx+hy*hy),a=atan2f(hy,hx);for(int k=0;k<3;k++)c[k]=(unsigned char)(255*(r*(1-ip)+ip*(.5f+.5f*cosf(a-2.094f*k))));}fprintf(o,"P6\n%d %d\n255\n",N*cols,M*rows);fwrite(im.data(),1,im.size(),o);fclose(o);}
struct Gate{float x,y,W,H,v;};struct Phase{float ramp,hold,T;std::vector<Gate> g;};
int main(){std::map<std::string,float> p;std::string k,word="+",out="",fsave="",fload="",fend="";std::vector<Phase> ph;std::vector<std::array<float,3>> holes,wires;std::vector<float> curs;std::vector<std::array<float,2>> par;
 while(std::cin>>k){if(k=="word")std::cin>>word;else if(k=="out")std::cin>>out;else if(k=="save")std::cin>>fsave;else if(k=="end")std::cin>>fend;else if(k=="load")std::cin>>fload;else if(k=="wire"){float a,b,c;std::cin>>a>>b>>c;wires.push_back({a,b,c});}else if(k=="cur"){int c;std::cin>>c;curs.resize(c);for(auto&v:curs)std::cin>>v;}else if(k=="lcur"){int c;std::cin>>c;lcur.resize(c);for(auto&v:lcur)std::cin>>v;}else if(k=="hole"){float a,b,c;std::cin>>a>>b>>c;holes.push_back({a,b,c});}else if(k=="parent"){float a,b;std::cin>>a>>b;par.push_back({a,b});}else if(k=="phase"){Phase q;int c;std::cin>>q.ramp>>q.hold>>q.T>>c;while(c--){Gate g;std::cin>>g.x>>g.y>>g.W>>g.H>>g.v;q.g.push_back(g);}ph.push_back(q);}else std::cin>>p[k];}
 auto G=[&](const char*s,float d){return p.count(s)?p[s]:d;};SC=G("SC",1);N=(int)lround(G("NX",144)*SC);M=(int)lround(G("NY",64)*SC);N+=N%2;M+=M%2;L=word.size();P=N+2;while(P%16)P++;SZ=P*(M+2);
 float s2=SC*SC;K=G("K",.25)/s2;D=G("D",.3)/s2;h0=G("h0",.09)/s2;hx0=G("hx",0)/s2;al=G("alpha",.5);dt=G("dt",.1);tl=G("t",20);sp=G("s",0);Jz=G("Jz",0)/s2;stray=G("stray",1)>0;every=(int)G("every",4);seedr((uint64_t)G("seed",1));float R=G("R",8)*SC;
 for(int c=0;c<3;c++)for(vf*v:{&n[c],&k1[c],&k2[c],&m2[c],&H[c],&hd[c],&nz[c]})v->assign((size_t)L*SZ,0.f);hz.assign(SZ,h0);mask.assign(SZ,1.f);stray_init();if(par.empty())par.push_back({0,0});
 for(auto&h:holes)for(int y=0;y<M;y++)for(int x=0;x<N;x++){float a=x-N/2-h[0]*SC,b=y-M/2-h[1]*SC;if(a*a+b*b<=h[2]*h[2]*s2)mask[I(0,y,x)]=0;}
 for(int l=0;l<L;l++)for(int y=0;y<M;y++)for(int x=0;x<N;x++){int i=I(l,y,x);float g=word[l]=='+'?1.5707963f:word[l]=='-'?-1.5707963f:0;n[0][i]=n[1][i]=0;n[2][i]=1;if(word[l]!='0')for(auto&q:par){float a=x-N/2-q[0]*SC,b=y-M/2-q[1]*SC;a-=N*rintf(a/N);b-=M*rintf(b/M);float r=sqrtf(a*a+b*b);if(r<2*R){float th=M_PI*(1-r/(2*R)),f=atan2f(b,a)+g;if(word[l]=='x')f=0;if(word[l]=='X')f=3.14159265f;if(word[l]=='y')f=1.5707963f;if(word[l]=='Y')f=-1.5707963f;n[0][i]=sinf(th)*cosf(f);n[1][i]=sinf(th)*sinf(f);n[2][i]=cosf(th);}}if(G("stripe",0)>0){float a=(x-N/2)/SC,w=G("stripe",0),th=2*atanf(expf((w-fabsf(a))/2.2f)),sg=(a>0?1.f:-1.f)*(word[l]=='+'?1.f:-1.f);n[0][i]=0;n[1][i]=sg*sinf(th);n[2][i]=cosf(th);}if(mask[I(0,y,x)]==0)n[0][i]=n[1][i]=n[2][i]=0;}
 if(fload!=""){FILE*f=fopen(fload.c_str(),"rb");for(int c=0;c<3;c++)if(fread(n[c].data(),4,n[c].size(),f)!=n[c].size()){fprintf(stderr,"bad load\n");return 1;}fclose(f);}
 lcur.resize(L,1.f);ux.assign(SZ,0.f);uy=ux;for(auto&w:wires)for(int y=0;y<M;y++)for(int x=0;x<N;x++){float a=x-N/2-w[0]*SC,b=y-M/2-w[1]*SC;a-=N*rintf(a/N);b-=M*rintf(b/M);float r=sqrtf(a*a+b*b)/SC;if(r<1e-3)continue;float h=(r>w[2]?1/r:r/(w[2]*w[2]))/s2;ux[I(0,y,x)]-=h*b/SC/r;uy[I(0,y,x)]+=h*a/SC/r;}
 Iw=G("cur0",0);
 T=0;for(int t=0;t<(int)(G("relax",400)*s2/dt);t++)step();if(fsave!=""){FILE*f=fopen(fsave.c_str(),"wb");for(int c=0;c<3;c++)fwrite(n[c].data(),4,n[c].size(),f);fclose(f);}report("parent");printf("E %.4f\n",energy());if(out!="")ppm(out+"_0.ppm");
 vf cur=hz,from,to(SZ);int pi=0;float T0=0;float c0=Iw;for(auto&q:ph){from=hz;float c1=pi<(int)curs.size()?curs[pi]:c0;for(int y=0;y<M;y++)for(int x=0;x<N;x++){float v=h0+G("gx",0)/(s2*SC)*(x-N/2);for(auto&g:q.g){float a=fabsf(x-N/2-g.x*SC),b=fabsf(y-M/2-g.y*SC);float w=.25f*(1-tanhf((a-g.W*SC)/(3*SC)))*(1-tanhf((b-g.H*SC)/(3*SC)));v+=w*(g.v/s2-v);}to[I(0,y,x)]=v;}
  int nr=(int)(q.ramp*s2/dt),nh=(int)(q.hold*s2/dt);for(int t=0;t<nr+nh;t++){if(t<=nr&&t%5==0){float f=nr?fminf(1.f,(float)t/nr):1.f;for(int i=0;i<SZ;i++)hz[i]=from[i]+f*(to[i]-from[i]);T=T0+f*(q.T-T0);Iw=c0+f*(c1-c0);}step();}c0=c1;Iw=c1;T0=q.T;hz=to;pi++;if(G("stopdead",0)>0){bool dead=false;for(int l=1;l<L-1;l++){bool any=false;for(int y=0;y<M&&!any;y++)for(int x=0;x<N;x++)if(mask[I(0,y,x)]>0&&n[2][I(l,y,x)]<0){any=true;break;}if(!any)dead=true;}if(dead){char bb[32];sprintf(bb,"phase%d",pi);report(bb);report("final");printf("E 0\n");return 0;}}if(G("stripe",0)>0){printf("W%d",pi);for(int l=0;l<L;l++){double p=0,w=0,q=0,xs=0;for(int y=0;y<M;y++)for(int x=N/2;x<N;x++){int i=I(l,y,x);if(fabsf(n[2][i])<.5f){float a=sqrtf(n[0][i]*n[0][i]+n[1][i]*n[1][i]);p+=n[1][i];q+=n[0][i];w+=a;xs+=x-N/2;}}printf(" %.3f %.3f %.1f",w>0?p/w:0,w>0?q/w:0,w>0?xs/w/SC:0);}printf("\n");continue;}char b[32];sprintf(b,"phase%d",pi);report(b);if(out!="")ppm(out+"_"+std::to_string(pi)+".ppm");}
 float kT=T;T=0;for(int t=0;t<(int)(G("quench",150)*s2/dt);t++)step();(void)kT;if(fend!=""){FILE*f=fopen(fend.c_str(),"wb");for(int c=0;c<3;c++)fwrite(n[c].data(),4,n[c].size(),f);fclose(f);}report("final");printf("E %.4f\n",energy());if(out!="")ppm(out+"_f.ppm");}
