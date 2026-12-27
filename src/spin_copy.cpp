// Copying of handedness when a magnetic whirl is stretched and cut (simplified spin model, Landau-Lifshitz-Gilbert dynamics).
// Uses pocketfft_hdronly.h (included here, BSD licence).
// Build: g++ -O3 -march=native -ffast-math -fopenmp -DPOCKETFFT_NO_MULTITHREADING spin_copy_simulation.cpp -o spin
// One layer:    D=0.3 DTH=20 ./spin 144 64 1 0 0.25 0 0     0.5 0.1 0.1 0.09 +        1 3 8 -0.03 42 13 600 0.3 6 100 500 200 200
// Eight layers: D=0.3 DTH=20 ./spin 144 64 8 0 0.25 0 0.001 0.5 0.1 0.1 0.09 +--+-++- 1 1 8 -0.03 42 13 600 0.3 6 100 500 200 200
// "hand" near +1 = counterclockwise, near -1 = clockwise. The number after the sequence and mode is the random seed.
// Atomistic spin dynamics (LLG, RK4-like Heun) of stacked magnetic layers without built-in handedness.
// Energy: J1=1 (nn), J3<0 (3rd nn) frustration, easy axis K, dipolar-like wall-charge penalty Kv*(div m)^2 (makes CW and CCW Bloch walls the two stable states), field h, weak layer coupling Jz.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <complex>
#include "pocketfft_hdronly.h"
static int N,M,L;static float J3,K,Kv,Jz,al,T,dt;static float *n[3],*k1[3],*m2[3],*H[3],*dv,*hz;
static uint64_t s[2]={123456789ULL,362436069ULL};static inline uint64_t nx(void){uint64_t a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline float U(void){return (nx()>>40)*(1.0f/16777216.0f);}
#define I(l,y,x) (((l)*M+(y))*N+(x))
static float D=0,dth=20;static float*hd[3];static int tick=0;typedef std::complex<float> cf;static std::vector<std::vector<cf>> cb;
static void demag_init(void){cb.resize(L);for(int l=0;l<L;l++)cb[l].resize(3*M*(N/2+1));for(int c=0;c<3;c++)hd[c]=(float*)calloc(N*M*L,4);}
static void demag(float**a){
 #pragma omp parallel for
 for(int l=0;l<L;l++){int A=N*M,B=M*(N/2+1);pocketfft::shape_t sh{(size_t)M,(size_t)N},ax{0,1};pocketfft::stride_t sr{(long)(4*N),4},sc{(long)(8*(N/2+1)),8};cf*X=cb[l].data();
 for(int c=0;c<3;c++)pocketfft::r2c(sh,sr,sc,ax,true,a[c]+l*A,X+c*B,1.f);
 for(int j=0;j<M;j++){float ky=6.2831853f*(j<=M/2?j:j-M)/M;for(int i=0;i<=N/2;i++){float kx=6.2831853f*i/N;float k=sqrtf(kx*kx+ky*ky);int p=j*(N/2+1)+i;float g=k<1e-6f?1:(1-expf(-k*dth))/(k*dth);float f=-D/A;cf kd=k<1e-6f?cf(0,0):(kx*X[p]+ky*X[B+p])*((1-g)/(k*k));X[2*B+p]*=f*g;X[p]=f*kx*kd;X[B+p]=f*ky*kd;}}
 for(int c=0;c<3;c++)pocketfft::c2r(sh,sc,sr,ax,false,X+c*B,hd[c]+l*A,1.f);}}
static void field(float**a){
 #pragma omp parallel for collapse(2)
 for(int l=0;l<L;l++)for(int y=0;y<M;y++){int yu=(y+1)%M,yd=(y+M-1)%M;for(int x=0;x<N;x++){int xr=x+1<N?x+1:0,xl=x?x-1:N-1;dv[I(l,y,x)]=0.5f*(a[0][I(l,y,xr)]-a[0][I(l,y,xl)]+a[1][I(l,yu,x)]-a[1][I(l,yd,x)]);}}
 #pragma omp parallel for collapse(2)
 for(int l=0;l<L;l++)for(int y=0;y<M;y++){int yu=(y+1)%M,yd=(y+M-1)%M,yu2=(y+2)%M,yd2=(y+M-2)%M;for(int x=0;x<N;x++){int xr=x+1<N?x+1:0,xl=x?x-1:N-1,xr2=(x+2)%N,xl2=(x+N-2)%N;int i=I(l,y,x);
  for(int c=0;c<3;c++){float*b=a[c];float h=b[I(l,y,xr)]+b[I(l,y,xl)]+b[I(l,yu,x)]+b[I(l,yd,x)]+J3*(b[I(l,y,xr2)]+b[I(l,y,xl2)]+b[I(l,yu2,x)]+b[I(l,yd2,x)]);if(l)h+=Jz*b[i-N*M];if(l<L-1)h+=Jz*b[i+N*M];H[c][i]=h;}
  H[0][i]+=Kv*(dv[I(l,y,xr)]-dv[I(l,y,xl)]);H[1][i]+=Kv*(dv[I(l,yu,x)]-dv[I(l,yd,x)]);
  H[2][i]+=2*K*a[2][i]+hz[y*N+x];if(D>0){H[0][i]+=hd[0][i];H[1][i]+=hd[1][i];H[2][i]+=hd[2][i];}}}}
static void rhs(float**a,float**d,float**noise){int V=N*M*L;float g=1/(1+al*al);
 #pragma omp parallel for
 for(int i=0;i<V;i++){float hx=H[0][i]+(noise?noise[0][i]:0),hy=H[1][i]+(noise?noise[1][i]:0),hzz=H[2][i]+(noise?noise[2][i]:0);float x=a[0][i],y=a[1][i],z=a[2][i];float cx=y*hzz-z*hy,cy=z*hx-x*hzz,cz=x*hy-y*hx;float dx=y*cz-z*cy,dy=z*cx-x*cz,dz=x*cy-y*cx;d[0][i]=-g*(cx+al*dx);d[1][i]=-g*(cy+al*dy);d[2][i]=-g*(cz+al*dz);}}
static float*nz[3];
static void step(void){int V=N*M*L;float**no=0;if(T>0){float sg=sqrtf(2*al*T/dt);for(int c=0;c<3;c++)for(int i=0;i<V;i+=2){float u=sqrtf(-2*logf(U()+1e-9f)),p=6.2831853f*U();nz[c][i]=sg*u*cosf(p);if(i+1<V)nz[c][i+1]=sg*u*sinf(p);}no=nz;}
 if(D>0&&(tick++%4==0))demag(n);field(n);rhs(n,k1,no);
 #pragma omp parallel for
 for(int i=0;i<V;i++){float x=n[0][i]+dt*k1[0][i],y=n[1][i]+dt*k1[1][i],z=n[2][i]+dt*k1[2][i],q=1/sqrtf(x*x+y*y+z*z);m2[0][i]=x*q;m2[1][i]=y*q;m2[2][i]=z*q;}
 static float*k2[3]={0};if(!k2[0])for(int c=0;c<3;c++)k2[c]=(float*)malloc(V*4);
 field(m2);rhs(m2,k2,no);
 #pragma omp parallel for
 for(int i=0;i<V;i++){float x=n[0][i]+.5f*dt*(k1[0][i]+k2[0][i]),y=n[1][i]+.5f*dt*(k1[1][i]+k2[1][i]),z=n[2][i]+.5f*dt*(k1[2][i]+k2[2][i]),q=1/sqrtf(x*x+y*y+z*z);n[0][i]=x*q;n[1][i]=y*q;n[2][i]=z*q;}}
// report blobs per layer: centre, size, handedness (+1 CCW,-1 CW)
static void report(const char*tag){int*lab=(int*)malloc(N*M*4),*st=(int*)malloc(N*M*4);printf("%s\n",tag);for(int l=0;l<L;l++){memset(lab,-1,N*M*4);int nb=0;printf("  layer %d:",l);for(int p=0;p<N*M;p++)if(lab[p]<0&&n[2][l*N*M+p]<0){int sp=0;st[sp++]=p;lab[p]=nb;double sx=0,sy=0;int c=0;int x0=p%N,y0=p/N;
   while(sp){int q=st[--sp];int x=q%N,y=q/N;int ddx=x-x0,ddy=y-y0;if(ddx>N/2)ddx-=N;if(ddx<-N/2)ddx+=N;if(ddy>M/2)ddy-=M;if(ddy<-M/2)ddy+=M;sx+=ddx;sy+=ddy;c++;int nb4[4]={y*N+(x+1)%N,y*N+(x+N-1)%N,((y+1)%M)*N+x,((y+M-1)%M)*N+x};for(int k=0;k<4;k++)if(lab[nb4[k]]<0&&n[2][l*N*M+nb4[k]]<0){lab[nb4[k]]=nb;st[sp++]=nb4[k];}}
   double cx=x0+sx/c,cy=y0+sy/c;double chi=0,rad=0,w=0;for(int dy=-22;dy<=22;dy++)for(int dx=-22;dx<=22;dx++){int x=((int)lround(cx)+dx+2*N)%N,y=((int)lround(cy)+dy+2*M)%M;double rx=dx+lround(cx)-cx,ry=dy+lround(cy)-cy,r=sqrt(rx*rx+ry*ry);if(r<.5||r>22)continue;int i=I(l,y,x);double ax=n[0][i],ay=n[1][i];chi+=(rx*ay-ry*ax)/r;rad+=(rx*ax+ry*ay)/r;w+=sqrt(ax*ax+ay*ay);}
   if(c>=4)printf(" [%.0f,%.0f sz%d hand %+.2f rad %+.2f]",fmod(cx+N,N),fmod(cy+M,M),c,chi/w,rad/w);nb++;}
  // topological charge
  double Q=0;for(int y=0;y<M;y++)for(int x=0;x<N;x++){int a=I(l,y,x),b=I(l,y,(x+1)%N),c=I(l,(y+1)%M,(x+1)%N),d=I(l,(y+1)%M,x);int t[2][3]={{a,b,c},{a,c,d}};for(int k=0;k<2;k++){double v[3][3];for(int j=0;j<3;j++)for(int e=0;e<3;e++)v[j][e]=n[e][t[k][j]];double tr=v[0][0]*(v[1][1]*v[2][2]-v[1][2]*v[2][1])-v[0][1]*(v[1][0]*v[2][2]-v[1][2]*v[2][0])+v[0][2]*(v[1][0]*v[2][1]-v[1][1]*v[2][0]);double d1=0,d2=0,d3=0;for(int e=0;e<3;e++){d1+=v[0][e]*v[1][e];d2+=v[1][e]*v[2][e];d3+=v[2][e]*v[0][e];}Q+=2*atan2(tr,1+d1+d2+d3);}}
  printf(" Q=%.1f\n",Q/(4*M_PI));}free(lab);free(st);}
static void pgm(const char*f,int l){FILE*o=fopen(f,"wb");fprintf(o,"P6\n%d %d\n255\n",N,M);for(int y=M-1;y>=0;y--)for(int x=0;x<N;x++){int i=I(l,y,x);float z=n[2][i];float r=.5f*(1+z);float hx=n[0][i],hy=n[1][i];float ip=sqrtf(hx*hx+hy*hy);float a=atan2f(hy,hx);unsigned char c[3];for(int k=0;k<3;k++){float col=.5f+.5f*cosf(a-2.094f*k);c[k]=(unsigned char)(255*(r*(1-ip)+ip*col));}fwrite(c,1,3,o);}fclose(o);}
int main(int c,char**v){ // N M L J3 K Kv Jz alpha T dt h0 seq mode ...params
 N=atoi(v[1]);M=atoi(v[2]);L=atoi(v[3]);J3=atof(v[4]);K=atof(v[5]);Kv=atof(v[6]);Jz=atof(v[7]);al=atof(v[8]);float Tset=atof(v[9]);dt=atof(v[10]);float h0=atof(v[11]);const char*seq=v[12];int mode=atoi(v[13]);s[0]^=atoi(v[14])*2654435761ULL;for(int i=0;i<50;i++)nx();
 int V=N*M*L;for(int k=0;k<3;k++){n[k]=(float*)malloc(V*4);k1[k]=(float*)malloc(V*4);m2[k]=(float*)malloc(V*4);H[k]=(float*)malloc(V*4);nz[k]=(float*)malloc(V*4);}dv=(float*)malloc(V*4);hz=(float*)malloc(N*M*4);
 if(getenv("D"))D=atof(getenv("D"));if(getenv("DTH"))dth=atof(getenv("DTH"));if(D>0)demag_init();
 float R=atof(v[15]);for(int l=0;l<L;l++){float g=seq[l]=='+'?1.5708f:-1.5708f;for(int y=0;y<M;y++)for(int x=0;x<N;x++){float rx=x-N/2,ry=y-M/2,r=sqrtf(rx*rx+ry*ry);float th=r<2*R?M_PI*(1-r/(2*R)):0;float p=atan2f(ry,rx)+g;int i=I(l,y,x);n[0][i]=sinf(th)*cosf(p);n[1][i]=sinf(th)*sinf(p);n[2][i]=cosf(th);}}
 T=0;for(int i=0;i<N*M;i++)hz[i]=h0;int tr=(int)(400/dt);for(int t=0;t<tr;t++)step();report("parent");T=Tset;pgm("a.ppm",0);
 if(mode==1){ // smooth gate: stretch along x, cut at centre, release; all fields ramped
  float hs=atof(v[16]),W=atof(v[17]),Hh=atof(v[18]),t1=atof(v[19]),hc=atof(v[20]),wc=atof(v[21]),t2=atof(v[22]),t3=atof(v[23]),r1=atof(v[24]),r2=atof(v[25]);
  int n1=(int)((r1+t1)/dt),n2=(int)((r2+t2)/dt),n3=(int)(r2/dt),n4=(int)(t3/dt);
  for(int t=0;t<n1+n2+n3+n4;t++){ if(t%5==0){float tm=t*dt,A=fminf(1,tm/r1),C=0;float tc=tm-(r1+t1);if(tc>0){C=fminf(1,tc/r2);A=fmaxf(0,1-tc/r2);}float te=tc-(r2+t2);if(te>0)C=fmaxf(0,1-te/r2);
    for(int y=0;y<M;y++)for(int x=0;x<N;x++){float rx=fabsf(x-N/2),ry=fabsf(y-M/2);float gs=.25f*(1-tanhf((rx-W)/4))*(1-tanhf((ry-Hh)/3));float gc=.5f*(1-tanhf((rx-wc)/2));hz[y*N+x]=h0+A*gs*(hs-h0)+C*gc*(hc-h0);}}
   step(); if(t==n1)pgm("b.ppm",0); if(t==n1+n2)pgm("c.ppm",0);}
  T=0;for(int t=0;t<(int)(200/dt);t++)step();report("daughters");pgm("d.ppm",0);
 } else if(mode==2){ // uniform cycling: low field for t1, high for t2, repeat
  float hl=atof(v[16]),t1=atof(v[17]),hh=atof(v[18]),t2=atof(v[19]);int cyc=atoi(v[20]);
  for(int k=0;k<cyc;k++){for(int i=0;i<N*M;i++)hz[i]=hl;for(int t=0;t<(int)(t1/dt);t++)step();char b[64];if(k==0){report("after low field");pgm("b.ppm",0);}for(int i=0;i<N*M;i++)hz[i]=hh;for(int t=0;t<(int)(t2/dt);t++)step();for(int i=0;i<N*M;i++)hz[i]=h0;for(int t=0;t<(int)(100/dt);t++)step();sprintf(b,"cycle %d",k+1);report(b);sprintf(b,"u%d.ppm",k+1);pgm(b,0);}
 }}
