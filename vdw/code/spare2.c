// Tabu for the spare-colour transversal problem (see spare.c): colour x in [0,t) by (layer e in 0..2, spare j in 0..s-1);
// forbidden: x<y<z AP (x+z=2y) with all three the same (e,j); and same j with layers (e(x),e(y),e(z)) = (0,1,2) or (2,1,0).
// Position of x in the final interval: x + e*N. Grows t one by one from the previous solution.
// usage: spare2 s tmax iters seed out  -> writes "x e j" lines for the largest t solved.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t S[2];
static inline uint64_t rnd(void){uint64_t s1=S[0],s0=S[1];S[0]=s0;s1^=s1<<23;S[1]=s1^s0^(s1>>17)^(s0>>26);return S[1]+s0;}
int t,s,K; int *val;
static int bad(int e1,int j1,int e2,int j2,int e3,int j3){ // AP a<b<c with values; returns 1 if forbidden
  if(j1!=j2||j2!=j3) return 0;
  if(e1==e2&&e2==e3) return 1;
  if(e2==1&&((e1==0&&e3==2)||(e1==2&&e3==0))) return 1;
  return 0; }
static int confl(int x,int v){ // number of forbidden APs through x if val[x]=v
  int e=v/s,j=v%s,c=0;
  for(int d=1;x+2*d<t;d++){int b=val[x+d],cc=val[x+2*d]; if(b>=0&&cc>=0&&bad(e,j,b/s,b%s,cc/s,cc%s))c++;}
  for(int d=1;x-2*d>=0;d++){int a=val[x-2*d],b=val[x-d]; if(a>=0&&b>=0&&bad(a/s,a%s,b/s,b%s,e,j))c++;}
  for(int d=1;x-d>=0&&x+d<t;d++){int a=val[x-d],c3=val[x+d]; if(a>=0&&c3>=0&&bad(a/s,a%s,e,j,c3/s,c3%s))c++;}
  return c; }
int main(int argc,char**argv){
  s=atoi(argv[1]); int tmax=atoi(argv[2]); long iters=atol(argv[3]); long seed=atol(argv[4]); const char*out=argv[5];
  S[0]=seed*0x9E3779B97F4A7C15ULL+3;S[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rnd();
  K=3*s; val=malloc(sizeof(int)*tmax); long *tabu=malloc(sizeof(long)*tmax*K);
  int bestt=0; int *bestv=malloc(sizeof(int)*tmax);
  int t0=argc>6?atoi(argv[6]):1; for(int x=0;x<t0-1;x++) val[x]=rnd()%K;
  for(t=t0;t<=tmax;t++){
    val[t-1]=rnd()%K; memset(tabu,0,sizeof(long)*tmax*K);
    long cost=0; for(int x=0;x<t;x++) cost+=confl(x,val[x]); cost/=3;
    long it; for(it=0;it<iters&&cost>0;it++){
      int bx=-1,bv=-1; long bd=1<<30; int nb=0;
      for(int x=0;x<t;x++){ int c0=confl(x,val[x]); if(!c0) continue;
        for(int v=0;v<K;v++){ if(v==val[x]) continue; long d=confl(x,v)-c0; if(tabu[x*K+v]>it && cost+d>0) continue;
          if(d<bd){bd=d;bx=x;bv=v;nb=1;} else if(d==bd&&rnd()%(++nb)==0){bx=x;bv=v;} } }
      if(bx<0) continue;
      tabu[bx*K+val[bx]]=it+5+rnd()%10; val[bx]=bv; cost+=bd; }
    if(cost>0){ break; }
    bestt=t; memcpy(bestv,val,sizeof(int)*t);
  }
  printf("s=%d best t=%d\n",s,bestt);
  FILE*f=fopen(out,"w"); for(int x=0;x<bestt;x++) fprintf(f,"%d %d %d\n",x,bestv[x]/s,bestv[x]%s); fclose(f);
  return 0; }
