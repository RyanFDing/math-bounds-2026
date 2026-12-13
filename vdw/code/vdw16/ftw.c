// Full-sequence tabu with AP weights (breakout): r-colourings of [0,L), no monochromatic 3-AP, all positions free.
// At a local minimum (best non-tabu move has delta >= 0) the weights of all violated APs are increased by 1.
// Grows L by one point after each success (new point = colour at L-P, or random if P=0; PREPEND alternates front/back).
// usage: ftw INFILE r Lmax iters_per_step seed OUTPREFIX [P] [PREPEND] [tenure_base]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t S[2];
static inline uint64_t rnd(void){uint64_t s1=S[0],s0=S[1];S[0]=s0;s1^=s1<<23;S[1]=s1^s0^(s1>>17)^(s0>>26);return S[1]+s0;}
int L,r,Wd; int *col; int *gam; long *tabu; int *W;
#define G(p,c) gam[(long)(p)*r+(c)]
#define WT(a,d) W[(long)(a)*Wd+(d)]
static void build(void){
  memset(gam,0,sizeof(int)*(long)L*r);
  for(int d=1;2*d<L;d++)for(int a=0;a+2*d<L;a++){int x=col[a],y=col[a+d],z=col[a+2*d];int w=WT(a,d);
    if(y==z)G(a,y)+=w; if(x==z)G(a+d,x)+=w; if(x==y)G(a+2*d,x)+=w;}
}
static long wcost(void){long c=0;for(int p=0;p<L;p++)c+=G(p,col[p]);return c/3;}
static long ucost(void){long c=0;for(int d=1;2*d<L;d++)for(int a=0;a+2*d<L;a++)if(col[a]==col[a+d]&&col[a]==col[a+2*d])c++;return c;}
#define UPD(q,s,w) {int cq=col[q],cs=col[s]; if(cs==c1)G(q,c1)-=w; if(cs==c2)G(q,c2)+=w; if(cq==c1)G(s,c1)-=w; if(cq==c2)G(s,c2)+=w;}
static void setcol(int p,int c2){ int c1=col[p]; if(c1==c2)return;
  for(int d=1;p+2*d<L;d++){int w=WT(p,d);UPD(p+d,p+2*d,w)}
  for(int d=1;p-d>=0&&p+d<L;d++){int w=WT(p-d,d);UPD(p-d,p+d,w)}
  for(int d=1;p-2*d>=0;d++){int w=WT(p-2*d,d);UPD(p-2*d,p-d,w)}
  col[p]=c2; }
static long nviol;
static void bump(void){ // increase weight of each violated AP; violated APs are found through conflicted positions (as first point)
  nviol=0;
  for(int a=0;a<L;a++){int c=col[a]; if(G(a,c)==0)continue;
    for(int d=1;a+2*d<L;d++) if(col[a+d]==c&&col[a+2*d]==c){ WT(a,d)++; G(a,c)++; G(a+d,c)++; G(a+2*d,c)++; nviol++; } }
}
static const char*D="0123456789abcdefghijklmnopqrstuvwxyz";
static void save(const char*pre){char fn[512];sprintf(fn,"%s_best.txt",pre);FILE*f=fopen(fn,"w");fprintf(f,"%d %d",L,r);for(int i=0;i<r;i++)fprintf(f," 3");fprintf(f,"\n");for(int p=0;p<L;p++)fputc(D[col[p]],f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  const char*in=argv[1]; r=atoi(argv[2]); int Lmax=atoi(argv[3]); long iters=atol(argv[4]); long seed=atol(argv[5]); const char*pre=argv[6];
  int P=argc>7?atoi(argv[7]):0; int prep=argc>8?atoi(argv[8]):0; int tb=argc>9?atoi(argv[9]):10;
  S[0]=seed*0x9E3779B97F4A7C15ULL+7;S[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  FILE*f=fopen(in,"r"); int n0,r0; if(fscanf(f,"%d %d",&n0,&r0)!=2)return 1; for(int i=0;i<r0;i++){int k;if(fscanf(f,"%d",&k)!=1)return 1;}
  char*buf=malloc(Lmax+n0+10); if(fscanf(f,"%s",buf)!=1)return 1; fclose(f);
  Wd=Lmax/2+2;
  col=malloc(sizeof(int)*(Lmax+2)); gam=malloc(sizeof(int)*(long)(Lmax+2)*r); tabu=malloc(sizeof(long)*(long)(Lmax+2)*r);
  W=malloc(sizeof(int)*(long)(Lmax+2)*Wd);
  L=n0; if(L>Lmax)L=Lmax; for(int p=0;p<L;p++){char ch=buf[p]; col[p]=ch<='9'?ch-'0':ch-'a'+10;}
  int *cand=malloc(sizeof(int)*(Lmax+2)); long totit=0; int front=0; int first=1;
  while(L<=Lmax){
    if(!first){ if(L==Lmax)break;
      int addfront = prep && (front++%2==0);
      if(addfront){ memmove(col+1,col,sizeof(int)*L); col[0]= P? col[P] : (int)(rnd()%r); }
      else { col[L]= P? col[L-P] : (int)(rnd()%r); }
      L++; }
    for(long i=0;i<(long)L*Wd;i++)W[i]=1;
    build(); long cst=wcost(); long uc=ucost(); if(first)printf("start L=%d cost=%ld\n",L,uc);
    first=0;
    memset(tabu,0,sizeof(long)*(long)L*r);
    long it, bumps=0, bestu=uc;
    for(it=0;it<iters&&uc>0;it++){
      int nc=0; for(int p=0;p<L;p++) if(G(p,col[p])>0) cand[nc++]=p;
      int bp=-1,bc=-1; long bd=1L<<40; int nb=0;
      for(int i=0;i<nc;i++){int p=cand[i];int c0=col[p];int g0=G(p,c0);
        for(int c=0;c<r;c++){ if(c==c0)continue; long dl=G(p,c)-g0;
          if(tabu[(long)p*r+c]>it) continue;
          if(dl<bd){bd=dl;bp=p;bc=c;nb=1;} else if(dl==bd && rnd()%(++nb)==0){bp=p;bc=c;} } }
      if(bp<0) continue;
      if(bd>=0){ bump(); bumps++; continue; }
      int c1=col[bp]; setcol(bp,bc); cst+=bd; tabu[(long)bp*r+c1]=it+tb+rnd()%tb;
      { int any=0; for(int p=0;p<L;p++) if(G(p,col[p])>0){any=1;break;} uc=any; }
    }
    if(uc>0) uc=ucost();
    totit+=it;
    printf("L=%d ucost=%ld it=%ld bumps=%ld tot=%ld\n",L,uc,it,bumps,totit); fflush(stdout);
    if(uc>0) break;
    save(pre);
  }
  return 0; }
