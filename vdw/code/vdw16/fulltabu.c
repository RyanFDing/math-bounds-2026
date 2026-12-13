// Full-sequence min-conflicts tabu for r-colourings of [0,L) with no monochromatic 3-AP, every position free.
// Grows L by one point at a time (new point: colour of position L-P if P>0 (periodic continuation), else best colour).
// usage: fulltabu INFILE r Lmax iters_per_step seed OUTPREFIX [P] [PREPEND]
//   INFILE: "n r 3 ... 3\n<colours base36>" ; writes OUTPREFIX_n<L>.txt for each new solved L (only the largest kept updated)
//   PREPEND=1: alternately add points at the front and at the back
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t S[2];
static inline uint64_t rnd(void){uint64_t s1=S[0],s0=S[1];S[0]=s0;s1^=s1<<23;S[1]=s1^s0^(s1>>17)^(s0>>26);return S[1]+s0;}
int L,r; int *col; int *gam; long *tabu;
#define G(p,c) gam[(long)(p)*r+(c)]
static void build(void){
  memset(gam,0,sizeof(int)*(long)L*r);
  for(int d=1;2*d<L;d++)for(int a=0;a+2*d<L;a++){int x=col[a],y=col[a+d],z=col[a+2*d];
    if(y==z)G(a,y)++; if(x==z)G(a+d,x)++; if(x==y)G(a+2*d,x)++;}
}
static long cost(void){long c=0;for(int p=0;p<L;p++)c+=G(p,col[p]);return c/3;}
static void setcol(int p,int c2){ int c1=col[p]; if(c1==c2)return;
  // p as first
  for(int d=1;p+2*d<L;d++){int q=p+d,s=p+2*d;int cq=col[q],cs=col[s];
    if(cs==c1)G(q,c1)--; if(cs==c2)G(q,c2)++; if(cq==c1)G(s,c1)--; if(cq==c2)G(s,c2)++;}
  for(int d=1;p-d>=0&&p+d<L;d++){int q=p-d,s=p+d;int cq=col[q],cs=col[s];
    if(cs==c1)G(q,c1)--; if(cs==c2)G(q,c2)++; if(cq==c1)G(s,c1)--; if(cq==c2)G(s,c2)++;}
  for(int d=1;p-2*d>=0;d++){int q=p-2*d,s=p-d;int cq=col[q],cs=col[s];
    if(cs==c1)G(q,c1)--; if(cs==c2)G(q,c2)++; if(cq==c1)G(s,c1)--; if(cq==c2)G(s,c2)++;}
  col[p]=c2; }
static const char*D="0123456789abcdefghijklmnopqrstuvwxyz";
static void save(const char*pre){char fn[512];sprintf(fn,"%s_best.txt",pre);FILE*f=fopen(fn,"w");fprintf(f,"%d %d",L,r);for(int i=0;i<r;i++)fprintf(f," 3");fprintf(f,"\n");for(int p=0;p<L;p++)fputc(D[col[p]],f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  const char*in=argv[1]; r=atoi(argv[2]); int Lmax=atoi(argv[3]); long iters=atol(argv[4]); long seed=atol(argv[5]); const char*pre=argv[6];
  int P=argc>7?atoi(argv[7]):0; int prep=argc>8?atoi(argv[8]):0;
  S[0]=seed*0x9E3779B97F4A7C15ULL+7;S[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  FILE*f=fopen(in,"r"); int n0,r0; fscanf(f,"%d %d",&n0,&r0); for(int i=0;i<r0;i++){int k;fscanf(f,"%d",&k);}
  char*buf=malloc(Lmax+10); fscanf(f,"%s",buf); fclose(f);
  col=malloc(sizeof(int)*(Lmax+2)); gam=malloc(sizeof(int)*(long)(Lmax+2)*r); tabu=malloc(sizeof(long)*(long)(Lmax+2)*r);
  L=n0; for(int p=0;p<L;p++){char ch=buf[p]; col[p]=ch<='9'?ch-'0':ch-'a'+10;}
  build(); long cst=cost(); printf("start L=%d cost=%ld\n",L,cst); fflush(stdout);
  int *cand=malloc(sizeof(int)*(Lmax+2)); long totit=0; int front=0;
  while(L<Lmax){
    // add a point
    int addfront = prep && (front++%2==0);
    if(addfront){ memmove(col+1,col,sizeof(int)*L); col[0]= P? col[P] : (int)(rnd()%r); }
    else { col[L]= P? col[L-P] : (int)(rnd()%r); }
    L++; build(); cst=cost();
    memset(tabu,0,sizeof(long)*(long)L*r);
    long best=cst; long it;
    for(it=0;it<iters&&cst>0;it++){
      int nc=0; for(int p=0;p<L;p++) if(G(p,col[p])>0) cand[nc++]=p;
      int bp=-1,bc=-1; long bd=1L<<40; int nb=0;
      for(int i=0;i<nc;i++){int p=cand[i];int c0=col[p];int g0=G(p,c0);
        for(int c=0;c<r;c++){ if(c==c0)continue; long dl=G(p,c)-g0;
          if(tabu[(long)p*r+c]>it && cst+dl>=best) continue;
          if(dl<bd){bd=dl;bp=p;bc=c;nb=1;} else if(dl==bd && rnd()%(++nb)==0){bp=p;bc=c;} } }
      if(bp<0) continue;
      int c1=col[bp]; setcol(bp,bc); cst+=bd; tabu[(long)bp*r+c1]=it+10+rnd()%20;
      if(cst<best) best=cst;
    }
    totit+=it;
    printf("L=%d cost=%ld best=%ld it=%ld tot=%ld\n",L,cst,best,it,totit); fflush(stdout);
    if(cst>0) break;
    save(pre);
  }
  return 0; }
