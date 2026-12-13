// ftw4: ftw3 + incrementally maintained list of conflicted positions (same search, faster).
// ftw3: ftw2 + weight decay: every K bumps all extra weights are halved and zero entries dropped (arg 11, default 500).
// ftw2: same algorithm as ftw.c (full-sequence tabu with breakout AP weights), weights stored sparsely:
// every AP has weight 1 + extra, extra kept only for APs bumped at local minima (hash table + per-position lists).
// usage: ftw2 INFILE r Lmax iters_per_step seed OUTPREFIX [P] [PREPEND] [tenure_base] [maxsteps]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t S[2];
static inline uint64_t rnd(void){uint64_t s1=S[0],s0=S[1];S[0]=s0;s1^=s1<<23;S[1]=s1^s0^(s1>>17)^(s0>>26);return S[1]+s0;}
int L,r; int *col; int *gam; long *tabu;
#define G(p,c) gam[(long)(p)*r+(c)]
// sparse bumped APs
int NB, capB; int *Ba,*Bd,*Be; // a, d, extra
int HS; int *H; // hash table of indices (or -1)
int **adj; int *adjn,*adjc;
int *cpos,*cidx,ncpos;
static inline void stat(int q){ int on=gam[(long)q*r+col[q]]>0; if(on){ if(cidx[q]<0){cidx[q]=ncpos;cpos[ncpos++]=q;} } else if(cidx[q]>=0){ int i=cidx[q]; int z=cpos[--ncpos]; cpos[i]=z; cidx[z]=i; cidx[q]=-1; } }
static void allstat(void){ ncpos=0; for(int p=0;p<L;p++){cidx[p]=-1;} for(int p=0;p<L;p++) stat(p); }
static inline unsigned hkey(int a,int d){ return ((unsigned)a*2654435761u ^ (unsigned)d*40503u) & (HS-1); }
static void resetB(int Lc){ NB=0; for(int i=0;i<HS;i++)H[i]=-1; for(int p=0;p<Lc;p++)adjn[p]=0; }
static void addadj(int p,int i){ if(adjn[p]==adjc[p]){adjc[p]=adjc[p]?2*adjc[p]:8;adj[p]=realloc(adj[p],sizeof(int)*adjc[p]);} adj[p][adjn[p]++]=i; }
static int findB(int a,int d,int create){ unsigned h=hkey(a,d); while(H[h]>=0){int i=H[h]; if(Ba[i]==a&&Bd[i]==d)return i; h=(h+1)&(HS-1);} if(!create)return -1;
  if(NB==capB){capB*=2;Ba=realloc(Ba,sizeof(int)*capB);Bd=realloc(Bd,sizeof(int)*capB);Be=realloc(Be,sizeof(int)*capB);}
  if(NB*2>HS){ fprintf(stderr,"hash full\n"); exit(3);}
  int i=NB++; Ba[i]=a;Bd[i]=d;Be[i]=0;H[h]=i; addadj(a,i);addadj(a+d,i);addadj(a+2*d,i); return i; }
static void build(void){
  memset(gam,0,sizeof(int)*(long)L*r);
  for(int d=1;2*d<L;d++)for(int a=0;a+2*d<L;a++){int x=col[a],y=col[a+d],z=col[a+2*d];
    if(y==z)G(a,y)++; if(x==z)G(a+d,x)++; if(x==y)G(a+2*d,x)++;}
  for(int i=0;i<NB;i++){int a=Ba[i],d=Bd[i],w=Be[i];int x=col[a],y=col[a+d],z=col[a+2*d];
    if(y==z)G(a,y)+=w; if(x==z)G(a+d,x)+=w; if(x==y)G(a+2*d,x)+=w;}
  allstat();
}
static long ucost(void){long c=0;for(int d=1;2*d<L;d++)for(int a=0;a+2*d<L;a++)if(col[a]==col[a+d]&&col[a]==col[a+2*d])c++;return c;}
#define UPD1(q,s) {int cq=col[q],cs=col[s]; if(cs==c1){G(q,c1)--; if(cq==c1)stat(q);} if(cs==c2){G(q,c2)++; if(cq==c2)stat(q);} if(cq==c1){G(s,c1)--; if(cs==c1)stat(s);} if(cq==c2){G(s,c2)++; if(cs==c2)stat(s);}}
#define UPDW(q,s,w) {int cq=col[q],cs=col[s]; if(cs==c1){G(q,c1)-=w; if(cq==c1)stat(q);} if(cs==c2){G(q,c2)+=w; if(cq==c2)stat(q);} if(cq==c1){G(s,c1)-=w; if(cs==c1)stat(s);} if(cq==c2){G(s,c2)+=w; if(cs==c2)stat(s);}}
static void setcol(int p,int c2){ int c1=col[p]; if(c1==c2)return;
  for(int d=1;p+2*d<L;d++){UPD1(p+d,p+2*d)}
  for(int d=1;p-d>=0&&p+d<L;d++){UPD1(p-d,p+d)}
  for(int d=1;p-2*d>=0;d++){UPD1(p-2*d,p-d)}
  for(int k=0;k<adjn[p];k++){int i=adj[p][k];int a=Ba[i],d=Bd[i],w=Be[i]; int q,s;
    if(p==a){q=a+d;s=a+2*d;} else if(p==a+d){q=a;s=a+2*d;} else {q=a;s=a+d;}
    UPDW(q,s,w)}
  col[p]=c2; stat(p); }
static void bump(void){ // violated APs (a, b, 2b-a) have all three points in the conflict list: O(ncpos^2)
  int n=ncpos; int *cp=malloc(sizeof(int)*n); memcpy(cp,cpos,sizeof(int)*n);
  for(int i=0;i<n;i++){int a=cp[i];int c=col[a];
    for(int j=0;j<n;j++){int b=cp[j]; if(b<=a||col[b]!=c)continue; int z=2*b-a; if(z>=L||col[z]!=c)continue;
      int d=b-a; int k=findB(a,d,1); Be[k]++; G(a,c)++; G(b,c)++; G(z,c)++; } }
  free(cp); }
static void decay(void){
  int *oa=malloc(sizeof(int)*NB),*od=malloc(sizeof(int)*NB),*oe=malloc(sizeof(int)*NB); int on=0;
  for(int i=0;i<NB;i++){int e=Be[i]>>1; if(e>0){oa[on]=Ba[i];od[on]=Bd[i];oe[on]=e;on++;}}
  resetB(L);
  for(int i=0;i<on;i++){int j=findB(oa[i],od[i],1); Be[j]=oe[i];}
  free(oa);free(od);free(oe); build(); }
static const char*D="0123456789abcdefghijklmnopqrstuvwxyz";
static void save(const char*pre){char fn[512];sprintf(fn,"%s_best.txt",pre);FILE*f=fopen(fn,"w");fprintf(f,"%d %d",L,r);for(int i=0;i<r;i++)fprintf(f," 3");fprintf(f,"\n");for(int p=0;p<L;p++)fputc(D[col[p]],f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  const char*in=argv[1]; r=atoi(argv[2]); int Lmax=atoi(argv[3]); long iters=atol(argv[4]); long seed=atol(argv[5]); const char*pre=argv[6];
  int P=argc>7?atoi(argv[7]):0; int prep=argc>8?atoi(argv[8]):0; int tb=argc>9?atoi(argv[9]):10; int maxsteps=argc>10?atoi(argv[10]):1000000; int K=argc>11?atoi(argv[11]):500;
  S[0]=seed*0x9E3779B97F4A7C15ULL+7;S[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  FILE*f=fopen(in,"r"); int n0,r0; if(fscanf(f,"%d %d",&n0,&r0)!=2)return 1; for(int i=0;i<r0;i++){int k;if(fscanf(f,"%d",&k)!=1)return 1;}
  char*buf=malloc(Lmax+n0+10); if(fscanf(f,"%s",buf)!=1)return 1; fclose(f);
  col=malloc(sizeof(int)*(Lmax+2)); gam=malloc(sizeof(int)*(long)(Lmax+2)*r); tabu=malloc(sizeof(long)*(long)(Lmax+2)*r);
  capB=1<<16; Ba=malloc(sizeof(int)*capB);Bd=malloc(sizeof(int)*capB);Be=malloc(sizeof(int)*capB);
  HS=1<<24; H=malloc(sizeof(int)*HS); adj=calloc(Lmax+2,sizeof(int*)); adjn=calloc(Lmax+2,sizeof(int)); adjc=calloc(Lmax+2,sizeof(int));
  L=n0; if(L>Lmax)L=Lmax; for(int p=0;p<L;p++){char ch=buf[p]; col[p]=ch<='9'?ch-'0':ch-'a'+10;}
  cpos=malloc(sizeof(int)*(Lmax+2)); cidx=malloc(sizeof(int)*(Lmax+2));
  int *cand=malloc(sizeof(int)*(Lmax+2)); int *nearc=malloc(sizeof(int)*(Lmax+2)); long totit=0; int front=0; int first=1; int steps=0;
  while(L<=Lmax && steps<maxsteps){
    if(!first){ if(L==Lmax)break;
      int addfront = prep && (front++%2==0);
      if(addfront){ memmove(col+1,col,sizeof(int)*L); col[0]= P? col[P] : (int)(rnd()%r); }
      else { col[L]= P? col[L-P] : (int)(rnd()%r); }
      L++; steps++; }
    resetB(L); build(); long uc=ucost(); if(first){printf("start L=%d cost=%ld\n",L,uc);fflush(stdout);}
    first=0;
    memset(tabu,0,sizeof(long)*(long)L*r);
    long it, bumps=0; int bestnc=1<<30;
    for(it=0;it<iters&&uc>0;it++){
      int nc=ncpos; memcpy(cand,cpos,sizeof(int)*nc);
      if(nc==0){uc=0;break;}
      if(nc<bestnc){bestnc=nc; memcpy(nearc,col,sizeof(int)*L);}
      if(it>0 && it%1000000==0){printf("  it=%ld nc=%d bestnc=%d nbumped=%d\n",it,nc,bestnc,NB);fflush(stdout);}
      int bp=-1,bc=-1; long bd=1L<<40; int nb=0;
      for(int i=0;i<nc;i++){int p=cand[i];int c0=col[p];int g0=G(p,c0);
        for(int c=0;c<r;c++){ if(c==c0)continue; long dl=G(p,c)-g0;
          if(tabu[(long)p*r+c]>it) continue;
          if(dl<bd){bd=dl;bp=p;bc=c;nb=1;} else if(dl==bd && rnd()%(++nb)==0){bp=p;bc=c;} } }
      if(bp<0) continue;
      if(bd>=0){ bump(); bumps++; if(bumps%K==0) decay(); continue; }
      int c1=col[bp]; setcol(bp,bc); tabu[(long)bp*r+c1]=it+tb+rnd()%tb;
    }
    { int any=0; for(int p=0;p<L;p++) if(G(p,col[p])>0){any=1;break;} uc=any?ucost():0; }
    totit+=it;
    printf("L=%d ucost=%ld it=%ld bumps=%ld nbumped=%d tot=%ld\n",L,uc,it,bumps,NB,totit); fflush(stdout);
    if(uc>0){ char fn[512];sprintf(fn,"%s_near.txt",pre);FILE*g=fopen(fn,"w");fprintf(g,"%d %d",L,r);for(int i=0;i<r;i++)fprintf(g," 3");fprintf(g,"\n");for(int p=0;p<L;p++)fputc(D[nearc[p]],g);fputc('\n',g);fclose(g); printf("near nc=%d\n",bestnc); break; }
    save(pre);
  }
  return 0; }
