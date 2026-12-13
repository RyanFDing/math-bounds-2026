// Hybrid extension: colouring of [0, L), L = 2N + t, equal to the periodic base (cyclic r0-colouring of Z_N) outside the blocks
// [0,t), [N,N+t), [2N,2N+t); positions inside the blocks are free (any of r colours). All mono 3-APs of [0,L) involve a block
// position (outside-only APs need d = N and end at >= L). Tabu on block positions with gamma tables; then t <- t+1.
// usage: hyb basefile r seedcol_file(optional "-") t0 tmax iters seed out
// seedcol_file: a full colouring file (line1 "n r ..." then chars) of length 2N+t0 to start from, or "-" (periodic start).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t S[2];
static inline uint64_t rnd(void){uint64_t s1=S[0],s0=S[1];S[0]=s0;s1^=s1<<23;S[1]=s1^s0^(s1>>17)^(s0>>26);return S[1]+s0;}
static int rd(FILE*f,int*n,int*r,char*buf){ if(fscanf(f,"%d %d",n,r)!=2) return 0; for(int i=0;i<*r;i++){int k; if(fscanf(f,"%d",&k)!=1) return 0;}
  int m=0; int ch; while((ch=fgetc(f))!=EOF){ if((ch>='0'&&ch<='9')||(ch>='a'&&ch<='z')) buf[m++]=ch; } buf[m]=0; return m; }
static int cv(char ch){return ch<='9'?ch-'0':ch-'a'+10;}
int N,R,L,t; int *col,*vid,*pos,nv; int *gam; long *tabu;
static void addap(int a,int b,int c,int sgn){ // AP {a,b,c}; for each var among them, gamma for the colour of the other two if equal
  if(vid[a]>=0&&col[b]==col[c]) gam[vid[a]*R+col[b]]+=sgn;
  if(vid[b]>=0&&col[a]==col[c]) gam[vid[b]*R+col[a]]+=sgn;
  if(vid[c]>=0&&col[a]==col[b]) gam[vid[c]*R+col[a]]+=sgn; }
// change colour of var position p to c2, updating gammas of OTHER vars
static void setcol(int p,int c2){ int c1=col[p]; if(c1==c2) return;
  for(int d=1;p+2*d<L;d++){int a=p+d,b=p+2*d; // AP (p,a,b)
    if(vid[a]>=0){ if(col[b]==c1) gam[vid[a]*R+c1]--; if(col[b]==c2) gam[vid[a]*R+c2]++; }
    if(vid[b]>=0){ if(col[a]==c1) gam[vid[b]*R+c1]--; if(col[a]==c2) gam[vid[b]*R+c2]++; } }
  for(int d=1;p-d>=0&&p+d<L;d++){int a=p-d,b=p+d;
    if(vid[a]>=0){ if(col[b]==c1) gam[vid[a]*R+c1]--; if(col[b]==c2) gam[vid[a]*R+c2]++; }
    if(vid[b]>=0){ if(col[a]==c1) gam[vid[b]*R+c1]--; if(col[a]==c2) gam[vid[b]*R+c2]++; } }
  for(int d=1;p-2*d>=0;d++){int a=p-2*d,b=p-d;
    if(vid[a]>=0){ if(col[b]==c1) gam[vid[a]*R+c1]--; if(col[b]==c2) gam[vid[a]*R+c2]++; }
    if(vid[b]>=0){ if(col[a]==c1) gam[vid[b]*R+c1]--; if(col[a]==c2) gam[vid[b]*R+c2]++; } }
  col[p]=c2; }
static void build(void){ // vars and gammas from scratch for current t
  nv=0; for(int p=0;p<L;p++) vid[p]=-1;
  for(int e=0;e<3;e++) for(int x=0;x<t;x++){int p=x+e*N; vid[p]=nv; pos[nv]=p; nv++;}
  memset(gam,0,sizeof(int)*nv*R);
  for(int i=0;i<nv;i++){int p=pos[i];
    for(int d=1;p+2*d<L;d++){int a=p+d,b=p+2*d; if(col[a]==col[b]) gam[i*R+col[a]]++;}
    for(int d=1;p-d>=0&&p+d<L;d++){int a=p-d,b=p+d; if(col[a]==col[b]) gam[i*R+col[a]]++;}
    for(int d=1;p-2*d>=0;d++){int a=p-2*d,b=p-d; if(col[a]==col[b]) gam[i*R+col[a]]++;} } }
int main(int argc,char**argv){
  static char buf[1<<20]; int n0,r0;
  FILE*f=fopen(argv[1],"r"); int m=rd(f,&n0,&r0,buf); fclose(f); N=n0/2; char *base=strdup(buf); (void)m;
  R=atoi(argv[2]); const char*sf=argv[3]; int t0=atoi(argv[4]),tmax=atoi(argv[5]); long iters=atol(argv[6]); long seed=atol(argv[7]); const char*out=argv[8];
  S[0]=seed*0x9E3779B97F4A7C15ULL+5;S[1]=seed^0xD1B54A32D192ED03ULL; for(int i=0;i<20;i++)rnd();
  int LM=2*N+tmax+1; col=malloc(sizeof(int)*LM); vid=malloc(sizeof(int)*LM); pos=malloc(sizeof(int)*3*(tmax+1));
  gam=malloc(sizeof(int)*3*(tmax+1)*R); tabu=malloc(sizeof(long)*3*(tmax+1)*R);
  for(int p=0;p<LM;p++) col[p]=cv(base[p%N]);
  if(strcmp(sf,"-")){ FILE*g=fopen(sf,"r"); int n1,r1; static char b2[1<<20]; rd(g,&n1,&r1,b2); fclose(g); for(int p=0;p<n1&&p<LM;p++) col[p]=cv(b2[p]); }
  int bestt=-1; int *bestcol=malloc(sizeof(int)*LM);
  for(t=t0;t<=tmax;t++){
    L=2*N+t; build(); memset(tabu,0,sizeof(long)*nv*R);
    long cost=0; for(int i=0;i<nv;i++) cost+=gam[i*R+col[pos[i]]]; // each violated AP counted once per var in it (>=1)
    long it; long c=cost;
    for(it=0;it<iters&&c>0;it++){
      int bi=-1,bc=-1; long bd=1L<<40; int nb=0;
      for(int i=0;i<nv;i++){int p=pos[i]; int g0=gam[i*R+col[p]]; if(!g0) continue;
        for(int cc=0;cc<R;cc++){ if(cc==col[p]) continue; long d=gam[i*R+cc]-g0; if(tabu[(long)i*R+cc]>it && c+d>0) continue;
          if(d<bd){bd=d;bi=i;bc=cc;nb=1;} else if(d==bd&&rnd()%(++nb)==0){bi=i;bc=cc;} } }
      if(bi<0) continue;
      int p=pos[bi]; tabu[(long)bi*R+col[p]]=it+5+rnd()%15; setcol(p,bc);
      c=0; for(int i=0;i<nv;i++) c+=gam[i*R+col[pos[i]]]; // recount (cheap: nv)
    }
    if(c>0){ fprintf(stderr,"t=%d failed (left %ld)\n",t,c); break; }
    bestt=t; memcpy(bestcol,col,sizeof(int)*L); fprintf(stderr,"t=%d ok it=%ld\n",t,it);
    col[2*N+t]=cv(base[t%N]); // next position starts periodic
  }
  if(bestt>=0){ int Lb=2*N+bestt; FILE*o=fopen(out,"w"); fprintf(o,"%d %d",Lb,R); for(int i=0;i<R;i++)fprintf(o," 3"); fprintf(o,"\n");
    for(int p=0;p<Lb;p++){int cc=bestcol[p]; fputc(cc<10?'0'+cc:'a'+cc-10,o);} fputc('\n',o); fclose(o); }
  printf("best t=%d L=%d\n",bestt,bestt>=0?2*N+bestt:0); return 0; }
