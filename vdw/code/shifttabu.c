// Cyclic r-colouring of Z_N with no mono 3-AP (doubles to 1..2N), EQUIVARIANT under a multiplier group with colour shifts:
//   colour(u_i * x) = colour(x) + s_i (mod r)   for generators (u_i, s_i).   s_i = 0 is the usual colour-fixing case.
// Points of an orbit on which the shifts are inconsistent become free variables (one per point, offset 0).
// usage: shifttabu N r seed maxiter restarts u1:s1 [u2:s2 ...]
// Output: "RES N=.. r=.. V=.. F=.. T=.. B=.. best=.. iters=.." and, if best==0, "SOL <N chars base36>" (colours of 0..N-1).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static uint64_t s[2];
static inline uint64_t rnd(void){uint64_t s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static int cmp64(const void*a,const void*b){uint64_t x=*(uint64_t*)a,y=*(uint64_t*)b;return x<y?-1:x>y;}
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 2;}
  int N=atoi(argv[1]),r=atoi(argv[2]);long seed=atol(argv[3]);long maxiter=atol(argv[4]);int restarts=atoi(argv[5]);
  int ng=argc-6;long g[32];int sh[32];
  for(int i=0;i<ng;i++){char*c=strchr(argv[6+i],':');g[i]=atol(argv[6+i])%N;sh[i]=c?((atoi(c+1)%r)+r)%r:0;}
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  int *var=malloc(sizeof(int)*N),*off=malloc(sizeof(int)*N),*seen=malloc(sizeof(int)*N),*q=malloc(sizeof(int)*N);
  for(int i=0;i<N;i++)seen[i]=-1;
  int V=0,F=0;
  for(int x0=0;x0<N;x0++){ if(seen[x0]>=0)continue;
    int h=0,t=0;q[t++]=x0;seen[x0]=x0;off[x0]=0;int bad=0;
    while(h<t){int x=q[h++];for(int i=0;i<ng;i++){int y=(int)((long)x*g[i]%N);int o=(off[x]+sh[i])%r;
        if(seen[y]<0){seen[y]=x0;off[y]=o;q[t++]=y;} else if(off[y]!=o)bad=1;}}
    if(!bad){for(int i=0;i<t;i++)var[q[i]]=V;V++;}
    else{for(int i=0;i<t;i++){var[q[i]]=V++;off[q[i]]=0;F++;}}
  }
  // constraints over all APs (a, a+d, a+2d), 1<=d<=N/2. key: triple (v1<=v2<=v3 after normalising) with offsets
  // encoding: bits: type(1) | v1(20) | v2(20) | v3(20) ... offsets need extra; use two words.
  long cap=(long)N*(N/2+1);
  uint64_t *K1=malloc(sizeof(uint64_t)*2*cap);long nk=0;
  for(int a=0;a<N;a++)for(int d=1;2*d<=N;d++){
    int b=a+d;if(b>=N)b-=N;int c=b+d;if(c>=N)c-=N;
    int P[3]={a,b,c};int np=3; if(c==a)np=2;
    int vv[3],oo[3];for(int i=0;i<np;i++){vv[i]=var[P[i]];oo[i]=off[P[i]];}
    // sort by (v,o)
    for(int i=0;i<np;i++)for(int j=i+1;j<np;j++)if(vv[j]<vv[i]||(vv[j]==vv[i]&&oo[j]<oo[i])){int t=vv[i];vv[i]=vv[j];vv[j]=t;t=oo[i];oo[i]=oo[j];oo[j]=t;}
    // merge equal vars
    int uv[3],uo[3],nu=0,never=0;
    for(int i=0;i<np;i++){ if(nu>0&&uv[nu-1]==vv[i]){ if(uo[nu-1]!=oo[i])never=1; } else {uv[nu]=vv[i];uo[nu]=oo[i];nu++;} }
    if(never)continue;
    if(nu==1){printf("RES N=%d r=%d V=%d INFEASIBLE\n",N,r,V);return 0;}
    int o0=uo[0];
    uint64_t k;
    if(nu==2){ int e=((uo[1]-o0)%r+r)%r; k=((uint64_t)1<<63)|((uint64_t)uv[0]<<38)|((uint64_t)uv[1]<<12)|(uint64_t)e; }
    else { int e2=((uo[1]-o0)%r+r)%r,e3=((uo[2]-o0)%r+r)%r;
      // 21 bits per var (V < 2M), 6 bits per offset (r<64)
      k=((uint64_t)uv[0]<<42)|((uint64_t)uv[1]<<21)|(uint64_t)uv[2]; // offsets folded into separate array below
      k=(k<<0); // placeholder
      // pack offsets: use top bit=0, and store e2,e3 in a parallel structure via hashing: simpler -> mix into key
      k=((uint64_t)uv[0]<<44)|((uint64_t)uv[1]<<24)|((uint64_t)uv[2]<<4); // V<2^20
      // r<=32 needs 5 bits each: put offsets in low bits after shifting vars further is impossible in 64 bits; use two-pass key below
      K1[nk++]=k; K1[nk++]=((uint64_t)e2<<8)|(uint64_t)e3|((uint64_t)1<<62); continue; }
    K1[nk++]=k; K1[nk++]=0;
  }
  // pairs (k,extra) -> dedupe
  long np2=nk/2; uint64_t (*PK)[2]=(void*)K1;
  // sort pairs
  int cmpp(const void*a,const void*b){const uint64_t*x=a,*y=b;if(x[0]!=y[0])return x[0]<y[0]?-1:1;return x[1]<y[1]?-1:x[1]>y[1];}
  qsort(PK,np2,2*sizeof(uint64_t),cmpp);
  long nu=0;for(long i=0;i<np2;i++)if(i==0||PK[i][0]!=PK[nu-1][0]||PK[i][1]!=PK[nu-1][1]){PK[nu][0]=PK[i][0];PK[nu][1]=PK[i][1];nu++;}
  long nT=0,nB=0;for(long i=0;i<nu;i++){if(PK[i][0]>>63)nB++;else nT++;}
  // adjacency: for each var, triple entries (a,da,b,db) meaning: violated if c[a]+da == c[b]+db == c[self] ; binary (a,da): violated if c[self]==c[a]+da
  int *degT=calloc(V,sizeof(int)),*degB=calloc(V,sizeof(int));
  for(long i=0;i<nu;i++){uint64_t k=PK[i][0];if(k>>63){int u=(k>>38)&0x1FFFFFF,w=(k>>12)&0x3FFFFFF;degB[u]++;degB[w]++;}
    else{int u=(k>>44)&0xFFFFF,v=(k>>24)&0xFFFFF,w=(k>>4)&0xFFFFF;degT[u]++;degT[v]++;degT[w]++;}}
  int **adT=malloc(sizeof(int*)*V),**adB=malloc(sizeof(int*)*V);
  for(int v=0;v<V;v++){adT[v]=malloc(sizeof(int)*4*(degT[v]+1));adB[v]=malloc(sizeof(int)*2*(degB[v]+1));degT[v]=degB[v]=0;}
  #define MOD(x) ((((x)%r)+r)%r)
  for(long i=0;i<nu;i++){uint64_t k=PK[i][0];
    if(k>>63){int u=(k>>38)&0x1FFFFFF,w=(k>>12)&0x3FFFFFF,e=k&0xFFF; // c[u]+0 == c[w]+e
      adB[u][2*degB[u]]=w;adB[u][2*degB[u]+1]=e;degB[u]++;
      adB[w][2*degB[w]]=u;adB[w][2*degB[w]+1]=MOD(-e);degB[w]++;}
    else{int u=(k>>44)&0xFFFFF,v=(k>>24)&0xFFFFF,w=(k>>4)&0xFFFFF;int e2=(PK[i][1]>>8)&0xFF,e3=PK[i][1]&0xFF; // c[u]==c[v]+e2==c[w]+e3
      int*A;
      A=adT[u]+4*degT[u];A[0]=v;A[1]=e2;A[2]=w;A[3]=e3;degT[u]++;
      A=adT[v]+4*degT[v];A[0]=u;A[1]=MOD(-e2);A[2]=w;A[3]=MOD(e3-e2);degT[v]++;
      A=adT[w]+4*degT[w];A[0]=u;A[1]=MOD(-e3);A[2]=v;A[3]=MOD(e2-e3);degT[w]++;}}
  // NB: entry (a,da,b,db) for self x means colour of point-class: c[x] == c[a]+da == c[b]+db  (all relative to x's frame)
  { char*dc=getenv("DUMPCON"); if(dc){ FILE*fo=fopen(dc,"w"); fprintf(fo,"%d %ld %ld\n",V,nT,nB);
      for(long i=0;i<nu;i++){uint64_t k=PK[i][0]; if(!(k>>63)){int u=(k>>44)&0xFFFFF,v=(k>>24)&0xFFFFF,w=(k>>4)&0xFFFFF;int e2=(PK[i][1]>>8)&0xFF,e3=PK[i][1]&0xFF; if(e2||e3){fprintf(stderr,"DUMPCON needs colour-fixing\n");return 3;} fprintf(fo,"%d %d %d\n",u,v,w);}}
      for(long i=0;i<nu;i++){uint64_t k=PK[i][0]; if(k>>63){int u=(k>>38)&0x1FFFFFF,w=(k>>12)&0x3FFFFFF; fprintf(fo,"%d %d\n",u,w);}}
      fclose(fo); printf("DUMPED V=%d T=%ld B=%ld\n",V,nT,nB); return 0; } }
  int *col=malloc(sizeof(int)*V),*bestcol=malloc(sizeof(int)*V);int *gam=malloc(sizeof(int)*(long)V*r);long *tabu=malloc(sizeof(long)*(long)V*r);
  long gbest=1L<<60;long totit=0; long rbest=1L<<60; int *dumpcol=malloc(sizeof(int)*V);
  for(int rs=0;rs<restarts&&gbest>0;rs++){
    for(int v=0;v<V;v++)col[v]=rnd()%r;
    { char*ini=getenv("INIT"); if(ini&&rs==0){ FILE*fi=fopen(ini,"r"); static char buf[1<<20]; if(fi&&fscanf(fi,"%s",buf)==1&&(int)strlen(buf)>=N){
        for(int x=N-1;x>=0;x--){int c=buf[x]<='9'?buf[x]-'0':buf[x]-'a'+10; col[var[x]]=MOD(c-off[x]);} } if(fi)fclose(fi);} }
    memset(gam,0,sizeof(int)*(long)V*r);memset(tabu,0,sizeof(long)*(long)V*r);
    long c3=0,c2=0;
    for(int v=0;v<V;v++){
      for(int j=0;j<degT[v];j++){int*A=adT[v]+4*j;int ca=MOD(col[A[0]]+A[1]),cb=MOD(col[A[2]]+A[3]);if(ca==cb){gam[v*r+ca]++;if(col[v]==ca)c3++;}}
      for(int j=0;j<degB[v];j++){int ca=MOD(col[adB[v][2*j]]+adB[v][2*j+1]);gam[v*r+ca]++;if(col[v]==ca)c2++;}
    }
    long cost=c3/3+c2/2,best=cost;
    for(long it=1;it<=maxiter&&cost>0;it++){
      int bv=-1,bc=-1;long bd=1L<<60;int nb=0;
      for(int v=0;v<V;v++){int c0=col[v];int g0=gam[v*r+c0];if(g0==0)continue;
        for(int c=0;c<r;c++){if(c==c0)continue;long dl=gam[v*r+c]-g0;
          if(tabu[(long)v*r+c]>it&&cost+dl>=best)continue;
          if(dl<bd){bd=dl;bv=v;bc=c;nb=1;}else if(dl==bd){nb++;if(rnd()%nb==0){bv=v;bc=c;}}}}
      if(bv<0)continue;
      int v=bv,c1=col[v],c2n=bc;
      for(int j=0;j<degT[v];j++){int*A=adT[v]+4*j;int a=A[0],b=A[2],da=A[1],db=A[3];
        int ca=MOD(col[a]+da),cb=MOD(col[b]+db);
        // a's violating colour (in a's frame) when c[v]==c[b]+db: c[a] = c[v]-da
        if(cb==c1)gam[a*r+MOD(c1-da)]--; if(ca==c1)gam[b*r+MOD(c1-db)]--;
        if(cb==c2n)gam[a*r+MOD(c2n-da)]++; if(ca==c2n)gam[b*r+MOD(c2n-db)]++;}
      for(int j=0;j<degB[v];j++){int a=adB[v][2*j],da=adB[v][2*j+1];gam[a*r+MOD(c1-da)]--;gam[a*r+MOD(c2n-da)]++;}
      col[v]=c2n;cost+=bd;tabu[(long)v*r+c1]=it+3+rnd()%10+(V>60?V/20:0);
      if(cost<best){best=cost; if(cost<rbest){rbest=cost;memcpy(dumpcol,col,sizeof(int)*V);}}
      totit++;
    }
    if(best<gbest){gbest=best;if(cost==0)memcpy(bestcol,col,sizeof(int)*V);}
  }
  printf("RES N=%d r=%d V=%d F=%d T=%ld B=%ld best=%ld iters=%ld gens=",N,r,V,F,nT,nB,gbest,totit);for(int i=0;i<ng;i++)printf("%ld:%d,",g[i],sh[i]);printf("\n");
  if(getenv("DUMP")&&gbest>0&&rbest<(1L<<60)){printf("BEST ");for(int x=0;x<N;x++){int c=MOD(dumpcol[var[x]]+off[x]);putchar(c<10?'0'+c:'a'+c-10);}printf("\n");}
  if(gbest==0){printf("SOL ");for(int x=0;x<N;x++){int c=MOD(bestcol[var[x]]+off[x]);putchar(c<10?'0'+c:'a'+c-10);}printf("\n");}
  return 0;
}
