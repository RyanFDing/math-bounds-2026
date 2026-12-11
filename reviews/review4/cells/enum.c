/* review4: exact emptiness / vertex-set / simplex-volume check for every K12 Delaunay centre in the certificate.
   Input (stdin): lines "type den R a1..a12" (z = a/den in K12 coordinates, R = r2*den^2 integer).
   For each centre enumerate ALL lattice points p (Fincke-Pohst in doubles with a safety slack), then decide EXACTLY with
   integers Q(p) = (den p - a)^T G (den p - a) compared to R.  Report: #points with Q < R (must be 0), #points with Q == R,
   affine rank of those points, and for |P| == 13 the exact |det| (normalised volume) by Bareiss in __int128.
   Output text: idx type nlt neq rank absdet minQ ; binary file: the neq points (int8 x 12 each) per centre. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 12
typedef long long ll;
static ll G[N][N];
static double q[N][N];   /* LDL: Q(y) = sum_i q[i][i] (y_i + sum_{j>i} q[i][j] y_j)^2 */
static int pts[4096][N]; static int npts;
static ll Qexact(const int *x, const int *a, int den){
  ll X[N]; for(int i=0;i<N;i++) X[i]=(ll)den*x[i]-a[i];
  ll s=0; for(int i=0;i<N;i++){ ll t=0; for(int j=0;j<N;j++) t+=G[i][j]*X[j]; s+=X[i]*t; } return s; }
static ll bareiss_absdet_rank(int m, int rows[][N], int *rank){
  /* m vectors in Z^12 (rows); returns |det| if m==12 and rank 12, computes rank generally */
  __int128 M[64][N]; for(int i=0;i<m;i++) for(int j=0;j<N;j++) M[i][j]=rows[i][j];
  __int128 prev=1; int r=0; int sign=1;
  for(int c=0;c<N && r<m;c++){
    int piv=-1; for(int i=r;i<m;i++) if(M[i][c]!=0){piv=i;break;}
    if(piv<0) continue;
    if(piv!=r){ for(int j=0;j<N;j++){__int128 t=M[r][j];M[r][j]=M[piv][j];M[piv][j]=t;} sign=-sign; }
    for(int i=r+1;i<m;i++){ for(int j=c+1;j<N;j++){ M[i][j]=(M[r][c]*M[i][j]-M[i][c]*M[r][j]); if(M[i][j]%prev!=0){fprintf(stderr,"bareiss div\n");exit(3);} M[i][j]/=prev; } M[i][c]=0; }
    prev=M[r][c]; r++;
  }
  *rank=r; if(m==N && r==N){ __int128 d=prev; if(d<0) d=-d; return (ll)d; } return 0; }
int main(int argc, char **argv){
  FILE *fg=fopen(argv[1],"r"); for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(fg,"%lld",&G[i][j])!=1) return 1; fclose(fg);
  FILE *fb=fopen(argv[2],"wb");
  /* LDL in doubles */
  double A[N][N]; for(int i=0;i<N;i++) for(int j=0;j<N;j++) A[i][j]=(double)G[i][j];
  for(int i=0;i<N;i++){ q[i][i]=A[i][i]; for(int k=0;k<i;k++) q[i][i]-=q[k][k]*q[k][i]*q[k][i];
    for(int j=i+1;j<N;j++){ double s=A[i][j]; for(int k=0;k<i;k++) s-=q[k][k]*q[k][i]*q[k][j]; q[i][j]=s/q[i][i]; } }
  for(int i=0;i<N;i++) if(!(q[i][i]>0)){fprintf(stderr,"not PD\n");return 2;}
  int type, den; ll R; int a[N]; ll idx=0;
  while(scanf("%d %d %lld",&type,&den,&R)==3){
    for(int i=0;i<N;i++) if(scanf("%d",&a[i])!=1) return 1;
    double t[N]; for(int i=0;i<N;i++) t[i]=(double)a[i]/den;
    double rad=(double)R/((double)den*den)*(1.0+1e-9)+1e-9;  /* slack */
    /* Fincke-Pohst */
    int x[N]; double cc[N], B[N]; int hi[N];
    npts=0; ll nlt=0, minQ=-1; ll nvisit=0;
    int i=N-1; B[i]=rad; cc[i]=t[i];
    { double w=sqrt(B[i]/q[i][i]); x[i]=(int)ceil(cc[i]-w); hi[i]=(int)floor(cc[i]+w); }
    while(1){
      if(x[i]>hi[i]){ i++; if(i>=N) break; x[i]++; continue; }
      double y=x[i]-cc[i]; double rem=B[i]-q[i][i]*y*y;
      if(i==0){
        nvisit++;
        ll Q=Qexact(x,a,den);
        if(minQ<0||Q<minQ) minQ=Q;
        if(Q<R) nlt++;
        else if(Q==R){ if(npts>=4096){fprintf(stderr,"too many\n");return 4;} memcpy(pts[npts++],x,sizeof(x)); }
        x[0]++; continue;
      }
      int k=i-1; double c=t[k]; for(int j=i;j<N;j++) c-=q[k][j]*(x[j]-t[j]);
      cc[k]=c; B[k]=rem; double w=sqrt(rem>0?rem/q[k][k]:0); x[k]=(int)ceil(c-w); hi[k]=(int)floor(c+w); i=k;
    }
    int rank=0; ll absdet=0;
    if(npts>=1){ int dif[64][N]; int m=npts-1;
      if(m<=64){ for(int r=0;r<m;r++) for(int j=0;j<N;j++) dif[r][j]=pts[r+1][j]-pts[0][j];
        absdet=bareiss_absdet_rank(m,dif,&rank); }
      else { /* rank only, via first 64 differences is not enough: use greedy */ 
        int sel[N][N]; int ns=0; __int128 dummy; (void)dummy;
        /* incremental rank: try adding each difference */
        for(int r=1;r<npts && ns<N;r++){ int cand[64][N]; for(int s=0;s<ns;s++) memcpy(cand[s],sel[s],sizeof(sel[s]));
          for(int j=0;j<N;j++) cand[ns][j]=pts[r][j]-pts[0][j]; int rk; bareiss_absdet_rank(ns+1,cand,&rk);
          if(rk==ns+1){ memcpy(sel[ns],cand[ns],sizeof(sel[ns])); ns++; } }
        rank=ns; }
    }
    printf("%lld %d %lld %d %d %lld %lld %lld\n",idx,type,nlt,npts,rank,absdet,minQ,nvisit);
    for(int r=0;r<npts;r++){ signed char b[N]; for(int j=0;j<N;j++){ if(pts[r][j]<-127||pts[r][j]>127){fprintf(stderr,"range\n");return 5;} b[j]=(signed char)pts[r][j]; } fwrite(b,1,N,fb); }
    idx++;
  }
  fclose(fb); return 0; }
