/* Monte-Carlo simulation of the ratio test of integer least squares.
   stdin:  n, samples, seed, L (n x n, unit lower triangular, Q = L' D L), D
   stdout: the number of wrong solutions and their ratios, then a histogram of all ratios */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXN 80
static uint64_t s[2];
static inline uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static inline uint64_t nxt(void){uint64_t a=s[0],b=s[1],r=a+b;b^=a;s[0]=rotl(a,24)^b^(b<<16);s[1]=rotl(b,37);return r;}
static inline double uni(void){return ((nxt()>>11)+0.5)*(1.0/9007199254740992.0);}
static double gauss(void){static int h=0;static double g;if(h){h=0;return g;}double u=sqrt(-2*log(uni())),v=6.283185307179586*uni();g=u*sin(v);h=1;return u*cos(v);}
static double L[MAXN][MAXN],D[MAXN];
static int n;
/* two best integer vectors, search from level n-1 down; returns 1 if the best is not zero */
static int ils(const double*a,double*best,double*second){
  static double S[MAXN][MAXN];double dist[MAXN],zb[MAXN],z[MAXN],step[MAXN],sc[2]={1e300,1e300};int wrong=0;
  int k=n-1;memset(S[k],0,sizeof(double)*n);dist[k]=0;zb[k]=a[k];z[k]=rint(zb[k]);double y=zb[k]-z[k];step[k]=y>0?1:-1;
  double maxd=1e300;
  for(;;){double nd=dist[k]+y*y/D[k];
    if(nd<maxd){
      if(k){k--;dist[k]=nd;for(int j=0;j<=k;j++)S[k][j]=S[k+1][j]+(z[k+1]-zb[k+1])*L[k+1][j];
        zb[k]=a[k]+S[k][k];z[k]=rint(zb[k]);y=zb[k]-z[k];step[k]=y>0?1:-1;}
      else{ if(nd<sc[0]){sc[1]=sc[0];sc[0]=nd;wrong=0;for(int j=0;j<n;j++)if(z[j]!=0){wrong=1;break;}}
            else sc[1]=nd;
            maxd=sc[1];z[0]+=step[0];y=zb[0]-z[0];step[0]=-step[0]-(step[0]>0?1:-1);}
    }else{ if(k==n-1)break;k++;z[k]+=step[k];y=zb[k]-z[k];step[k]=-step[k]-(step[k]>0?1:-1);}
  }
  *best=sc[0];*second=sc[1];return wrong;}
int main(void){long N;unsigned long seed;
  while(scanf("%d %ld %lu",&n,&N,&seed)==3){
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(scanf("%lf",&L[i][j])!=1)return 1;
    for(int i=0;i<n;i++)if(scanf("%lf",&D[i])!=1)return 1;
    s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)nxt();
    long nw=0,hist[200]={0};static double wr[4000000];
    for(long q=0;q<N;q++){double e[MAXN],a[MAXN];for(int i=0;i<n;i++)e[i]=gauss()*sqrt(D[i]);
      for(int j=0;j<n;j++){double v=0;for(int i=j;i<n;i++)v+=L[i][j]*e[i];a[j]=v;}
      double b,c;int w=ils(a,&b,&c);double r=b>0?c/b:1e9;
      int h=(int)((r-1)*20);if(h>199)h=199;hist[h]++;if(w)wr[nw++]=r;}
    printf("%ld",nw);for(long i=0;i<nw;i++)printf(" %.5g",wr[i]);printf("\n");
    for(int i=0;i<200;i++)printf("%ld ",hist[i]);printf("\n");fflush(stdout);}
  return 0;}
