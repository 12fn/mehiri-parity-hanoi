// minmv n : for each disc i, min number of moves of disc i over ALL paths from start to each target (0-1 BFS).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int n; uint64_t P[40];
static inline int nbrs(uint64_t v, uint64_t*out, int*disc){
  static const int phys[2][3]={{0,1,3},{0,2,3}}; int top[4]={n,n,n,n}; uint64_t r=v; int c=0;
  for(int i=0;i<n;i++){ int pg=phys[(i+1)%2][r%3]; r/=3; if(top[pg]==n) top[pg]=i; }
  for(int pg=0;pg<4;pg++){ int i=top[pg]; if(i==n) continue; int par=(i+1)%2; int cur=(v/P[i])%3;
    for(int g=0;g<3;g++){ if(g==cur) continue; int q=phys[par][g]; if(top[q]<i) continue; out[c]=v+(int64_t)(g-cur)*(int64_t)P[i]; disc[c]=i+1; c++; } }
  return c; }
int main(int argc,char**argv){ n=atoi(argv[1]); P[0]=1; for(int i=1;i<40;i++)P[i]=P[i-1]*3; uint64_t N=P[n];
  uint64_t T[4]={0,0,0,0}; for(int i=0;i<n;i++){ int d=i+1; T[0]+=2*P[i]; T[1]+=1*P[i]; T[2]+=(d%2?1:2)*P[i]; T[3]+=(d%2?2:1)*P[i]; }
  uint16_t *D=malloc(N*2); uint64_t *A=malloc(N*8),*B=malloc(N*8); long sum[4]={0,0,0,0};
  for(int di=1;di<=n;di++){ memset(D,0xff,N*2); uint64_t na=0,nb=0; D[0]=0; A[na++]=0; int d=0;
    while(na){ // expand zero-weight closure within level
      for(uint64_t e=0;e<na;e++){ uint64_t v=A[e]; uint64_t o[12]; int ds[12]; int k=nbrs(v,o,ds);
        for(int j=0;j<k;j++){ if(ds[j]==di){ if(D[o[j]]==0xffff){ /* candidate for next level, mark later */ B[nb++]=o[j]; } }
          else if(D[o[j]]==0xffff){ D[o[j]]=d; A[na++]=o[j]; } } }
      uint64_t nn=0; d++; for(uint64_t e=0;e<nb;e++){ if(D[B[e]]==0xffff){ D[B[e]]=d; A[nn++]=B[e]; } } na=nn; nb=0; }
    printf("disc %2d: %d %d %d %d\n",di,D[T[0]],D[T[1]],D[T[2]],D[T[3]]); for(int t=0;t<4;t++) sum[t]+=D[T[t]]; }
  printf("sum: %ld %ld %ld %ld\n",sum[0],sum[1],sum[2],sum[3]); return 0; }
