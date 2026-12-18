// rdist n r : for each pure target tau (9), BFS in full graph and in restricted graph (a move of disc i allowed only if
// discs 1..i-1-r are "pure": each parity class entirely on one position). Reports max over all states of (restricted - full) and #states differing.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int n,R; uint64_t P[40];
static inline int nbrs(uint64_t v, uint64_t*out, int restr){
  static const int phys[2][3]={{0,1,3},{0,2,3}}; int top[4]={n,n,n,n}; uint64_t r=v; int c=0; int dg[40];
  for(int i=0;i<n;i++){ dg[i]=r%3; int pg=phys[(i+1)%2][r%3]; r/=3; if(top[pg]==n) top[pg]=i; }
  // pureupto[j] = 1 if discs 0..j-1 pure
  int pure=n; { int f[2]={-1,-1}; for(int i=0;i<n;i++){ int c2=i%2; if(f[c2]<0) f[c2]=dg[i]; else if(f[c2]!=dg[i]){pure=i;break;} } } // discs 0..pure-1 are pure
  for(int pg=0;pg<4;pg++){ int i=top[pg]; if(i==n) continue; if(restr && i-R>pure) continue; int par=(i+1)%2; int cur=dg[i];
    for(int g=0;g<3;g++){ if(g==cur) continue; int q=phys[par][g]; if(top[q]<i) continue; out[c]=v+(int64_t)(g-cur)*(int64_t)P[i]; c++; } }
  return c; }
void bfs(uint64_t src,uint16_t*D,int restr,uint64_t*A,uint64_t*B){ uint64_t N=P[n]; memset(D,0xff,N*2); uint64_t na=0,nb; D[src]=0; A[na++]=src; int d=0;
  while(na){ nb=0; d++; for(uint64_t e=0;e<na;e++){ uint64_t o[12]; int k=nbrs(A[e],o,restr); for(int j=0;j<k;j++) if(D[o[j]]==0xffff){D[o[j]]=d;B[nb++]=o[j];} } uint64_t*t=A;A=B;B=t;na=nb; } }
int main(int argc,char**argv){ n=atoi(argv[1]); R=atoi(argv[2]); P[0]=1; for(int i=1;i<40;i++)P[i]=P[i-1]*3; uint64_t N=P[n];
  uint16_t *D=malloc(N*2),*E=malloc(N*2); uint64_t *A=malloc(N*8),*B=malloc(N*8);
  for(int xo=0;xo<3;xo++) for(int xe=0;xe<3;xe++){ uint64_t t=0; for(int i=0;i<n;i++) t+=((i%2==0)?xo:xe)*P[i];
    bfs(t,D,0,A,B); bfs(t,E,1,A,B); uint64_t bad=0; int mx=0; uint64_t w=0; for(uint64_t v=0;v<N;v++) if(D[v]!=E[v]){ bad++; if(E[v]-D[v]>mx){mx=E[v]-D[v];w=v;} }
    printf("n=%d r=%d target odd@%d even@%d: differing states %llu maxdiff %d",n,R,xo,xe,(unsigned long long)bad,mx);
    if(bad){ printf(" eg "); for(int i=n-1;i>=0;i--) printf("%d",(int)((w/P[i])%3)); printf(" full=%d restr=%d",D[w],E[w]); } printf("\n"); }
  return 0; }
