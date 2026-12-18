// rdist2 n r q: sources = states with top q discs arbitrary and rest pure; compare full vs restricted (param r) distances to all such states.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int n,R; uint64_t P[40];
static inline int purelen(uint64_t v){ int f[2]={-1,-1}; for(int i=0;i<n;i++){ int d=(v/P[i])%3; int c2=i%2; if(f[c2]<0) f[c2]=d; else if(f[c2]!=d) return i; } return n; }
static inline int nbrs(uint64_t v, uint64_t*out, int restr){
  static const int phys[2][3]={{0,1,3},{0,2,3}}; int top[4]={n,n,n,n}; uint64_t r=v; int c=0; int dg[40];
  for(int i=0;i<n;i++){ dg[i]=r%3; int pg=phys[(i+1)%2][r%3]; r/=3; if(top[pg]==n) top[pg]=i; }
  int pure=restr?purelen(v):n;
  for(int pg=0;pg<4;pg++){ int i=top[pg]; if(i==n) continue; if(restr && i-R>pure) continue; int par=(i+1)%2; int cur=dg[i];
    for(int g=0;g<3;g++){ if(g==cur) continue; int q=phys[par][g]; if(top[q]<i) continue; out[c]=v+(int64_t)(g-cur)*(int64_t)P[i]; c++; } }
  return c; }
void bfs(uint64_t src,uint16_t*D,int restr,uint64_t*A,uint64_t*B){ uint64_t N=P[n]; memset(D,0xff,N*2); uint64_t na=0,nb; D[src]=0; A[na++]=src; int d=0;
  while(na){ nb=0; d++; for(uint64_t e=0;e<na;e++){ uint64_t o[12]; int k=nbrs(A[e],o,restr); for(int j=0;j<k;j++) if(D[o[j]]==0xffff){D[o[j]]=d;B[nb++]=o[j];} } uint64_t*t=A;A=B;B=t;na=nb; } }
int main(int argc,char**argv){ n=atoi(argv[1]); R=atoi(argv[2]); int Q=atoi(argv[3]); P[0]=1; for(int i=1;i<40;i++)P[i]=P[i-1]*3; uint64_t N=P[n];
  uint16_t *D=malloc(N*2),*E=malloc(N*2); uint64_t *A=malloc(N*8),*B=malloc(N*8); uint64_t *F=malloc(N*8),nf=0;
  for(uint64_t v=0;v<N;v++) if(purelen(v)>=n-Q) F[nf++]=v;
  uint64_t bad=0,tot=0; int mx=0; uint64_t ws=0,wt=0;
  for(uint64_t a=0;a<nf;a++){ bfs(F[a],D,0,A,B); bfs(F[a],E,1,A,B); for(uint64_t b=0;b<nf;b++){ uint64_t v=F[b]; tot++; if(D[v]!=E[v]){ bad++; if(E[v]-D[v]>mx){mx=E[v]-D[v];ws=F[a];wt=v;} } } }
  printf("n=%d r=%d q=%d family %llu pairs %llu differing %llu maxdiff %d",n,R,Q,(unsigned long long)nf,(unsigned long long)tot,(unsigned long long)bad,mx);
  if(bad){ printf(" eg "); for(int i=n-1;i>=0;i--) printf("%d",(int)((ws/P[i])%3)); printf(" -> "); for(int i=n-1;i>=0;i--) printf("%d",(int)((wt/P[i])%3)); } printf("\n"); return 0; }
