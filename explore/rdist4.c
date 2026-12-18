// rdist3 n r : sources = pure states (9); targets = boundary states (gate elements: one class all on N_j, other class each on N_j or P).
// compare full vs restricted distance (move of disc i only if discs 1..i-1-r pure).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int n,R; uint64_t P[40];
int RB=0;
static inline int purelen(uint64_t v){ int f[2]={-1,-1}; for(int i=RB;i<n;i++){ int d=(v/P[i])%3; int c2=i%2; if(f[c2]<0) f[c2]=d; else if(f[c2]!=d) return i; } return n; }
static inline int nbrs(uint64_t v, uint64_t*out, int restr){
  static const int phys[2][3]={{0,1,3},{0,2,3}}; int top[4]={n,n,n,n}; uint64_t r=v; int c=0; int dg[40];
  for(int i=0;i<n;i++){ dg[i]=r%3; int pg=phys[(i+1)%2][r%3]; r/=3; if(top[pg]==n) top[pg]=i; }
  int pure=restr?purelen(v):n;
  for(int pg=0;pg<4;pg++){ int i=top[pg]; if(i==n) continue; if(restr && i-R>pure) continue; int par=(i+1)%2; int cur=dg[i];
    for(int g=0;g<3;g++){ if(g==cur) continue; int q=phys[par][g]; if(top[q]<i) continue; out[c]=v+(int64_t)(g-cur)*(int64_t)P[i]; c++; } }
  return c; }
void bfs(uint64_t src,uint16_t*D,int restr,uint64_t*A,uint64_t*B){ uint64_t N=P[n]; memset(D,0xff,N*2); uint64_t na=0,nb; D[src]=0; A[na++]=src; int d=0;
  while(na){ nb=0; d++; for(uint64_t e=0;e<na;e++){ uint64_t o[12]; int k=nbrs(A[e],o,restr); for(int j=0;j<k;j++) if(D[o[j]]==0xffff){D[o[j]]=d;B[nb++]=o[j];} } uint64_t*t=A;A=B;B=t;na=nb; } }
int isgate(uint64_t v){ // one class all on j (0 or 2), other class each in {j,1}
  for(int j=0;j<=2;j+=2){ int ok=1,all[2]={1,1}; for(int i=0;i<n;i++){ int d=(v/P[i])%3; if(d!=j&&d!=1){ok=0;break;} if(d!=j) all[i%2]=0; } if(ok&&(all[0]||all[1])) return 1; }
  return 0; }
int main(int argc,char**argv){ n=atoi(argv[1]); R=atoi(argv[2]); RB=atoi(argv[3]); P[0]=1; for(int i=1;i<40;i++)P[i]=P[i-1]*3; uint64_t N=P[n];
  uint16_t *D=malloc(N*2),*E=malloc(N*2); uint64_t *A=malloc(N*8),*B=malloc(N*8);
  for(int xo=0;xo<3;xo++) for(int xe=0;xe<3;xe++){ uint64_t t=0; for(int i=0;i<n;i++) t+=((i%2==0)?xo:xe)*P[i];
    bfs(t,D,0,A,B); bfs(t,E,1,A,B); uint64_t bad=0,tot=0; int mx=0; uint64_t w=0; for(uint64_t v=0;v<N;v++) if(isgate(v)){ tot++; if(D[v]!=E[v]){ bad++; if(E[v]-D[v]>mx){mx=E[v]-D[v];w=v;} } }
    printf("n=%d r=%d source odd@%d even@%d: boundary targets %llu differing %llu maxdiff %d",n,R,xo,xe,(unsigned long long)tot,(unsigned long long)bad,mx);
    if(bad){ printf(" eg "); for(int i=n-1;i>=0;i--) printf("%d",(int)((w/P[i])%3)); printf(" full=%d restr=%d",D[w],E[w]); } printf("\n"); }
  return 0; }
