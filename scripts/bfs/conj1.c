// Checks Conjecture 1 of arXiv:2510.22361 (largest disc moves exactly once in every optimal solution)
// by two BFS distance arrays per objective: a state s lies on a shortest path iff ds[s]+dt[s]=opt.
// Violation = a shortest-path state in which disc n is on the peg it should never visit.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int n; static uint64_t P[40], N; static const int phys[2][3]={{0,1,3},{0,2,3}};
static void bfs(uint64_t src, uint16_t *dist){ memset(dist,0xff,N*2); uint32_t *q=malloc(N*4); uint64_t qh=0,qt=0; dist[src]=0; q[qt++]=src;
  while(qh<qt){ uint64_t v=q[qh++]; int top[4]={n,n,n,n}; uint64_t r=v; for(int i=0;i<n;i++){ int pg=phys[(i+1)%2][r%3]; r/=3; if(top[pg]==n) top[pg]=i; }
    for(int pg=0;pg<4;pg++){ int i=top[pg]; if(i==n) continue; int par=(i+1)%2, cur=(v/P[i])%3;
      for(int g=0;g<3;g++){ if(g==cur) continue; int qq=phys[par][g]; if(top[qq]<i) continue; uint64_t w=v+(int64_t)(g-cur)*(int64_t)P[i]; if(dist[w]==0xffff){dist[w]=dist[v]+1;q[qt++]=w;} } } }
  free(q); }
int main(int argc,char**argv){ n=atoi(argv[1]); P[0]=1; for(int i=1;i<40;i++) P[i]=P[i-1]*3; N=P[n];
  uint64_t T[4]={0,0,0,0}; for(int i=0;i<n;i++){ int d=i+1; T[0]+=2*P[i]; T[1]+=1*P[i]; T[2]+=(d%2?1:2)*P[i]; T[3]+=(d%2?2:1)*P[i]; }
  uint16_t *ds=malloc(N*2), *dt=malloc(N*2); bfs(0,ds);
  int bad[4]; bad[0]=1; bad[1]=2; bad[2]=(n%2==0)?1:2; bad[3]=(n%2==1)?1:2;
  printf("n=%d",n);
  for(int t=0;t<4;t++){ bfs(T[t],dt); int opt=ds[T[t]]; uint64_t viol=0, onpath=0;
    for(uint64_t s=0;s<N;s++) if(ds[s]+dt[s]==opt){ onpath++; if((int)((s/P[n-1])%3)==bad[t]) viol++; }
    printf(" | (%c) opt=%d geodesic-states=%llu violations=%llu",'a'+t,opt,(unsigned long long)onpath,(unsigned long long)viol); }
  printf("\n"); return 0; }
