// dist n src out.bin [wodd weven]: Dijkstra/BFS distances from state src (decimal of base-3 code) to all states; uint32 output.
// encoding: digit i (disc i+1): 0=N1, 1=own parity peg, 2=N2. weights for odd/even disc moves (default 1 1), dial's algorithm.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
int n; uint64_t P[40];
static inline int nbrs(uint64_t v, uint64_t*out, int*disc){ // returns count
  static const int phys[2][3]={{0,1,3},{0,2,3}}; int top[4]={n,n,n,n}; uint64_t r=v; int c=0;
  for(int i=0;i<n;i++){ int pg=phys[(i+1)%2][r%3]; r/=3; if(top[pg]==n) top[pg]=i; }
  for(int pg=0;pg<4;pg++){ int i=top[pg]; if(i==n) continue; int par=(i+1)%2; int cur=(v/P[i])%3;
    for(int g=0;g<3;g++){ if(g==cur) continue; int q=phys[par][g]; if(top[q]<i) continue; out[c]=v+(int64_t)(g-cur)*(int64_t)P[i]; disc[c]=i+1; c++; } }
  return c; }
int main(int argc,char**argv){ n=atoi(argv[1]); P[0]=1; for(int i=1;i<40;i++)P[i]=P[i-1]*3; uint64_t N=P[n]; uint64_t src=strtoull(argv[2],0,10);
  int w[2]={1,1}; if(argc>5){w[1]=atoi(argv[4]);w[0]=atoi(argv[5]);} // w[d%2]
  uint32_t *D=malloc(N*4); memset(D,0xff,N*4); int W=w[0]>w[1]?w[0]:w[1];
  // dial buckets
  uint64_t **B=calloc(W+1,sizeof(*B)); uint64_t *cnt=calloc(W+1,8),*cap=calloc(W+1,8); for(int i=0;i<=W;i++){cap[i]=1<<16;B[i]=malloc(cap[i]*8);}
  D[src]=0; B[0][cnt[0]++]=src; uint32_t d=0; uint64_t remaining=1;
  while(remaining){ int b=d%(W+1); uint64_t *cur=B[b]; uint64_t c=cnt[b]; 
    // process; new entries go to other buckets only (weights>=1)
    for(uint64_t e=0;e<c;e++){ uint64_t v=cur[e]; if(D[v]!=d) continue; uint64_t o[12]; int ds[12]; int k=nbrs(v,o,ds);
      for(int j=0;j<k;j++){ uint32_t nd=d+w[ds[j]%2]; if(nd<D[o[j]]){ D[o[j]]=nd; int bb=nd%(W+1); if(cnt[bb]==cap[bb]){cap[bb]*=2;B[bb]=realloc(B[bb],cap[bb]*8);} B[bb][cnt[bb]++]=o[j]; remaining++; } } }
    remaining-=c; cnt[b]=0; d++; }
  FILE*f=fopen(argv[3],"wb"); fwrite(D,4,N,f); fclose(f); return 0; }
