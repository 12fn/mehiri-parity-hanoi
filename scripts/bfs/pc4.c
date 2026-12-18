// Parity-constrained four-peg Tower of Hanoi (Mehiri, arXiv:2510.22361).
// Pegs: N1=0, E=1, O=2, N2=3. Disc d (1 = smallest) may use N1, N2 and its parity peg (E if d even, O if odd).
// State: base-3 digit per disc: 0 = N1, 1 = own parity peg, 2 = N2.  Frontier BFS from all discs on N1.
// Prints the distances to targets (a) all on N2, (b) each on parity peg, (c) odd->O, even->N2, (d) odd->N2, even->E.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc,char**argv){ int n=atoi(argv[1]); uint64_t P[40]; P[0]=1; for(int i=1;i<40;i++) P[i]=P[i-1]*3; uint64_t N=P[n];
  uint8_t *vis=calloc(N/8+1,1); uint64_t T[4]={0,0,0,0};
  for(int i=0;i<n;i++){ int d=i+1; T[0]+=2*P[i]; T[1]+=1*P[i]; T[2]+=(d%2?1:2)*P[i]; T[3]+=(d%2?2:1)*P[i]; }
  long res[4]={-1,-1,-1,-1}; int left=4;
  uint64_t ca=1<<20, cb=1<<20, na=0, nb=0, *A=malloc(ca*8), *B=malloc(cb*8); A[na++]=0; vis[0]|=1; long d=0; uint64_t tot=1;
  static const int phys[2][3]={{0,1,3},{0,2,3}}; // [parity][digit] -> physical peg (parity 0 = even)
  while(na){ nb=0;
    for(uint64_t e=0;e<na;e++){ uint64_t v=A[e]; for(int t=0;t<4;t++) if(v==T[t]&&res[t]<0){res[t]=d;left--;}
      int top[4]={n,n,n,n}; uint64_t r=v; for(int i=0;i<n;i++){ int pg=phys[(i+1)%2][r%3]; r/=3; if(top[pg]==n) top[pg]=i; }
      for(int pg=0;pg<4;pg++){ int i=top[pg]; if(i==n) continue; int par=(i+1)%2; int cur=(v/P[i])%3;
        for(int g=0;g<3;g++){ if(g==cur) continue; int q=phys[par][g]; if(top[q]<i) continue;
          uint64_t w=v+(int64_t)(g-cur)*(int64_t)P[i]; if(!(vis[w>>3]&(1<<(w&7)))){ vis[w>>3]|=1<<(w&7); if(nb==cb){cb*=2;B=realloc(B,cb*8);} B[nb++]=w; } } } }
    uint64_t *t=A;A=B;B=t; uint64_t tc=ca;ca=cb;cb=tc; na=nb; tot+=nb; if(nb) d++; }
  printf("%d %ld %ld %ld %ld ecc=%ld reached=%llu/%llu\n",n,res[0],res[1],res[2],res[3],d,(unsigned long long)tot,(unsigned long long)N); return 0; }
