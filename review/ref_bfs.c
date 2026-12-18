// Independent referee BFS. Physical model of Section 1: pegs N1(0), N2(2), O(1), E(3).
// digit of disc i (1..n): 0=N1, 1=own parity peg, 2=N2.
// Part A: plain BFS from 0^n on 3^n states: prints B_n, optimum of a,b,c,d, and d(0^n,z) for z in T_n=G_n(c,2).
// Part B: layered BFS on (state, number of moves of disc n in {0,1,2}); moves of disc n beyond 2 are dropped.
//         prints Dir (exactly one move of disc n) and Det (exactly two) for the four objectives.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
static int n; static uint32_t P[20];
static inline int phys(int disc,int pos){ return pos==1 ? ((disc&1)?1:3) : pos; }
// generate neighbours of code s; out arrays: new code, moved disc
static int gen(uint32_t s, uint32_t *out, int *md){
    int top[4]={99,99,99,99}; int dig[20]; uint32_t t=s; int cnt=0;
    for(int i=1;i<=n;i++){ dig[i]=t%3; t/=3; int p=phys(i,dig[i]); if(top[p]==99) top[p]=i; }
    for(int p=0;p<4;p++){ int i=top[p]; if(i==99) continue;
        for(int b=0;b<3;b++){ if(b==dig[i]) continue; int q=phys(i,b); if(top[q]>i){ out[cnt]=s+(b-dig[i])*P[i-1]; md[cnt]=i; cnt++; } } }
    return cnt;
}
int main(int argc,char**argv){
    n=atoi(argv[1]); P[0]=1; for(int i=1;i<20;i++) P[i]=P[i-1]*3;
    uint32_t N=P[n];
    uint32_t tgt[4]={0,0,0,0}; // a: all 2; b: all 1; c: odd 1, even 2; d: odd 2, even 1
    for(int i=1;i<=n;i++){ tgt[0]+=2*P[i-1]; tgt[1]+=P[i-1]; tgt[2]+=((i&1)?1:2)*P[i-1]; tgt[3]+=((i&1)?2:1)*P[i-1]; }
    uint32_t nb[16]; int md[16];
    { // Part A
        uint16_t *d=malloc((size_t)N*2); memset(d,0xff,(size_t)N*2); uint32_t *q=malloc((size_t)N*4); size_t h=0,t=0;
        d[0]=0; q[t++]=0;
        while(h<t){ uint32_t s=q[h++]; int c=gen(s,nb,md); for(int j=0;j<c;j++) if(d[nb[j]]==0xffff){ d[nb[j]]=d[s]+1; q[t++]=nb[j]; } }
        if(t!=N){ printf("ERROR not connected\n"); return 1; }
        printf("OPT n=%d a=%d b=%d c=%d d=%d\n",n,d[tgt[0]],d[tgt[1]],d[tgt[2]],d[tgt[3]]);
        // T_n = G_n(c,2), c = class other than class of n; phi = class of n
        int f=(n+1)/2; int phid[20]; int k=0; for(int i=n;i>=1;i-=2) phid[k++]=i; // phi discs, largest first
        // reverse to smallest first
        for(int a=0;a<f/2;a++){int tmp=phid[a];phid[a]=phid[f-1-a];phid[f-1-a]=tmp;}
        uint32_t base=0; for(int i=n-1;i>=1;i-=2) base+=2*P[i-1];
        for(uint32_t m=0;m<(1u<<f);m++){ uint32_t s=base; char buf[32];
            for(int a=0;a<f;a++){ int v=((m>>a)&1)?2:1; s+=v*P[phid[a]-1]; buf[a]='0'+v; } buf[f]=0;
            printf("T n=%d zphi=%s d=%d\n",n,buf,d[s]); }
        free(d); free(q);
    }
    { // Part B
        size_t M=(size_t)N*3; uint16_t *d=malloc(M*2); memset(d,0xff,M*2); uint32_t *q=malloc(M*4); size_t h=0,t=0;
        d[0]=0; q[t++]=0;
        while(h<t){ uint32_t x=q[h++]; uint32_t L=x/N, s=x%N; int c=gen(s,nb,md);
            for(int j=0;j<c;j++){ uint32_t L2=L+(md[j]==n); if(L2>2) continue; uint32_t y=L2*N+nb[j];
                if(d[y]==0xffff){ d[y]=d[x]+1; q[t++]=y; } } }
        const char *nm="abcd";
        for(int o=0;o<4;o++){ int dir=d[(size_t)N+tgt[o]], det=d[(size_t)2*N+tgt[o]], zero=d[tgt[o]];
            printf("DD n=%d %c dir=%d det=%d zero=%d\n",n,nm[o],dir,det,zero); }
        free(d); free(q);
    }
    return 0;
}
