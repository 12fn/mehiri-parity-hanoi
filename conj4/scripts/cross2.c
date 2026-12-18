// cross.c -- boundary.c of ../../scripts (unchanged computation) plus a listing of all optimal crossings of the largest disc; usage: cross M MC [SLACK [EXTRA]]   (EXTRA=1: also the crossings for n = M+2, Dir only, from rows of level M+1)
// boundary.c -- exact distances (and geodesic counts) in Mehiri's parity-constrained 4-peg Hanoi graph,
// computed by the gate recursion on the boundary family (proof.md, Sections 2-3).
//
//   usage: boundary M [MC]
//     builds the exact metric on the boundary family B_m for m = 1..M, and the number of geodesics for m <= MC (default 0),
//     and prints, for every n <= M+1, for the objectives (a),(b),(c),(d):
//        direct = length of a shortest solution in which disc n moves exactly once,
//        detour = length of a shortest solution in which disc n moves exactly twice,
//        (count = number of shortest solutions, for n <= MC+1)
//
// Encoding: disc i (1 = smallest) has digit 0 = N1, 1 = its own parity peg, 2 = N2; class(i) = i mod 2.
// B_m = {sep} U G(m,c,j), c in {0,1}, j in {0,2};  G(m,c,j) = states with all class-c discs on N_j and every other disc on N_j or its parity peg.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <omp.h>
typedef unsigned __int128 u128;
typedef struct { int m; uint32_t N; uint64_t *code; uint32_t *par; uint8_t *top; uint32_t *G[2][3]; uint32_t g[2][3]; uint32_t sep; uint16_t *D; uint64_t *C; } Level;
static uint64_t P3[41];
static int cmp64(const void*a,const void*b){ uint64_t x=*(const uint64_t*)a,y=*(const uint64_t*)b; return x<y?-1:x>y; }
static uint32_t find(const Level*L,uint64_t c){ uint32_t lo=0,hi=L->N; while(lo<hi){ uint32_t mid=(lo+hi)/2; if(L->code[mid]<c) lo=mid+1; else hi=mid; } if(lo>=L->N||L->code[lo]!=c){fprintf(stderr,"state not found\n");exit(1);} return lo; }
static uint64_t gate_code(int m,int c,int j,uint64_t mask){ // mask bit t = t-th free disc (ascending) sits on its parity peg
  uint64_t v=0; int t=0; for(int i=1;i<=m;i++){ int d=j; if(i%2!=c){ if((mask>>t)&1) d=1; t++; } v+=d*P3[i-1]; } return v; }
static void build_level(Level*L,int m,const Level*prev){
  L->m=m; uint64_t cap=1; for(int c=0;c<2;c++){ int fr=0; for(int i=1;i<=m;i++) if(i%2!=c) fr++; cap+=2*((uint64_t)1<<fr); }
  uint64_t *tmp=malloc(cap*8); uint64_t k=0; uint64_t sepc=0; for(int i=0;i<m;i++) sepc+=P3[i]; tmp[k++]=sepc;
  for(int c=0;c<2;c++) for(int j=0;j<=2;j+=2){ int fr=0; for(int i=1;i<=m;i++) if(i%2!=c) fr++; for(uint64_t mk=0;mk<((uint64_t)1<<fr);mk++) tmp[k++]=gate_code(m,c,j,mk); }
  qsort(tmp,k,8,cmp64); uint64_t u=0; for(uint64_t i=0;i<k;i++) if(i==0||tmp[i]!=tmp[i-1]) tmp[u++]=tmp[i];
  L->N=u; L->code=tmp; L->sep=find(L,sepc);
  for(int c=0;c<2;c++) for(int j=0;j<=2;j+=2){ int fr=0; for(int i=1;i<=m;i++) if(i%2!=c) fr++; L->g[c][j]=(uint32_t)1<<fr; L->G[c][j]=malloc(4*(size_t)L->g[c][j]);
    for(uint64_t mk=0;mk<L->g[c][j];mk++) L->G[c][j][mk]=find(L,gate_code(m,c,j,mk)); }
  L->par=malloc(4*(size_t)u); L->top=malloc(u);
  for(uint64_t i=0;i<u;i++){ if(m>0){ L->top[i]=tmp[i]/P3[m-1]; L->par[i]=find(prev,tmp[i]%P3[m-1]); } else { L->top[i]=0; L->par[i]=0; } }
  L->D=NULL; L->C=NULL; }
static inline uint32_t minsum(const uint16_t*a,const uint16_t*b,size_t n){ uint32_t m=0xffffffffu; for(size_t t=0;t<n;t++){ uint32_t s=(uint32_t)a[t]+b[t]; if(s<m) m=s; } return m; }
static inline uint32_t minsum32(const uint32_t*a,const uint16_t*b,size_t n){ uint32_t m=0xffffffffu; for(size_t t=0;t<n;t++){ uint32_t s=a[t]+b[t]; if(s<m) m=s; } return m; }
// work arrays for one recursion step from level prev (m-1) for a top disc of class c
typedef struct { const Level*prev; int c; uint16_t *RG[3]; uint32_t *T2; uint64_t *TC; uint32_t *S[3]; uint64_t *SC[3]; int counts; } Work;
static uint64_t mul_chk(u128 a){ if(a>(u128)0xffffffffffffffffULL){ fprintf(stderr,"count overflow\n"); exit(2);} return (uint64_t)a; }
static void prep(Work*W,const Level*prev,int c,int counts){
  W->prev=prev; W->c=c; W->counts=counts; uint32_t Np=prev->N; const uint16_t*D=prev->D; const uint64_t*C=prev->C;
  for(int j=0;j<=2;j+=2){ uint32_t g=prev->g[c][j]; const uint32_t*G=prev->G[c][j]; W->RG[j]=malloc((size_t)Np*g*2);
    #pragma omp parallel for schedule(static)
    for(uint32_t a=0;a<Np;a++){ const uint16_t*row=D+(size_t)a*Np; uint16_t*o=W->RG[j]+(size_t)a*g; for(uint32_t t=0;t<g;t++) o[t]=row[G[t]]; }
    W->S[j]=malloc((size_t)Np*4); W->SC[j]=counts?malloc((size_t)Np*8):NULL;
    #pragma omp parallel for schedule(dynamic,64)
    for(uint32_t y=0;y<Np;y++){ const uint16_t*a=W->RG[j]+(size_t)prev->sep*g,*b=W->RG[j]+(size_t)y*g; uint32_t mn=minsum(a,b,g); W->S[j][y]=mn;
      if(counts){ u128 s=0; for(uint32_t t=0;t<g;t++) if((uint32_t)a[t]+b[t]==mn) s+=(u128)C[(size_t)prev->sep*Np+G[t]]*C[(size_t)G[t]*Np+y]; W->SC[j][y]=mul_chk(s); } } }
  // T2[a][t2] = min_{t1} D[a][G2[t1]] + D[G2[t1]][G0[t2]]   (first leg into gate (c,2), second leg gate (c,2) -> gate (c,0))
  uint32_t g2=prev->g[c][2], g0=prev->g[c][0]; const uint32_t*G2=prev->G[c][2],*G0=prev->G[c][0];
  uint16_t *M=malloc((size_t)g0*g2*2);   // M[t2][t1] = D[G0[t2]][G2[t1]]
  #pragma omp parallel for schedule(static)
  for(uint32_t t2=0;t2<g0;t2++) for(uint32_t t1=0;t1<g2;t1++) M[(size_t)t2*g2+t1]=D[(size_t)G0[t2]*Np+G2[t1]];
  W->T2=malloc((size_t)Np*g0*4); W->TC=counts?malloc((size_t)Np*g0*8):NULL;
  #pragma omp parallel for schedule(dynamic,16)
  for(uint32_t a=0;a<Np;a++){ const uint16_t*ra=W->RG[2]+(size_t)a*g2; for(uint32_t t2=0;t2<g0;t2++){ const uint16_t*rb=M+(size_t)t2*g2; uint32_t mn=minsum(ra,rb,g2);
      W->T2[(size_t)a*g0+t2]=mn;
      if(counts){ u128 s=0; for(uint32_t t1=0;t1<g2;t1++) if((uint32_t)ra[t1]+rb[t1]==mn) s+=(u128)C[(size_t)a*Np+G2[t1]]*C[(size_t)G2[t1]*Np+G0[t2]]; W->TC[(size_t)a*g0+t2]=mul_chk(s); } } }
  free(M); }
static void unprep(Work*W){ for(int j=0;j<=2;j+=2){ free(W->RG[j]); free(W->S[j]); free(W->SC[j]); } free(W->T2); free(W->TC); }
// pair evaluation: top digits p (source side, restriction ip) and q (target side, restriction kp), p != q.
static void eval(const Work*W,int p,uint32_t ip,int q,uint32_t kp,uint32_t*direct,uint32_t*detour,uint64_t*cdir,uint64_t*cdet){
  const Level*prev=W->prev; uint32_t Np=prev->N; const uint16_t*D=prev->D; const uint64_t*C=prev->C; int c=W->c; int cn=W->counts; uint32_t sep=prev->sep;
  if(p==1){ eval(W,q,kp,p,ip,direct,detour,cdir,cdet); return; }       // symmetric (distances and counts are symmetric)
  if(p==2&&q==0){ eval(W,q,kp,p,ip,direct,detour,cdir,cdet); return; }
  if(q==1){ // p in {0,2} -> parity peg.  direct gate: (c, 2-p).  detour p -> 2-p (sep) -> P via gate (c,p)
    int j=2-p; uint32_t g=prev->g[c][j]; const uint32_t*G=prev->G[c][j]; const uint16_t*a=W->RG[j]+(size_t)ip*g,*b=W->RG[j]+(size_t)kp*g; uint32_t mn=minsum(a,b,g);
    *direct=mn+1; *detour=(uint32_t)D[(size_t)ip*Np+sep]+1+W->S[p][kp]+1;
    if(cn){ u128 s=0; for(uint32_t t=0;t<g;t++) if((uint32_t)a[t]+b[t]==mn) s+=(u128)C[(size_t)ip*Np+G[t]]*C[(size_t)G[t]*Np+kp]; *cdir=mul_chk(s);
            *cdet=mul_chk((u128)C[(size_t)ip*Np+sep]*W->SC[p][kp]); }
    return; }
  // p=0, q=2: direct via sep; detour 0 -> P (gate (c,2)) -> 2 (gate (c,0))
  { uint32_t g0=prev->g[c][0]; const uint32_t*G0=prev->G[c][0]; const uint32_t*a=W->T2+(size_t)ip*g0; const uint16_t*b=W->RG[0]+(size_t)kp*g0; uint32_t mn=minsum32(a,b,g0);
    *direct=(uint32_t)D[(size_t)ip*Np+sep]+1+D[(size_t)sep*Np+kp]; *detour=mn+2;
    if(cn){ *cdir=mul_chk((u128)C[(size_t)ip*Np+sep]*C[(size_t)sep*Np+kp]); u128 s=0; for(uint32_t t=0;t<g0;t++) if((uint32_t)a[t]+b[t]==mn) s+=(u128)W->TC[(size_t)ip*g0+t]*C[(size_t)G0[t]*Np+kp]; *cdet=mul_chk(s); } } }
static uint64_t pure_code(int m,int po,int pe){ uint64_t v=0; for(int i=1;i<=m;i++) v+=(uint64_t)(i%2?po:pe)*P3[i-1]; return v; }
static int SLACK=0, EXTRA=0;
int main(int argc,char**argv){ if(argc>3) SLACK=atoi(argv[3]); if(argc>4) EXTRA=atoi(argv[4]); if(argc<2){fprintf(stderr,"usage: boundary M [MC]\n");return 1;} int M=atoi(argv[1]); int MC=argc>2?atoi(argv[2]):0;
  P3[0]=1; for(int i=1;i<=40;i++) P3[i]=P3[i-1]*3;
  Level *L=calloc(M+2,sizeof(Level)); build_level(&L[0],0,NULL); L[0].D=calloc(1,2); L[0].C=malloc(8); L[0].C[0]=1;
  printf("# n : objective direct detour [count]   (optimum = min(direct,detour); Conjecture 1 for this n and objective <=> direct < detour)\n");
  for(int m=1;m<=M+1;m++){ const Level*prev=&L[m-1]; int c=m%2; int counts=(m-1<=MC); double t0=omp_get_wtime();
    Work W; prep(&W,prev,c,counts);
    // objectives for n = m
    { static const char*nm="abcd"; int tp[4][2]={{2,2},{1,1},{1,2},{2,1}}; uint32_t ip=find(prev,pure_code(m-1,0,0));
      for(int o=0;o<4;o++){ int q=(m%2)?tp[o][0]:tp[o][1]; uint32_t kp=find(prev,pure_code(m-1,tp[o][0],tp[o][1])); uint32_t di,de; uint64_t cd=0,ce=0; eval(&W,0,ip,q,kp,&di,&de,&cd,&ce);
        printf("n=%d %c direct=%u detour=%u",m,nm[o],di,de); if(counts) printf(" count=%llu",(unsigned long long)((di<=de?cd:0)+(de<=di?ce:0))); printf("\n");
        if(q==1 && m>=2){ /* list every optimal crossing z in the gate (c,2): digits of z from disc m-1 down to disc 1, d(0,z), d(z,t'), N(0,z), N(z,t') */
          uint32_t g=prev->g[c][2]; const uint32_t*G=prev->G[c][2]; uint32_t Np=prev->N;
          for(uint32_t t=0;t<g;t++){ uint32_t zi=G[t]; uint32_t d1=prev->D[(size_t)ip*Np+zi], d2=prev->D[(size_t)zi*Np+kp];
            if(d1+d2+1<=di+SLACK){ printf("  cross n=%d %c z=",m,nm[o]); for(int i=m-1;i>=1;i--) printf("%d",(int)((prev->code[zi]/P3[i-1])%3));
              printf(" d1=%u d2=%u excess=%d",d1,d2,(int)(d1+d2+1)-(int)di); if(counts) printf(" N1=%llu N2=%llu",(unsigned long long)prev->C[(size_t)ip*Np+zi],(unsigned long long)prev->C[(size_t)zi*Np+kp]); printf("\n"); } }
          /* excess profile: the gate element with index t has its j-th free disc (ascending, j=0..fr-1) on the parity peg iff bit j of t is set.
             zstar = ref (see below).  minexc[j] = min excess over z whose highest free disc differing from zstar is the j-th one. */
          { int fr=0; while(((uint32_t)1<<fr)<g) fr++; uint32_t full=g-1; uint32_t nmin=0; uint32_t ref=(o==1)?full:(full>>1); /* candidate unique crossing: (b) all free discs on the parity peg; (c),(d): all but the largest free disc */ printf("  profile n=%d %c free=%d minexcess_by_highest_differing_free_disc:",m,nm[o],fr);
            for(int j=0;j<fr;j++){ uint32_t best=0xffffffffu; for(uint32_t t=0;t<g;t++){ uint32_t df=(t^ref)&full; if(df==0||(df>>j)!=1) continue; uint32_t zi=G[t]; uint32_t e=(uint32_t)prev->D[(size_t)ip*Np+zi]+prev->D[(size_t)zi*Np+kp]+1-di; if(e<best) best=e; } printf(" %u",best); }
            for(uint32_t t=0;t<g;t++){ uint32_t zi=G[t]; if((uint32_t)prev->D[(size_t)ip*Np+zi]+prev->D[(size_t)zi*Np+kp]+1==di) nmin++; }
            printf("  optimal_crossings=%u zstar_excess=%d\n",nmin,(int)((uint32_t)prev->D[(size_t)ip*Np+G[ref]]+prev->D[(size_t)G[ref]*Np+kp]+1)-(int)di); } } } fflush(stdout); }
    if(m==M+1 && EXTRA){ /* one more level, rows only: crossings of disc n = M+2 from d_{M+1}(0,z), d_{M+1}(z,sep), d_{M+1}(z,t') for z in the gate, all computed from level M */
      Level X; build_level(&X,m,prev); int n=m+1; int c2=n%2; uint32_t g=X.g[c2][2]; const uint32_t*G=X.G[c2][2]; uint32_t Np=prev->N;
      uint64_t tcode[2]; char tn[2]; tcode[0]=0; for(int i=0;i<m;i++) tcode[0]+=P3[i]; tn[0]='b';
      if(n%2){ tcode[1]=pure_code(m,1,2); tn[1]='c'; } else { tcode[1]=pure_code(m,2,1); tn[1]='d'; }
      uint32_t s0=find(&X,pure_code(m,0,0)); uint32_t *d1=malloc(4*(size_t)g), *d2=malloc(4*(size_t)g);
      #pragma omp parallel for schedule(dynamic,16)
      for(uint32_t t=0;t<g;t++){ uint32_t zi=G[t]; int p=X.top[s0], q=X.top[zi]; uint32_t di,de; uint64_t a=0,b=0;
        if(p==q) d1[t]=prev->D[(size_t)X.par[s0]*Np+X.par[zi]]; else { eval(&W,p,X.par[s0],q,X.par[zi],&di,&de,&a,&b); d1[t]=di<de?di:de; } }
      for(int o=0;o<2;o++){ uint32_t ti=find(&X,tcode[o]); uint32_t best=0xffffffffu;
        #pragma omp parallel for schedule(dynamic,16)
        for(uint32_t t=0;t<g;t++){ uint32_t zi=G[t]; int p=X.top[zi], q=X.top[ti]; uint32_t di,de; uint64_t a=0,b=0;
          if(p==q) d2[t]=prev->D[(size_t)X.par[zi]*Np+X.par[ti]]; else { eval(&W,p,X.par[zi],q,X.par[ti],&di,&de,&a,&b); d2[t]=di<de?di:de; } }
        for(uint32_t t=0;t<g;t++) if(d1[t]+d2[t]+1<best) best=d1[t]+d2[t]+1;
        printf("n=%d %c direct=%u detour=NA\n",n,tn[o],best);
        for(uint32_t t=0;t<g;t++) if(d1[t]+d2[t]+1<=best+SLACK){ printf("  cross n=%d %c z=",n,tn[o]); for(int i=m;i>=1;i--) printf("%d",(int)((X.code[G[t]]/P3[i-1])%3)); printf(" d1=%u d2=%u excess=%d\n",d1[t],d2[t],(int)(d1[t]+d2[t]+1)-(int)best); }
        { int fr=0; while(((uint32_t)1<<fr)<g) fr++; uint32_t full=g-1; uint32_t nmin=0; uint32_t ref=(o==0)?full:(full>>1); printf("  profile n=%d %c free=%d minexcess_by_highest_differing_free_disc:",n,tn[o],fr);
          for(int j=0;j<fr;j++){ uint32_t bst=0xffffffffu; for(uint32_t t=0;t<g;t++){ uint32_t df=(t^ref)&full; if(df==0||(df>>j)!=1) continue; uint32_t e=d1[t]+d2[t]+1-best; if(e<bst) bst=e; } printf(" %u",bst); }
          for(uint32_t t=0;t<g;t++) if(d1[t]+d2[t]+1==best) nmin++;
          printf("  optimal_crossings=%u zstar_excess=%d\n",nmin,(int)(d1[ref]+d2[ref]+1)-(int)best); } }
      fflush(stdout); }
    if(m<=M){ Level*cur=&L[m]; build_level(cur,m,prev); uint32_t N=cur->N; cur->D=malloc((size_t)N*N*2); int cc=(m<=MC); if(cc) cur->C=malloc((size_t)N*N*8);
      uint32_t Np=prev->N; uint32_t mx=0;
      #pragma omp parallel for schedule(dynamic,8) reduction(max:mx)
      for(uint32_t i=0;i<N;i++){ int p=cur->top[i]; uint32_t ip=cur->par[i];
        for(uint32_t k=i;k<N;k++){ int q=cur->top[k]; uint32_t kp=cur->par[k]; uint32_t d; uint64_t cn=0;
          if(p==q){ d=prev->D[(size_t)ip*Np+kp]; if(cc) cn=prev->C[(size_t)ip*Np+kp]; }
          else { uint32_t di,de; uint64_t cd=0,ce=0; eval(&W,p,ip,q,kp,&di,&de,&cd,&ce); d=di<de?di:de; if(cc) cn=mul_chk((u128)(di<=de?cd:0)+(de<=di?ce:0)); }
          if(d>65535){fprintf(stderr,"distance overflow\n");exit(3);} if(d>mx) mx=d;
          cur->D[(size_t)i*N+k]=d; cur->D[(size_t)k*N+i]=d; if(cc){ cur->C[(size_t)i*N+k]=cn; cur->C[(size_t)k*N+i]=cn; } } }
      fprintf(stderr,"level %d: |B|=%u max boundary distance %u  (%.1fs)\n",m,N,mx,omp_get_wtime()-t0);
      if(mx>32767 && m<M){ fprintf(stderr,"note: distances exceed 32767; 32-bit sums are used throughout, ok\n"); } }
    unprep(&W);
    if(m>=2){ free(L[m-2].D); L[m-2].D=NULL; free(L[m-2].C); L[m-2].C=NULL; } }
  return 0; }
