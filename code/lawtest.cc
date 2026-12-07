// Independent test of Erwin's Lemma 2 (kill law) and Lemma 3 (empty-column law) on the BIT-EXACT RocksDB
// reimplementation (common.h), forced c0=1, no smash. Keys inserted in start order.
// usage: lawtest W log2m n trials seed   -> prints tables
#include "common.h"
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cmath>
#include <omp.h>
template<class CR> void run(int lg,long n,int T,uint64_t seed){
  const int W=8*sizeof(CR); uint32_t m=1u<<lg;
  // stats: kill law [first-in-col?][Q] arrivals, deps ; also stratified by prevEmpty
  std::vector<double> A(2*(W+2)*2,0),D(2*(W+2)*2,0);
  // empty law: [Q][N0?][survivedRun][prevQ class: Qprev<Q, ==, >] cols, empties
  std::vector<double> C(4*(W+2)*3,0),E(4*(W+2)*3,0);
  double runs_surv=0;
  #pragma omp parallel
  { Rib<CR,false,true,uint64_t> r(m); std::vector<std::pair<uint32_t,uint64_t>> ks(n);
    std::vector<double> lA(A.size()),lD(D.size()),lC(C.size()),lE(E.size()); double ls=0;
    std::vector<double> rC(C.size()),rE(E.size());
    #pragma omp for schedule(dynamic,1)
    for(int t=0;t<T;t++){
      r.reset(); uint64_t base=splitmix64(seed*0x9E3779B97F4A7C15ULL+t)<<16;
      for(long i=0;i<n;i++){uint64_t h=splitmix64(base+i); ks[i]={r.start(h),h};}
      std::sort(ks.begin(),ks.end());
      std::fill(rC.begin(),rC.end(),0); std::fill(rE.begin(),rE.end(),0);
      long stored=0, occlt=0; uint32_t col=0; long idx=0; bool anydep=false; int Qprev=0; bool dead=false;
      long storedle=0;
      for(col=0; col<r.num_starts; col++){
        // occlt = occupied slots < col (final)
        int Q0 = (int)(stored - occlt);   // pending before arrivals at col
        int first=1; long Nc=0;
        while(idx<n && ks[idx].first==col){
          int Q=(int)(stored-occlt);
          if(!dead){ int pe=0; size_t o=((first*2+pe)*(W+2)+Q); lA[o]+=1; }
          bool ok=r.add(ks[idx].second);
          if(ok) stored++; else { if(!dead){ int pe=0; lD[((first*2+pe)*(W+2)+Q)]+=1;} anydep=true; dead=true; }
          first=0; Nc++; idx++;
        }
        int Q=(int)(stored-occlt); bool emp = (r.cr_[col]==0);
        if(!dead){ int pc = Qprev<Q0?0:(Qprev==Q0?1:2); size_t o=(((Nc==0)*2+0)*(W+2)+Q)*3+pc; rC[o]+=1; rE[o]+=emp; }
        Qprev=Q0; // pending before arrivals, for history class
        occlt += (r.cr_[col]!=0);
      }
      // columns observed before first dep: add to "all" (s=0) ; if run never had a dep add to "survived" (s=1)
      for(size_t i=0;i<rC.size();i++){ lC[i]+=rC[i]; lE[i]+=rE[i]; }
      if(!anydep){ ls+=1; for(int q=0;q<W+2;q++)for(int z=0;z<2;z++)for(int pc=0;pc<3;pc++){ size_t s=((z*2+0)*(W+2)+q)*3+pc, d=((z*2+1)*(W+2)+q)*3+pc; lC[d]+=rC[s]; lE[d]+=rE[s]; } }
    }
    #pragma omp critical
    { for(size_t i=0;i<A.size();i++){A[i]+=lA[i];D[i]+=lD[i];} for(size_t i=0;i<C.size();i++){C[i]+=lC[i];E[i]+=lE[i];} runs_surv+=ls; }
  }
  printf("# W=%d m=2^%d n=%ld T=%d  survived_runs=%.0f\n",W,lg,n,T,runs_surv);
  printf("# KILL LAW (until first dependency): Q first? arrivals deps measured predicted z\n");
  for(int f=1;f>=0;f--) for(int q=0;q<=W;q++){ double a=A[(f*2)*(W+2)+q], d=D[(f*2)*(W+2)+q]; if(a<1)continue;
     double p = f? (std::pow(2.0,q)-1)*std::pow(2.0,-W) : std::pow(2.0,q-W); double z=(d-a*p)/std::sqrt(a*p*(1-p)+1e-300);
     if(p>1e-6 || d>0) printf("K f=%d Q=%3d  %12.0f %9.0f  %.6g  %.6g  z=%+.2f\n",f,q,a,d,d/a,p,z);}
  printf("# EMPTY LAW: set(0=all cols before 1st dep, 1=only fully-surviving runs) N0 Q prevclass cols empties measured pred z\n");
  for(int s=0;s<2;s++) for(int z0=1;z0>=0;z0--) for(int q=0;q<=W;q++) for(int pc=0;pc<3;pc++){
     size_t o=((z0*2+s)*(W+2)+q)*3+pc; double c=C[o], e=E[o]; if(c<200) continue;
     double p = z0? std::pow(2.0,-q) : 0.0; double z=(e-c*p)/std::sqrt(c*p*(1-p)+1e-300);
     if(p>1e-5 || e>0) printf("E s=%d N0=%d Q=%3d pc=%d %12.0f %10.0f  %.6f  %.6f  z=%+.2f\n",s,z0,q,pc,c,e,e/c,p,z);}
}
int main(int c,char**v){int W=atoi(v[1]),lg=atoi(v[2]);long n=atol(v[3]);int T=atoi(v[4]);uint64_t s=strtoull(v[5],0,10);
 if(W==32)run<uint32_t>(lg,n,T,s); else if(W==64)run<uint64_t>(lg,n,T,s); else run<u128>(lg,n,T,s);}
