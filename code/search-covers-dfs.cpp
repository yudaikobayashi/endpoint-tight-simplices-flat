// Exhaustive combinatorial search for covers (no algebra): multiplicities n_0..n_h of the classes +-c.
// Symmetry: multiply so that class 1 has the largest multiplicity among nonzero classes.
// Usage: search-covers-dfs d p [seconds] [shard shards]
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <vector>
#include <windows.h>
int d,p,h,u; std::vector<int> n,cov,tgt,el; long long nodes=0,sols=0; int mx; double lim; clock_t t0; long long shard=0,shards=1,cnt=0;
int cl(int x){x%=p;if(x<0)x+=p;return x>h?p-x:x;}
bool add(int c){ // returns false on overflow; coverage is always updated
  bool ok=true; for(int e:el){ if(++cov[cl(c+e)]>tgt[cl(c+e)])ok=false; if(++cov[cl(c-e)]>tgt[cl(c-e)])ok=false; }
  el.push_back(c); n[c]++; return ok; }
void rem(){int c=el.back();el.pop_back();n[c]--;for(int e:el){--cov[cl(c+e)];--cov[cl(c-e)];}}
void out(){for(int i=0;i<=h;i++)if(cov[i]!=tgt[i])return; sols++; printf("  cover:");for(int e:el)printf(" %d",e);printf("\n");}
void rec(int c){ // decide classes c..h
  if((++nodes&0xfffff)==0 && (clock()-t0)/(double)CLOCKS_PER_SEC>lim){printf("d=%d p=%d TIMEOUT nodes=%lld\n",d,p,nodes);exit(1);}
  if(c==9 && shards>1 && (cnt++)%shards!=shard) return; // work splitting (used only with p>=19)
  int left=d-(int)el.size(); if(left==0){out();return;} if(c>h||left>(long long)(h-c+1)*mx)return;
  int k=0; rec(c+1);
  while(k<mx&&(int)el.size()<d){bool ok=add(c);k++; if(!ok)break; rec(c+1);}
  while(k--)rem(); }
int main(int a,char**v){ SetPriorityClass(GetCurrentProcess(),IDLE_PRIORITY_CLASS);
  d=atoi(v[1]);p=atoi(v[2]);lim=a>3?atof(v[3]):55;if(a>5){shard=atoll(v[4]);shards=atoll(v[5]);}h=(p-1)/2;u=(2*d*d-2*d+1)/p; if(u*p!=2*d*d-2*d+1)return 2; t0=clock();
  n.assign(h+1,0);cov.assign(h+1,0);tgt.assign(h+1,u);tgt[0]=(u-1)/2; // one unit = 2 of the residues +-g+-g'
  for(int n0=0;n0<=d;n0++){ bool ok=true; for(int i=0;i<n0;i++)ok&=add(0);
    if(ok) for(mx=1;mx<=d-n0;mx++){ bool o=true; for(int i=0;i<mx;i++)o&=add(1); if(o)rec(2); for(int i=0;i<mx;i++)rem(); if(!o)break; }
    for(int i=0;i<n0;i++)rem(); if(!ok)break; }
  if(shards>1)printf("shard %lld/%lld ",shard,shards);
  printf("d=%d p=%d u=%d covers found (with repetitions under scaling)=%lld nodes=%lld time=%.1fs\n",d,p,u,sols,nodes,(clock()-t0)/(double)CLOCKS_PER_SEC); }
