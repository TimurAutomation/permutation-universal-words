// Positive control: Kumar Aman, OEIS A062714.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>
using namespace std; using V=vector<int>;using Mask=bitset<1024>;
const int F[]={0,1,3,7,12,19,28,39,52,66,83};
const V D[]={ {4,4,6,6,6,6,7} };
unordered_map<uint64_t,bool> CM,HM[2];
uint64_t code(const V&v){uint64_t z=1;for(int a:v){if(a<=0||a>=64)throw runtime_error("count range");z=z*64+a;}return z;}
V sorted(V v){sort(v.begin(),v.end());return v;}
int quotient(const V&v,int i,int k){int s=0,q=100;for(int j=1;j<=k;++j){s+=v[i+j-1];q=min(q,s/F[j]);}return q;}
bool C(V v){if(v.empty())return true;sort(v.begin(),v.end());if(v[0]<1)return false;auto k=code(v);if(CM.count(k))return CM.at(k);int n=v.size(),s=accumulate(v.begin(),v.end(),0),h=s-F[n-1]+n-1;bool ok=s>=F[n]&&v.back()>=n;for(int r:v)if(n>=2&&r*(h-r)<F[n-1]+n-1)ok=false;if(n==7)for(auto&d:D)if(equal(v.begin(),v.end(),d.begin(),[](int a,int b){return a<=b;}))ok=false;
for(int j=2;ok&&j<n;++j){int q=quotient(v,n-j,j);if(s-accumulate(v.end()-j,v.end(),0)+q<F[n-j+1])ok=false;}
for(int i=0;ok&&i<n;++i){V u;for(int j=0;j<n;++j)if(j!=i)u.push_back(v[j]-(j>i));ok=C(u);}
for(int j=n-1;ok&&j>=2;--j)for(int i=n-j;ok&&i>=0;--i){V u;for(int t=0;t<n;++t)if(t<i||t>=i+j)u.push_back(v[t]);u.push_back(quotient(v,i,j));ok=C(u);}
return CM[k]=ok;}
bool H(V v,int end){if(v.empty())return true;sort(v.begin(),v.end());if(v.front()<1)return false;auto k=code(v);if(HM[end].count(k))return HM[end].at(k);bool ok=C(v);if(ok&&end&&v.size()>=3){V u;for(int i=0;i<(int)v.size()-2;++i)u.push_back(v[i]-1);ok=C(u);}if(ok){v.pop_back();ok=H(v,end);}return HM[end][k]=ok;}
void asc(int s,int n,int lo,V&v,vector<V>&out){if(!n){if(!s)out.push_back(v);return;}for(int a=lo;a<=s/n;++a){v.push_back(a);asc(s-a,n-1,a,v,out);v.pop_back();}}
map<pair<int,int>,vector<V>> PV;
const vector<V>& part(int n,int s){auto k=make_pair(n,s);if(!PV.count(k)){V v;asc(s,n,1,v,PV[k]);}return PV[k];}
map<pair<uint64_t,int>,Mask> BM;
V project(const V&v,int m){V u;for(int i=0;i<(int)v.size();++i)if(m>>i&1)u.push_back(v[i]);return u;}
Mask fail(const V&v,int end){auto k=make_pair(code(v),end);if(BM.count(k))return BM[k];Mask b;for(int m=(1<<(int)v.size())-1;m>=0;--m)b[m]=!H(project(v,m),end);return BM[k]=b;}
vector<V> candidates(int n,int s,int t,int end){vector<V> out;for(auto&v:part(n,s)){bool ok=true;for(int k=n;k>=1;--k)if(t-k<F[n-k]&&!H(V(v.begin(),v.begin()+k),end)){ok=false;break;}if(ok)out.push_back(v);}return out;}
bool feasible(int n,int p,int q,int e,int f){if(p<n||q<n||p>=F[n-1]||q>=F[n-1])throw runtime_error("domain");auto a=candidates(n,p,q,e),b=candidates(n,q,p,f);int full=(1<<n)-1;vector<Mask> y;set<string>seen;for(auto&v:b){Mask u=fail(v,f),z;for(int i=0;i<=full;++i)z[i]=u[full^i];if(seen.insert(z.to_string()).second)y.push_back(z);}seen.clear();for(auto&v:a){Mask x=fail(v,e);if(!seen.insert(x.to_string()).second)continue;for(auto&z:y)if((x&z).none())return true;}return false;}

struct Bound{int n,e,f,p,b;};vector<Bound> B;
vector<bool> sig(const V&w,int n){int L=w.size(),M=1<<n;vector<array<int,10>>prev(L+1);prev[0].fill(-1);for(int i=0;i<L;++i){prev[i+1]=prev[i];prev[i+1][w[i]]=i;}V a(M,L);vector<bool>ok(M,true);for(int m=1;m<M;++m){int t=L;for(int j=0;j<n;++j)if(m>>j&1){int q=a[m^(1<<j)];t=min(t,q<0?-1:prev[q][j]);}a[m]=t;ok[m]=t>=0;}return ok;}
int actual(const V&w,const V&pi){V labs;for(int a=0;a<11;++a)if(find(w.begin(),w.end(),a)!=w.end()&&find(pi.begin(),pi.end(),a)==pi.end())labs.push_back(a);int n=labs.size();if(n<8||n>10)return 0;vector<pair<int,int>>wins;for(int i=0;i<(int)w.size();++i)if(w[i]==pi[0]){int j=i;for(int k=1;k<(int)pi.size();++k){++j;while(j<(int)w.size()&&w[j]!=pi[k])++j;if(j==(int)w.size())break;}if(j==(int)w.size())continue;if(!wins.empty()&&wins.back().second==j)wins.pop_back();wins.push_back({i,j});}int tests=0;for(int j=0;j+1<(int)wins.size();++j){V p,q,pc(n),qc(n);for(int i=0;i<wins[j].first;++i){auto k=find(labs.begin(),labs.end(),w[i]);if(k!=labs.end()){p.push_back(k-labs.begin());++pc[k-labs.begin()];}}for(int i=wins[j+1].second+1;i<(int)w.size();++i){auto k=find(labs.begin(),labs.end(),w[i]);if(k!=labs.end()){q.push_back(k-labs.begin());++qc[k-labs.begin()];}}int e=p.size()>=n&&set<int>(p.begin(),p.begin()+n).size()==n,f=q.size()>=n&&set<int>(q.end()-n,q.end()).size()==n;auto ps=sig(p,n),qs=sig(q,n);int full=(1<<n)-1;for(int m=0;m<=full;++m){if(!ps[m]&&!qs[full^m])throw runtime_error("actual exact cut");if(ps[m]&&!H(project(pc,m),e))throw runtime_error("actual P count");if(qs[m]&&!H(project(qc,m),f))throw runtime_error("actual Q count");}for(auto z:B)if(z.n==n&&((p.size()<=z.p&&q.size()<z.b&&(!z.e||e)&&(!z.f||f))||(q.size()<=z.p&&p.size()<z.b&&(!z.e||f)&&(!z.f||e))))throw runtime_error("actual rectangle");++tests;}return tests;}
int main(int argc,char**argv){if(argc!=2)return 2;ifstream in(argv[1]);int n,e,f,p,a,b;set<array<int,4>>seen;map<int,int>counts;int neg=0;while(in>>n>>e>>f>>p>>a>>b){if(n<8||n>10||e<0||e>1||f<0||f>1||a>=b||p<n||b-1<n||p>=F[n-1]||b-1>=F[n-1]||!seen.insert({n,e,f,p}).second)throw runtime_error("scope");if(feasible(n,p,b-1,e,f)) { cerr<<"DROP "<<n<<" "<<e<<" "<<f<<" "<<p<<" "<<a<<" "<<b<<"\n"; continue; } cout<<n<<" "<<e<<" "<<f<<" "<<p<<" "<<a<<" "<<b<<"\n";B.push_back({n,e,f,p,b});counts[n]++;++neg;}V w={1,2,3,4,5,6,7,8,9,10,11,3,2,1,4,5,8,7,6,9,2,10,3,11,1,4,7,5,8,2,6,9,3,10,4,1,11,5,7,2,8,9,6,3,4,10,1,5,2,7,11,8,3,9,6,4,10,1,2,5,7,3,8,9,11,4,6,2,1,10,5,3,7,9,8,1,4,2,11,6,3,10,5,9,7,4,8,1,2,3,11,6,10,5,7,9,8,1,4,2,3};for(int&x:w)--x;V dp(2048);for(int m=1;m<2048;++m){for(int a=0;a<11;++a)if(m>>a&1){int t=dp[m^(1<<a)];while(t<(int)w.size()&&w[t]!=a)++t;dp[m]=max(dp[m],t+1);}}if(dp.back()>(int)w.size())throw runtime_error("W101");int tested=0;for(int a=0;a<11;++a){tested+=actual(w,{a});for(int b=0;b<11;++b)if(b!=a){tested+=actual(w,{a,b});for(int c=0;c<11;++c)if(c!=a&&c!=b)tested+=actual(w,{a,b,c});}}cerr<<"PASS boundaries="<<neg<<" actual_W101_composite_cuts="<<tested<<" Ccache="<<CM.size()<<"\n";}
