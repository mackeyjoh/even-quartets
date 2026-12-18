#include <array>
#include <cstdlib>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <vector>
#include <string>
using namespace std;
using Host=array<uint64_t,2>;
using Query=array<int,10>;
vector<uint16_t> read16(const string& name, size_t len){vector<uint16_t> a(len);ifstream f(name,ios::binary);if(!f.read((char*)a.data(),a.size()*2))throw runtime_error(name);return a;}
int qidx[256];
Query flag(const vector<int>& a){Query z{};int t=0;for(int i=1;i<6;i++)for(int j=i+1;j<6;j++)for(int k=j+1;k<6;k++)z[t++]=qidx[(1<<a[0])|(1<<a[i])|(1<<a[j])|(1<<a[k])];return z;}
int word(const Host& a,const Query& q){int n=0;for(int i=0;i<10;i++)n|=((a[q[i]/64]>>(q[i]%64))&1)<<i;return n;}
int main(int argc,char** argv){
 if(argc!=7)throw runtime_error("cards HOSTS LOOKUP ORBITS CLASSES PAIRS COUNTS");
 ifstream in(argv[1],ios::binary);auto flags=read16(argv[2],1024);auto orb=read16(argv[3],2*288*288);auto cls=read16(argv[4],1024);
 ofstream pairs(argv[5],ios::binary),counts(argv[6],ios::binary);
 int at=0;for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++)for(int l=k+1;l<8;l++)qidx[(1<<i)|(1<<j)|(1<<k)|(1<<l)]=at++;
 vector<array<Query,2>> obs;vector<Query> subsets;
 for(int mask=0;mask<256;mask++){
  vector<int> r,t;for(int j=0;j<8;j++)((mask>>j&1)?r:t).push_back(j);
  if(r.size()==6)subsets.push_back(flag(r));
  if(r.size()==4)for(int j=1;j<4;j++){
    vector<int> u=r,v=r;u.push_back(t[0]);u.push_back(t[j]);for(int k=1;k<4;k++)if(k!=j)v.push_back(t[k]);
    obs.push_back({flag(u),flag(v)});
  }
 }
 if(obs.size()!=210||subsets.size()!=28)throw runtime_error("incorrect subset count");
 Host h;while(in.read((char*)h.data(),sizeof(h))){
  array<uint16_t,210> pp{};array<uint8_t,17> c{};
  c[16]=70-__builtin_popcountll(h[0])-__builtin_popcountll(h[1]);
  for(const Query& z:subsets)c[cls[word(h,z)]]++;
  for(size_t j=0;j<obs.size();j++){
   int a=word(h,obs[j][0]),b=word(h,obs[j][1]);if((a^b)&1)throw runtime_error("root parity");
   pp[j]=orb[((a&1)*288+flags[a])*288+flags[b]];
  }
  pairs.write((char*)pp.data(),sizeof(pp));counts.write((char*)c.data(),sizeof(c));
 }
 if(!in.eof()||in.gcount()||!pairs||!counts)throw runtime_error("I/O");
}
