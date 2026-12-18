// Exhaust all one-vertex extensions of the 22 given eight-host types, using only their primitive bits.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using namespace std;
using U=uint64_t;
int pc(int m){return __builtin_popcount((unsigned)m);}
struct Record {int index; U lo,hi; int bit(int i)const{return ((i<64?lo:hi)>>(i%64))&1;}};
array<int,512> qi,edge;
struct Affine {bool constant=false;uint32_t mask=0;};
Affine bit9(const Record& h,int q) {
    if(!(q&256))return {(bool)h.bit(qi.at(q)),0};
    int t=q^256;if(t&1)return {false,1u<<edge.at(t-1)};
    uint32_t mask=0;for(int a=t;a;a&=a-1)mask^=1u<<edge.at(t^(a&-a));
    return {(bool)h.bit(qi.at(t|1)),mask};
}
int main(int argc,char**argv) {
    if(argc!=2)throw runtime_error("input TSV needed");
    ifstream fs(argv[1]);vector<Record> hs;Record rec;
    while(fs>>rec.index>>rec.lo>>rec.hi)hs.push_back(rec);
    if(hs.size()!=22)throw runtime_error("22 words required");
    vector<int> quartets,basis;
    int ei=0;
    for(int i=1;i<8;i++)for(int j=i+1;j<8;j++)edge[(1<<i)|(1<<j)]=ei++;
    for(int i=0;i<8;i++)for(int j=i+1;j<8;j++)for(int k=j+1;k<8;k++)for(int l=k+1;l<8;l++){
        int s=(1<<i)|(1<<j)|(1<<k)|(1<<l);qi[s]=quartets.size();quartets.push_back(s);if(i==0)basis.push_back(s);
    }
    unordered_map<U,int> allowed;array<int,8> ord{0,1,2,3,4,5,6,7};
    do {
        array<int,35> at;
        for(int i=0;i<35;i++){int q=0;for(int b=basis[i];b;b&=b-1)q|=1<<ord[__builtin_ctz((unsigned)b)];at[i]=qi[q];}
        for(auto&h:hs){
            U w=0;for(int i=0;i<35;i++)w|=U(h.bit(at[i]))<<i;
            auto r=allowed.emplace(w,h.index);if(r.first->second!=h.index)throw runtime_error("duplicate type");
        }
    } while(next_permutation(ord.begin(),ord.end()));
    cout<<"Distinct ordered 8-words "<<allowed.size()<<"\n";
    // Independently rebuild every row/column-gauged cross matrix at each split size.
    set<int> generated;int matrices=0;
    for(int k=0;k<=8;k++){
        int left=(1<<k)-1;int dimension=max(0,k-1)*max(0,7-k);
        for(int z=0;z<(1<<dimension);z++){
            U w=0;
            for(int idx=0;idx<35;idx++){
                int q=basis[idx],a=q&left,b=q&~left,c=pc(a),par=c%2;
                if(c==2){
                    par=0;
                    for(int i=1;i<k;i++)if(a&(1<<i))
                     for(int j=k+1;j<8;j++)if(b&(1<<j))par^=(z>>((i-1)*(7-k)+j-k-1))&1;
                }
                w|=U(par)<<idx;
            }
            auto it=allowed.find(w);if(it==allowed.end())throw runtime_error("missing two-part eight-template");
            generated.insert(it->second);matrices++;
        }
    }
    if(generated.size()!=22)throw runtime_error("non-template included in allowed eight list");
    cout<<"Balanced template types "<<generated.size()<<" from "<<matrices<<" reduced cross matrices\n";
    int total=0,min5=126;set<array<int,9>> decks;map<array<int,9>,int> histogram;
    vector<int> fives;for(int m=0;m<512;m++)if(pc(m)==5)fives.push_back(m);
    for(auto&h:hs){
        array<array<U,1024>,8> low;array<array<U,2048>,8> high;
        for(int v=0;v<8;v++){
            vector<int> vs;for(int a=0;a<9;a++)if(v!=a)vs.push_back(a);
            U c=0;array<U,21>d{};
            for(int i=0;i<35;i++){
                int q=0;for(int b=basis[i];b;b&=b-1)q|=1<<vs[__builtin_ctz((unsigned)b)];
                auto f=bit9(h,q);if(f.constant)c|=U(1)<<i;
                for(uint32_t b=f.mask;b;b&=b-1)d[__builtin_ctz(b)]^=U(1)<<i;
            }
            low[v][0]=c;high[v][0]=0;
            for(int m=1;m<1024;m++)low[v][m]=low[v][m&(m-1)]^d[__builtin_ctz((unsigned)m)];
            for(int m=1;m<2048;m++)high[v][m]=high[v][m&(m-1)]^d[10+__builtin_ctz((unsigned)m)];
        }
        for(int a=0;a<2048;a++)for(int b=0;b<1024;b++){
            int z=(a<<10)|b;array<int,9> deck;deck[8]=h.index;bool good=true;
            for(int v=0;v<8;v++){auto it=allowed.find(low[v][b]^high[v][a]);if(it==allowed.end()){good=false;break;}deck[v]=it->second;}
            if(!good)continue;
            int count=0;for(int f:fives){bool yes=true;for(int t=f;t;t&=t-1){auto g=bit9(h,f^(t&-t));if(g.constant^(__builtin_parity(g.mask&z)!=0)){yes=false;break;}}count+=yes;}
            if(!count)throw runtime_error("nine witness has no homogeneous five-set");
            sort(deck.begin(),deck.end());decks.insert(deck);auto p=histogram.emplace(deck,count);if(p.first->second!=count)throw runtime_error("inconsistent deck");
            min5=min(min5,count);total++;
        }
    }
    map<int,int> bins;for(auto&p:histogram)bins[p.second]++;
    cout<<"Anchor assignments "<<hs.size()*(U(1)<<21)<<"\nPermitted labelled records "<<total<<"\nDistinct decks "<<decks.size()<<"\nMinimum all-even five-subsets "<<min5<<"\n";
    for(auto &v:bins)cout<<"Five-subset count "<<v.first<<" attained by "<<v.second<<" decks\n";
    if(total!=579 || decks.size()!=33 || min5!=1)throw runtime_error("unexpected census");
}
