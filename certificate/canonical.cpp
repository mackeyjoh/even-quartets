#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;

using Word = array<uint64_t,2>; // bit i is the i-th lexicographic quartet, low limb first
using Order = array<unsigned,8>;
using Signature = array<unsigned,8>;
struct Geometry {
    array<unsigned,70> masks{};
    array<unsigned,256> index{};
    array<Word,8> vertex{};
    array<array<Word,8>,8> pair_mask{};
    array<Word,56> five_constraints{};
    Geometry() {
        unsigned count=0;
        for (unsigned a=0;a<8;++a)
        for (unsigned b=a+1;b<8;++b)
        for (unsigned c=b+1;c<8;++c)
        for (unsigned d=c+1;d<8;++d) {
            unsigned mask=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d);
            masks[count]=mask;
            index[mask]=count;
            auto limb=count/64;
            auto bit=uint64_t(1)<<(count%64);
            for (unsigned v:{a,b,c,d}) {
                vertex[v][limb]|=bit;
                for (unsigned w:{a,b,c,d}) pair_mask[v][w][limb]|=bit;
            }
            ++count;
        }
        if(count!=70)throw runtime_error("quartet indexing");
        count=0;
        for(unsigned f=0;f<256;++f) if(__builtin_popcount(f)==5) {
            for(unsigned i=0;i<70;++i) if((f&masks[i])==masks[i])
                five_constraints[count][i/64]|=uint64_t(1)<<(i%64);
            ++count;
        }
        if(count!=56)throw runtime_error("five-set indexing");
    }
};
unsigned weight(Word host,Word mask) {
    return __builtin_popcountll(host[0]&mask[0])+__builtin_popcountll(host[1]&mask[1]);
}
struct Canonicalizer {
    const Geometry& g;
    const Word host;
    array<Signature,8> signatures{};
    Order order{};
    array<unsigned,8> ends{};
    uint64_t minimum=uint64_t(-1);
    unsigned multiplicity=0;
    unsigned leaves=0;
    Canonicalizer(const Geometry& geometry,Word word):g(geometry),host(word) {
        if(host[1]>>6) throw runtime_error("padding");
        for(auto mask:g.five_constraints) if(weight(host,mask)%2) throw runtime_error("parity");
        array<unsigned,8> degree{};
        for(unsigned v=0;v<8;++v) degree[v]=weight(host,g.vertex[v]);
        for(unsigned v=0;v<8;++v) {
            auto& sig=signatures[v];
            sig[0]=degree[v];
            unsigned j=1;
            for(unsigned w=0;w<8;++w) if(w!=v)
                sig[j++]=64*degree[w]+weight(host,g.pair_mask[v][w]);
            sort(sig.begin()+1,sig.end());
        }
        iota(order.begin(),order.end(),0u);
        sort(order.begin(),order.end(),[&](unsigned v,unsigned w){
            return signatures[v]==signatures[w]?v<w:signatures[v]<signatures[w];});
        for(unsigned start=0;start<8;) {
            unsigned end=start+1;
            while(end<8 && signatures[order[start]]==signatures[order[end]]) ++end;
            ends[start]=end;
            start=end;
        }
        enumerate(0);
    }
    void enumerate(unsigned start) {
        if(start==8) {
            uint64_t key=0;
            unsigned i=0;
            unsigned root=1u<<order[0];
            for(unsigned a=1;a<6;++a) {
                unsigned ra=root|(1u<<order[a]);
                for(unsigned b=a+1;b<7;++b) {
                    unsigned rab=ra|(1u<<order[b]);
                    for(unsigned c=b+1;c<8;++c) {
                        unsigned q=g.index[rab|(1u<<order[c])];
                        key|=((host[q/64]>>(q%64))&1)<<i++;
                    }
                }
            }
            if(key<minimum) {minimum=key;multiplicity=1;}
            else if(key==minimum) ++multiplicity;
            ++leaves;
            return;
        }
        unsigned end=ends[start];
        // next_permutation restores sorted order on exhausting the group.
        do {enumerate(end);} while(next_permutation(order.begin()+start,order.begin()+end));
    }
};

int main(int argc,char** argv) {
    if(argc!=3)throw runtime_error("usage: canonical packed-hosts output");
    if(uint16_t one=1; *reinterpret_cast<unsigned char*>(&one)!=1)throw runtime_error("requires little endian");
    ifstream input(argv[1],ios::binary);
    ofstream output(argv[2],ios::binary);
    if(!input||!output)throw runtime_error("file open");
    Geometry geometry;
    Word word;
    uint64_t count=0,leaves=0;
    while(input.read(reinterpret_cast<char*>(word.data()),16)) {
        Canonicalizer c(geometry,word);
        if(c.multiplicity==0 || 40320%c.multiplicity)throw runtime_error("stabilizer order");
        // low 35 bits canonical word, high bits its automorphism order
        uint64_t packed=c.minimum | (uint64_t(c.multiplicity)<<35);
        output.write(reinterpret_cast<const char*>(&packed),8);
        ++count;leaves+=c.leaves;
    }
    if(!input.eof() || input.gcount()!=0 || !output)throw runtime_error("I/O");
    cout<<count<<" "<<leaves<<"\n";
}
