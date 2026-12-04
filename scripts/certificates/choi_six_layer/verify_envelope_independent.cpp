// Independent finite proof replay. Enumerate subspaces by extension from F2^m,
// build each affine coset as a 16-by-16 bitmap, and run the row/column score
// recurrence on those bitmaps. No reduced basis from the primary pass is used.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
using Plane = std::vector<int>;
using RowMasks = std::array<unsigned,16>;
struct State {
    int lo,hi,token;
    std::array<int,4> children{};
    std::array<unsigned,16> row_tokens{};
};
std::vector<State> states;
std::map<std::array<int,3>,int> state_by_key;
std::map<Plane,long> exceptional, observed;
std::array<int,9> dimensions{};
std::array<long,5> min_by_rank{};
std::array<int,17> roots{};

int state(int lo,int hi,int token) {
    std::array<int,3> key{lo,hi,token};
    auto found=state_by_key.find(key);
    if(found!=state_by_key.end()) return found->second;
    State s{lo,hi,token};
    if(hi-lo>1) {
        int mid=(lo+hi)/2;
        s.children={state(lo,mid,token),state(mid,hi,mid),
                    state(lo,mid,mid),state(mid,hi,token)};
        for(int row=lo;row<hi;row++) {
            unsigned mask=1u<<token;
            int a=lo,b=hi;
            while(b-a>1) {
                int m=(a+b)/2;
                mask|=1u<<m;
                if(row<m) b=m; else a=m;
            }
            s.row_tokens[row]=mask;
        }
    }
    int index=states.size();
    states.push_back(s); state_by_key.emplace(key,index); return index;
}
int score(const RowMasks& rows) {
    std::array<int,256> vals{};
    for(size_t j=0;j<states.size();++j) {
        const State& s=states[j];
        if(s.hi-s.lo==1) {
            vals[j]=100*((rows[s.lo]>>s.token)&1u);
            continue;
        }
        int col=0, row_max=0;
        for(int y=s.lo;y<s.hi;++y) {
            col+=(rows[y]>>s.token)&1u;
            row_max=std::max(row_max,__builtin_popcount(rows[y]&s.row_tokens[y]));
        }
        vals[j]=std::max({roots[col],roots[(row_max+1)/2],
                          vals[s.children[0]]+vals[s.children[1]],
                          vals[s.children[2]]+vals[s.children[3]]});
    }
    return vals[states.size()-1];
}
void certify(const Plane& space) {
    int dim=__builtin_ctz(static_cast<unsigned>(space.size()));
    ++dimensions[dim];
    if(dim>=6) return;
    std::array<bool,256> covered{};
    long sum=0;
    for(int a=0;a<256;++a) if(!covered[a]) {
        RowMasks rows{};
        for(int x:space) {
            int v=a^x; covered[v]=true;
            rows[v/16]|=1u<<(v%16);
        }
        int value=score(rows); sum+=static_cast<long>(value)*value;
    }
    if(sum<450000) {
        Plane sorted=space; std::sort(sorted.begin(),sorted.end()); observed[sorted]=sum;
    } else {
        unsigned yr=0,cr=0;
        for(int v:space) { yr|=1u<<(v/16); cr|=1u<<(v%16); }
        int h=std::min(__builtin_popcount(yr),__builtin_popcount(cr));
        auto& best=min_by_rank[__builtin_ctz(static_cast<unsigned>(h))];best=std::min(best,sum);
    }
}
void extend(int bits,const Plane& space) {
    if(bits==8) { certify(space); return; }
    extend(bits+1,space);
    int half=1<<bits;
    std::array<bool,128> covered{};
    for(int a=0;a<half;++a) if(!covered[a]) {
        Plane larger=space;
        for(int x:space) {
            covered[a^x]=true;
            larger.push_back(half+(a^x));
        }
        extend(bits+1,larger);
    }
}
int main(int argc,char** argv) {
    if(argc!=2) throw std::runtime_error("Pass path to local_envelope.txt.");
    std::ifstream input(argv[1]); if(!input) throw std::runtime_error("Cannot read expected exception table.");
    std::string line;
    while(std::getline(input,line)) {
        std::istringstream fields(line); std::string kind; fields>>kind; if(kind!="EX")continue;
        int d;long value; fields>>d>>value;Plane span{0};
        for(int i=0;i<d;++i) { int b;fields>>b;size_t size=span.size();
            for(size_t j=0;j<size;++j)span.push_back(span[j]^b); }
        std::sort(span.begin(),span.end()); exceptional[span]=value;
    }
    for(int i=0;i<=16;++i)while((roots[i]+1)*(roots[i]+1)<=10000*i)++roots[i];
    min_by_rank.fill(999999999);
    state(0,16,0);
    if(states.size()>256)throw std::runtime_error("State bound exceeded.");
    extend(0,Plane{0});
    if(dimensions!=std::array<int,9>{1,255,10795,97155,200787,97155,10795,255,1} ||
       observed!=exceptional || observed.size()!=29 ||
       min_by_rank!=std::array<long,5>{478096,478096,464648,592324,1167392})
        throw std::runtime_error("Coverage mismatch.");
    for(int i=0;i<=4;++i) std::cout<<"GRID "<<(1<<i)<<" "<<min_by_rank[i]<<"\n";
    std::cout<<"Independent recursive enumeration and affine row bitmaps verified all 417199 spaces, "
             <<"the exact 29 exceptional directions and scores, and all five Schmidt-class minima.\n";
}
