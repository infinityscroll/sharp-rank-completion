// This verifier takes the 37 candidate roots as untrusted input. It does
// not construct automorphism generators from the first enumeration.
// Count completions anchored at each possible type of third word and
// separately compute the masses from the 37 proposed orbits.
#include <array>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <vector>
#include <set>
#ifdef NDEBUG
#error "Assertions are required"
#endif
namespace {
using namespace std;
using W=uint16_t;
using B=array<W,16>;
using T=array<W,3>;
constexpr W J=0x421;
array<array<W,8>,4096> ev;
using Key=array<W,7>;
bool regular[4096];
vector<T> bases;
array<W,4096> rep;
array<int,4096> orbit;
int trans(int m,const T& d,const int *q){
    return q[ev[m][d[0]]]|(q[ev[m][d[1]]]<<4)|(q[ev[m][d[2]]]<<8);
}
void prepare(){
    for(int m=0;m<4096;m++){
        int mask=0;
        for(int x=0;x<8;x++){
            int y=((x&1)?m:0)^((x&2)?m>>4:0)^((x&4)?m>>8:0);
            ev[m][x]=y&15;
            mask|=1<<(y&15);
        }
        regular[m]=__builtin_popcount(mask)==8;
        if(regular[m] && mask==255)bases.push_back({ev[m][1],ev[m][2],ev[m][4]});
    }
    assert(bases.size()==168);
}
// Every change of the three input basis vectors, with every possible
// invertible output change mapping the resulting values of m to J.
template<class F> void gauges(int m,F cb){
    assert(regular[m]);
    int q[16];
    for(auto d:bases){
        int imgs[8],taken=0;
        for(int y=0;y<8;y++){
            int code=((y&1)?d[0]:0)^((y&2)?d[1]:0)^((y&4)?d[2]:0);
            int v=ev[m][code];
            imgs[y]=v;taken|=1<<v;q[v]=y;
        }
        for(int u=1;u<16;u++)if(!(taken&(1<<u))){
            for(int y=0;y<8;y++)q[imgs[y]^u]=y^8;
            cb(d,q);
        }
    }
}
void thirds(){
    for(int c=0;c<4096;c++)if(regular[c]&&regular[c^J]){
        int h=4096;
        gauges(J,[&](T d,const int*q){
            h=min(h,trans(c,d,q));
        });
        rep[c]=h;
        orbit[h]++;
    }
}
// Direct count using only the *first* input bucket to branch, with
// dynamic ordering. At every node propagate forbidden values at the
// other six nonzero inputs. No use of canonicalization within the tree.
constexpr int chunks=24;
struct Bits{
    uint64_t a[chunks];
};
Bits buckets[16],ban[8][16];
W allowed[1536];
int nc,L;
uint64_t nodes;
uint64_t countall(const Bits& s,unsigned need){
    nodes++;
    if(!need)return 1;
    int best=9999,h=-1;
    for(unsigned rest=need;rest;rest&=rest-1){
        int x=__builtin_ctz(rest),w=0;
        for(int i=0;i<L;i++)w+=__builtin_popcountll(s.a[i]&buckets[x].a[i]);
        if(!w)return 0;
        if(w<best){best=w;h=x;}
    }
    if(!(need&(need-1)))return best;
    uint64_t r=0;
    for(int i=0;i<L;i++){
        auto z=s.a[i]&buckets[h].a[i];
        while(z){
            int num=64*i+__builtin_ctzll(z);
            z&=z-1;
            int m=allowed[num];
            Bits t;
            for(int j=0;j<L;j++){
                uint64_t forbid=0;
                for(int p=1;p<8;p++)forbid|=ban[p][ev[m][p]].a[j];
                t.a[j]=s.a[j]&~forbid;
            }
            r+=countall(t,need^(1<<h));
        }
    }
    return r;
}
uint64_t count_through(int c){
    for(auto &b:buckets)b=Bits{};
    for(auto &g:ban)for(auto& b:g)b=Bits{};
    Bits initial{};
    nc=0;
    for(int m=0;m<4096;m++)if(regular[m]&&regular[m^J]&&regular[m^c]){
        assert(nc<1536);
        auto bit=uint64_t(1)<<(nc%64);int k=nc/64;
        initial.a[k]|=bit;
        allowed[nc++]=m;
        buckets[ev[m][1]].a[k]|=bit;
        for(int j=1;j<8;j++)ban[j][ev[m][j]].a[k]|=bit;
    }
    L=(nc+63)/64;
    return countall(initial,65535^1^2^(1<<ev[c][1]));
}
} // namespace
int main(){
    using namespace std;
    prepare();thirds();
    uint64_t proof=0,observed=0;
    for(int c=0;c<4096;c++)if(orbit[c]){
        uint64_t ways=count_through(c);
        cout<<"third "<<c<<" orbit "<<orbit[c]<<" completions "<<ways<<endl;
        proof+=ways*orbit[c];
    }
    assert(proof%14==0);
    proof/=14;
    set<B> canon;
    int i,d,aut,cnt;
    while(cin>>i>>d>>aut>>cnt){
        B row;
        for(auto&w:row){cin>>w;assert(cin&&w<4096);}
        sort(row.begin(),row.end());
        for(int j=0;j<16;j++)for(int l=0;l<j;l++)assert(regular[row[j]^row[l]]);
        assert(row.front()==0&&find(row.begin(),row.end(),J)!=row.end());
        B lo=row;
        unsigned hits=0;
        // A full orbit meets the anchored section 16*15*1344/Aut times.
        for(W x:row)for(W y:row)if(x!=y)gauges(x^y,[&](T d0,const int*q){
            B maps;
            for(int j=0;j<16;j++)maps[j]=trans(x^row[j],d0,q);
            sort(maps.begin(),maps.end());
            if(maps==row)hits++;
            lo=min(lo,maps);
        });
        assert(hits && static_cast<int>(hits)==aut);
        assert((16*15*1344)%hits==0);
        observed+=(16*15*1344)/hits;
        assert(canon.insert(lo).second);
    }
    cout<<"exact "<<proof<<" orbit mass "<<observed<<" inequivalent "<<canon.size()<<endl;
    assert(observed==proof && canon.size()==37);
}
