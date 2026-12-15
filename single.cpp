// Additional endpoint check. Suppose at most one last-row fiber has
// size >= 15 and there are >=225 words. At least fourteen of the other
// fibers must have size >=14. The possible 13-word fiber requires a
// full 16-word first fiber.
#include <array>
#include <cassert>
#include <cstdint>
#include <algorithm>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error "Enable assertions"
#endif
using namespace std;
namespace {
using Mask=uint64_t;
int ev[65536][8],rk[65536],origin[16];
int id,hole,dir,sizeB;
int count(Mask z){return __builtin_popcountll(z);}
Mask one(int i){assert(i>=0&&i<64);return Mask(1)<<i;}
int pop(Mask& z){int x=__builtin_ctzll(z);z&=z-1;return x;}
void setup(){
    for(int w=0;w<65536;w++){
        unsigned seen=0;
        for(int x=0;x<16;x++){
            int y=0;
            for(int j=0;j<4;j++)if(x>>j&1)y^=(w>>(4*j))&15;
            seen|=1u<<y;
            if(x<8)ev[w][x]=y;
        }
        rk[w]=__builtin_ctz(__builtin_popcount(seen));
    }
}
bool fitsA(int word){
    for(int i=0;i<16;i++)if(i!=hole&&rk[word^origin[i]]<3)return false;
    return true;
}
struct Stats{
    int projections=0, tested=0, retained=0, rejected_max=0;
};
Stats small[15];
vector<int>rest;
int selected[14], Q[64], occ[112], pool, need[64][7];
Mask hits[112], compatible[64];
int shifts[8];
int assignment[14];
array<array<array<unsigned,8>,14>,14> permit;

void inspect(){
    Stats& m=small[sizeB];
    ++m.tested;
    int v[16][7]={};
    for(int w:rest){
        int d=w>>12;
        if(d==dir)continue;
        int j=0;
        for(;j<sizeB && rk[w^assignment[j]]>=3;j++){}
        if(j<sizeB)continue;
        for(int e=0;e<7;e++)v[d][e]|=1<<ev[w][e+1];
    }
    int cap=32;
    for(int d=1;d<16;d++)if(d!=dir){
        int t=16;
        for(int mask:v[d])t=min(t,count(mask));
        cap+=t;
    }
    if(cap<225){
        m.rejected_max=max(m.rejected_max,cap);
        return;
    }
    ++m.retained;
    for(int j=0;j<sizeB;j++){
        assert(find(origin,origin+16,assignment[j]^assignment[0])!=origin+16);
        for(int i=0;i<j;i++)assert(rk[assignment[j]^assignment[i]]==3);
    }
}

void lift(int h, const array<unsigned,14>& domains){
    if(!h){inspect();return;}
    int next=-1,score=9;
    for(int set=h;set;set&=set-1){
        int i=__builtin_ctz(set);
        int n=count(domains[i]);
        if(n<score){score=n;next=i;}
    }
    assert(next>=0);
    h&=~(1<<next);
    for(unsigned s=domains[next];s;s&=s-1){
        auto d=domains;
        int digit=__builtin_ctz(s);
        assignment[next]=selected[next]^shifts[digit];
        bool ok=true;
        for(int f=h;f;f&=f-1){
            int j=__builtin_ctz(f);
            d[j]&=permit[next][j][digit];
            if(!d[j]){ok=false;break;}
        }
        if(ok)lift(h,d);
    }
}

void solve(){
    for(int i=0;i<sizeB;i++)for(int j=0;j<sizeB;j++)if(i!=j){
        int w=selected[i]^selected[j];
        for(int p=0;p<8;p++){
            unsigned options=0;
            for(int q=0;q<8;q++)
                if(rk[w^shifts[p]^shifts[q]]==3)options|=1u<<q;
            permit[i][j][p]=options;
        }
    }
    array<unsigned,14> domains;
    domains.fill(255);
    domains[0]=1;
    lift((1<<sizeB)-1,domains);
}

int witnesses=0;
void projected_sets(int depth,Mask remain){
    if(depth==sizeB){
        witnesses++;
        if(id==36){
            ++small[sizeB].projections;
            solve();
        }
        return;
    }
    int left=sizeB-depth;
    if(count(remain)<left)return;
    for(int j=0;j<7;j++){
        int n=0;
        for(int p=0;p<16;p++)if(p<(p^dir)){
            int e=16*j+p;
            n+=min(2-occ[e],count(remain&hits[e]));
        }
        if(n<left)return;
    }
    while(count(remain)>=left){
        int i=pop(remain);
        selected[depth]=Q[i];
        auto next=remain&compatible[i];
        for(int e:need[i])if(++occ[e]==2)next&=~hits[e];
        projected_sets(depth+1,next);
        for(int e:need[i])--occ[e];
    }
}

bool fiber(){
    fill(hits,hits+112,0);
    pool=0;
    // Retain the members whose three upper rows omit the leading
    // bit of dir. All eight lifts have the same compatibility with A.
    int p=1<<(31-__builtin_clz(dir));
    for(int w=dir<<12;w<(dir+1)<<12;w++)if(!(w&(p*0x111))&&fitsA(w)){
        assert(pool<63);
        Q[pool]=w;
        for(int j=0;j<7;j++){
            int cell=need[pool][j]=16*j+ev[w][j+1];
            hits[cell]|=one(pool);
        }
        pool++;
    }
    for(int i=0;i<pool;i++){
        compatible[i]=0;
        for(int j=0;j<pool;j++)if(rk[Q[i]^Q[j]^(dir<<12)]>=3)
            compatible[i]|=one(j);
    }
    for(int c=0;c<8;c++){
        shifts[c]=0;
        for(int j=0;j<3;j++)if((c>>j)&1)shifts[c]|=dir<<(4*j);
    }
    witnesses=0;
    projected_sets(0,one(pool)-1);
    return witnesses>0;
}
} // namespace
int main(){
    setup();
    int d,aut,freq,n=0,wrong=0,best=0,roots=0;
    while(cin>>id>>d>>aut>>freq){
        assert(++n==id);
        for(int& x:origin){cin>>x;assert(cin && x>=0&&x<4096);}
        assert(origin[0]==0);
        bool linear=true;
        for(int x:origin)for(int y:origin)
            if(find(origin,origin+16,x^y)==origin+16)linear=false;
        assert(linear==(d==4));
        for(hole=0;hole<(linear?1:16);hole++){
            ++roots;
            int passes=0;
            sizeB=14;
            if(id==36){
                rest.clear();
                for(int w=4096;w<65536;w++)if(fitsA(w))rest.push_back(w);
            }
            for(dir=1;dir<16;dir++)passes+=fiber();
            if(id!=36){
                best=max(passes,best);
                wrong+=passes>=14;
            }else assert(passes==15);
        }
        if(id==36){
            hole=-1;
            sizeB=13;
            rest.clear();
            for(int w=4096;w<65536;w++)if(fitsA(w))rest.push_back(w);
            for(dir=1;dir<16;dir++)fiber();
        }
    }
    assert(n==37 && roots==487 && wrong==0);
    cout<<"first fibers "<<roots<<" maximum other directions "<<best<<endl;
    for(int z:{14,13}){
        auto s=small[z];
        assert(s.projections==(z==14?1800:8400));
        assert(s.retained==s.projections && s.tested==32*s.retained);
        cout<<"second size "<<z<<" projected "<<s.projections<<" tested "<<s.tested
            <<" passed "<<s.retained<<" maximum rejected "<<s.rejected_max<<endl;
    }
}
