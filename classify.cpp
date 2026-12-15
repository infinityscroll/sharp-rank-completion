// Reconstruct 3-by-4 spread sets up to homogeneous row and column changes
// and translation, using ordered triples to shrink the exact cover.
#ifdef NDEBUG
#error "Assertions are required"
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using word=uint16_t;
using Book=array<word,16>;
struct BookHash{
    size_t operator()(Book const&b)const noexcept{
        size_t h=0;
        for(auto i:b)h=(h+i)*0x9e3779b97f4a7c15ull;
        return h;
    }
};
int fun(int m,int x){
    int v=0;
    for(int i=0;i<3;i++)if(x>>i&1)v^=m>>(4*i)&15;
    return v;
}
bool full[4096];
constexpr word A=0x421;
word maps[1344][4096], norm[4096][4096];
vector<int> chooseB[4096], repsB;
unordered_map<Book,int,BookHash> known;
int afdim(const Book& b){
    int piv[12]={};
    int r=0;
    for(int z:b){
        while(z){
            int i=31-__builtin_clz(z);
            if(!piv[i]){piv[i]=z;r++;break;}
            z^=piv[i];
        }
    }
    return r;
}
int initgroups(){
    for(int m=0;m<4096;m++){
        full[m]=true;
        for(int i=1;i<8;i++)if(!fun(m,i))full[m]=false;
        if(!full[m])continue;
        int co[16]={};
        for(int i=0;i<8;i++)co[fun(m,i)]=i;
        int v=1;
        while(co[v])v++;
        for(int i=0;i<8;i++)co[fun(m,i)^v]=8+i;
        for(int t=0;t<4096;t++)
            norm[m][t]=co[t&15]|(co[(t>>4)&15]<<4)|(co[t>>8]<<8);
        assert(norm[m][m]==A);
    }
    int g=0;
    for(int a=1;a<8;a++)for(int b=1;b<8;b++)if(a!=b)
    for(int c=1;c<8;c++)if(c!=a&&c!=b&&c!=(a^b))
    for(int u=0;u<8;u++){
        int inv[16]={};
        for(int i=0;i<8;i++){
            int y=fun(a+16*b+256*c,i);
            inv[y]=i;
            inv[y^(8+u)]=i+8;
        }
        for(int t=0;t<4096;t++)
            maps[g][t]=inv[fun(t,a)]|(inv[fun(t,b)]<<4)|(inv[fun(t,c)]<<8);
        assert(maps[g][A]==A);
        g++;
    }
    assert(g==1344);
    for(int i=0;i<4096;i++)if(full[i]&&full[A^i]){
        word r=4095;
        for(int j=0;j<g;j++)r=min(r,maps[j][i]);
        if(r==i)repsB.push_back(i);
        for(int j=0;j<g;j++)if(r==maps[j][i])chooseB[i].push_back(j);
    }
    return g;
}
int classes=0;
Book cur;
int register_book(){
    Book b=cur;
    sort(b.begin(),b.end());
    auto exists=known.find(b);
    if(exists!=known.end())return exists->second;
    classes++;
    size_t start=known.size();
    int aut=0;
    // normalize an ordered triple by translation, a codomain change
    // and then an element of the stabilizer of the standard embedding.
    for(auto x:b)for(auto y:b)if(x!=y){
        Book tmp;
        for(int i=0;i<16;i++)tmp[i]=norm[x^y][x^b[i]];
        for(auto z:tmp)if(z&&z!=A)for(int j:chooseB[z]){
            Book r;
            for(int i=0;i<16;i++)r[i]=maps[j][tmp[i]];
            sort(r.begin(),r.end());
            if(r==b)aut++;
            auto p=known.emplace(r,classes);
            assert(p.second||p.first->second==classes);
        }
    }
    int cnt=0;
    for(auto z:b)if(find(repsB.begin(),repsB.end(),z)!=repsB.end())cnt++;
    assert(cnt && aut%cnt==0);
    cout<<classes<<" "<<afdim(b)<<" "<<aut/cnt<<" "<<known.size()-start;
    for(auto w:b)cout<<" "<<w;
    cout<<endl;
    return classes;
}
constexpr int LW=64;
using Block=array<uint64_t,LW>;
Block disjoint[4096], flag[112];
int filled[112];
int picks[4096][7];
uint64_t calls=0,hits=0;
void build(){
    for(int i=0;i<4096;i++){
        for(int j=0;j<4096;j++)
            if(full[i^j])disjoint[i][j/64]|=1ull<<(j%64);
        for(int p=1;p<8;p++){
            int r=picks[i][p-1]=16*(p-1)+fun(i,p);
            flag[r][i/64]|=1ull<<(i%64);
        }
    }
}
void visit(int d,const Block& allow){
    calls++;
    if(d==16){hits++;register_book();return;}
    // Pick the most constrained missing direction/value pair.
    int best=5000,s=-1;
    for(int i=0;i<112;i++)if(!filled[i]){
        int score=0;
        for(int j=0;j<LW;j++)score+=__builtin_popcountll(allow[j]&flag[i][j]);
        if(!score)return;
        if(score<best){best=score;s=i;if(best==1)break;}
    }
    assert(s>=0);
    for(int j=0;j<LW;j++){
        uint64_t mask=allow[j]&flag[s][j];
        while(mask){
            int e=j*64+__builtin_ctzll(mask);
            mask&=mask-1;
            cur[d]=e;
            for(int r:picks[e])filled[r]++;
            Block next;
            for(int l=0;l<LW;l++)next[l]=allow[l]&disjoint[e][l];
            visit(d+1,next);
            for(int r:picks[e])filled[r]--;
        }
    }
}
int main(){
    initgroups();build();
    for(int b:repsB){
        Block allow;
        cur[0]=0;cur[1]=A;cur[2]=b;
        for(int x:{0,int(A),b})for(int r:picks[x])filled[r]++;
        for(int j=0;j<LW;j++)allow[j]=disjoint[0][j]&disjoint[A][j]&disjoint[b][j];
        cerr<<"B "<<b<<" before "<<classes<<" calls "<<calls<<" hits "<<hits<<endl;
        visit(3,allow);
        for(int x:{0,int(A),b})for(int r:picks[x])filled[r]--;
    }
    cerr<<"total "<<classes<<" calls "<<calls<<" hits "<<hits<<" tagged "<<known.size()<<endl;
    assert(classes==37 && hits==known.size() && hits==39614);
}
