// Second enumeration of compatible pairs of size-fifteen fibers.
// This implementation also completes the second fiber before searching.
// It guesses its missing projected word, uses double covers in 3 bits,
// and searches the eight possible lifts by finite domain propagation.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <fstream>
#include <numeric>
#include <set>
#include <string>

#ifdef NDEBUG
#error "Use a build with assertions"
#endif
namespace {
using namespace std;
using mask=uint64_t;
using word=unsigned short;
using code=array<word,16>;
using dots=array<word,7>;
unsigned row(unsigned m,unsigned i){ return (m>>(4*i))&15; }
int ranktab[65536];
int linrank(int x){
    // Eliminate full rows. This does not use counting kernels.
    int base[4]={}, r=0;
    while(x){
        int v=x&15;
        x>>=4;
        while(v){
            int j=__builtin_ctz(v);
            if(base[j])v^=base[j];
            else{base[j]=v;r++;break;}
        }
    }
    return r;
}
int evaluate3(int x,int t){
    return ((t&1)?row(x,0):0)^((t&2)?row(x,1):0)^((t&4)?row(x,2):0);
}
int count(mask m){return __builtin_popcountll(m);}
int take(mask &m){assert(m);int x=__builtin_ctzll(m);m&=m-1;return x;}
mask single(int x){assert(0<=x && x<64);return mask(1)<<x;}
int coordinate(int x,int j){return (x>>(3*j))&7;}
int act(int x,int t){
    int s=0;for(int j=0;j<3;j++)if(t>>j&1)s^=coordinate(x,j);return s;
}
int image[512][7];
bool distinct[512];
int first[15];
int dir,root,deleted;
int selected[16];
int lift[512][8];
array<int,8> options[512]; // options[difference][color at a selected point]
vector<int> extension;
uint64_t leaves,norm_pairs,roots,calls,prunes;
int surviving,hi;
std::ostream* goodout;
unsigned histogram[257];

void solution(){
    // Verify the 16 lifts by Gaussian elimination. The missing word at
    // selected[0] is exempt only from comparison with the first fiber.
    for(int i=0;i<16;i++)for(int j=0;j<i;j++)assert(ranktab[selected[i]^selected[j]]==3);
    ++norm_pairs;
    int cover[16][7]={};
    for(int m:extension){
        int b=m>>12;
        if(b==dir)continue;
        int q=1;
        for(;q<16 && ranktab[m^selected[q]]>=3;q++){}
        if(q!=16)continue;
        for(int i=0;i<7;i++)cover[b][i]|=1<<evaluate3(m,i+1);
    }
    int bound=32;
    for(int d=1;d<16;d++)if(d!=dir){
        int best=16;
        for(int j:cover[d])best=min(best,count(j));
        bound+=best;
    }
    histogram[bound]++;
    if(bound<=194){hi=max(hi,bound);return;}
    assert(bound==256);
    ++surviving;
    code s;
    for(int i=0;i<16;i++)s[i]=selected[i];
    sort(s.begin()+1,s.end());
    *goodout<<root<<" "<<deleted<<" "<<dir;
    for(auto m:s)*goodout<<" "<<m;
    *goodout<<"\n";
}
int points[16];
void search_colors(unsigned free, const array<unsigned,16>& dom){
    if(!free){solution();return;}
    int k=-1,best=9;
    for(unsigned f=free;f;f&=f-1){
        int i=__builtin_ctz(f);
        int sz=count(dom[i]);
        if(sz<best){best=sz;k=i;if(best==1)break;}
    }
    assert(k>0);
    free^=1<<k;
    for(unsigned m=dom[k];m;m&=m-1){
        int c=__builtin_ctz(m);
        auto nd=dom;
        bool feasible=true;
        for(unsigned f=free;f;f&=f-1){
            int i=__builtin_ctz(f);
            nd[i]&=options[points[k]^points[i]][c];
            if(!nd[i]){feasible=false;break;}
        }
        if(feasible){
            selected[k]=lift[points[k]][c];
            search_colors(free,nd);
        }
    }
}
int pot[64];
int cnt;
mask cls[56],edge[64];
int attr[512][7];
int target[56];
void next_cover(mask remain,int depth){
    ++calls;
    int left=16-depth;
    if(count(remain)<left)return;
    if(!left){
        ++leaves;
        array<unsigned,16> dom{};
        for(int i=1;i<16;i++)dom[i]=options[points[0]^points[i]][0];
        selected[0]=lift[points[0]][0];
        search_colors(65534,dom);
        return;
    }
    // Choose the scarcest unfinished coordinate. Each bucket must
    // end with precisely two elements, including the guessed hole.
    int key=-1,score=70;
    for(int k=0;k<56;k++)if(target[k]){
        int extra=count(remain&cls[k])-target[k];
        if(extra<0){++prunes;return;}
        if(extra<score){key=k;score=extra;}
    }
    assert(key>=0);
    mask candidates=remain&cls[key];
    while(count(candidates)>=target[key]){
        int x=take(candidates);
        remain&=~single(x);
        int id=pot[x];
        points[depth]=id;
        mask rest=remain&edge[x];
        for(int e:attr[id])if(!--target[e])rest&=~cls[e];
        next_cover(rest,depth+1);
        for(int e:attr[id])++target[e];
    }
}
void node(){
    // Build independent coordinates on the three-dimensional quotient.
    int pivot=__builtin_ctz(dir);
    int basis[3]={},i=0;
    for(int j=0;j<4;j++)if(j!=pivot)basis[i++]=1<<j;
    int rep[8]={};
    for(int x=0;x<8;x++)for(int j=0;j<3;j++)if(x>>j&1)rep[x]^=basis[j];
    fill(cls,cls+56,0);
    cnt=0;
    for(int v=0;v<512;v++){
        for(int j=0;j<8;j++){
            int w=dir<<12;
            for(int a=0;a<3;a++)w|=(rep[coordinate(v,a)]^((j>>a&1)?dir:0))<<(4*a);
            lift[v][j]=w;
        }
        for(int a=0;a<8;a++){
            options[v][a]=0;
            for(int b=0;b<8;b++)if(ranktab[lift[v][a]^lift[0][b]]==3)options[v][a]|=1<<b;
        }
        bool compatible=true;
        for(int a:first)if(ranktab[lift[v][0]^a]<3){compatible=false;break;}
        if(!compatible)continue;
        assert(cnt<63);
        pot[cnt]=v;
        for(int h:attr[v])cls[h]|=single(cnt);
        cnt++;
    }
    if(cnt<15)return;
    for(int i=0;i<cnt;i++){
        edge[i]=0;
        for(int j=0;j<cnt;j++)if(distinct[pot[i]^pot[j]])edge[i]|=single(j);
    }
    for(int hole=0;hole<512;hole++){
        mask R=0;
        for(int i=0;i<cnt;i++)if(distinct[pot[i]^hole])R|=single(i);
        if(count(R)<15)continue;
        fill(target,target+56,2);
        for(int a:attr[hole])--target[a];
        points[0]=hole;
        ++roots;
        next_cover(R,1);
    }
}
} // namespace
int main(int argc,char**argv){
    using namespace std;
    if(argc!=2)return 2;
    ofstream out(argv[1]);assert(out);
    goodout=&out;
    for(int i=0;i<65536;i++)ranktab[i]=linrank(i);
    for(int v=0;v<512;v++){
        int images=1;
        for(int t=1;t<=7;t++){
            int f=act(v,t);
            image[v][t-1]=f;
            attr[v][t-1]=8*(t-1)+f;
            images|=1<<f;
        }
        distinct[v]=count(images)>=4;
    }
    int d,aut,how,num=0;
    while(cin>>root>>d>>aut>>how){
        ++num;assert(root==num);
        int C[16];
        for(auto& a:C){cin>>a;assert(cin&&a>=0&&a<4096);}
        assert(C[0]==0);
        // Test translation equivalence of all 16 deletion choices,
        // rather than relying on a dimension supplied in the input.
        bool linear=true;
        for(int a:C)for(int b:C)if(find(C,C+16,a^b)==C+16)linear=false;
        assert((d==4)==linear);
        auto n0=norm_pairs,h0=leaves;
        for(deleted=0;deleted<(linear?1:16);deleted++){
            int t=0;
            for(int i=0;i<16;i++)if(i!=deleted)first[t++]=C[i];
            extension.clear();
            for(int u=4096;u<65536;u++){
                int j=0;
                while(j<15&&ranktab[u^first[j]]>=3)j++;
                if(j==15)extension.push_back(u);
            }
            for(dir=1;dir<=15;dir++)node();
        }
        cerr<<root<<" projected "<<leaves-h0<<" lifted "<<norm_pairs-n0<<" nodes "<<calls<<endl;
    }
    assert(num==37 && surviving==240 && hi==194);
    out.close();
    cerr<<"maximum other "<<hi<<" survivors "<<surviving<<" tested "<<norm_pairs<<endl;
    for(int i=0;i<=256;i++)if(histogram[i])cout<<i<<" "<<histogram[i]<<endl;
}
