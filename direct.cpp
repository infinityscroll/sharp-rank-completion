// First enumeration. Generate projected sets of size fifteen directly.
// Solve the lifting equations over GF(2) and check the final expansion.
#ifdef NDEBUG
#error "Assertions are required"
#endif
#include <fstream>
#include <cstdlib>
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using namespace std;
using U=uint64_t;
int value[65536][16];
int rank4[65536];
int red(int z,int e){
    int w=0;
    for(int i=0;i<3;i++){
        int r=z>>(4*i)&15;
        w|=min(r,r^e)<<(4*i);
    }
    return w;
}
int M[16], A[15], type,omit,delta;
int R[64],len;
U neighbors[64],hit[7*16];
int us[112],gr[64][7];
int B[15];
U bit(int i){assert(i>=0 && i<64);return 1ull<<i;}
uint64_t calls=0,projected=0;
int good=0;
int success=0,okcases=0;
vector<int>tail;
constexpr int S=100000;
int lowwt=100000000, maxExtra=0, minExtra=65536, mincost=65536;
uint64_t checked=0,compared=0;
int cost29=0,cost35=0;
int smallest_union=256;
ofstream keep;
void weigh(int Bf[]){
    assert(type==36);
    for(int x:M)for(int j=0;j<16;j++)assert(rank4[x^Bf[j]]>=3);
    vector<int> D(M,M+16);
    D.insert(D.end(),Bf,Bf+16);
    vector<int> full=D,extras;
    for(int y:tail){
        if((y>>12)==delta)continue;
        bool ok=true;
        for(int k=0;k<15;k++)if(rank4[y^Bf[k]]<3){ok=false;break;}
        if(!ok)continue;
        if(rank4[y^M[omit]]>=3&&rank4[y^Bf[15]]>=3)full.push_back(y);
        else extras.push_back(y);
    }
    assert(full.size()==256);
    bool inside[65536]={};
    for(int z:full)inside[z]=true;
    for(int v:full)for(int w:full){
        assert(inside[v^w]);
        assert(v==w||rank4[v^w]>=3);
    }
    vector<vector<int>> adj;
    for(int z:extras){
        vector<int> T;
        for(int j=0;j<256;j++)if(rank4[full[j]^z]<3)T.push_back(j);
        assert(T.size()==29||T.size()==35);
        if(T.size()==29){
            cost29++;

        }else cost35++;
        mincost=min(mincost,int(T.size()));
        adj.push_back(T);
    }
    // Normalize the missing word using the *lowest* set bit of delta
    // for comparison with the other implementation only.
    int shear = 0;
    for(int i=0;i<3;i++)
        if((Bf[15]>>(4*i))&(delta&-delta))shear ^= delta<<(4*i);
    array<int,15> rows;
    for(int j=0;j<15;j++)rows[j]=Bf[j]^shear;
    sort(rows.begin(),rows.end());
    keep<<type<<" "<<omit<<" "<<delta<<" "<<(Bf[15]^shear);
    for(int v:rows)keep<<" "<<v;
    keep<<"\n";
    maxExtra=max(maxExtra,int(extras.size()));
    minExtra=min(minExtra,int(extras.size()));
    for(int a=0;a<int(extras.size());a++){
        bool lost[256]={};
        int degree[256]={};
        for(int j:adj[a])lost[j]=true;
        vector<int> allowed;
        for(int b=0;b<int(extras.size());b++)if(rank4[extras[a]^extras[b]]>=3){
            allowed.push_back(b);
            for(int j:adj[b])degree[j]++;
        }
        checked++;
        for(int b:allowed){
            int wt=0, both=adj[a].size();
            for(int j:adj[b])if(!lost[j]){
                assert(degree[j]>0);
                wt+=S/degree[j];
                both++;
            }
            smallest_union=min(smallest_union,both);
            compared++;
            lowwt=min(lowwt,wt);
            if(wt<=S){cerr<<"WEIGHT FAILURE "<<wt<<" "<<type<<" "<<delta<<" "<<a<<" "<<b<<endl;abort();}
        }
    }
}

int top=0,top_global=0,surviving=0;
uint64_t inspected=0;

int hist[257]={};
// Count possible values in each remaining fiber with fixed final row.
void bound(int *Bf){
    inspected++;
    int nums[16][7]={};
    for(int v:tail){
        if((v>>12)==delta)continue;
        bool ok=true;
        for(int i=0;i<15;i++)if(rank4[v^Bf[i]]<3){ok=false;break;}
        if(!ok)continue;
        for(int j=0;j<7;j++)nums[v>>12][j]|=1<<value[v][j+1];
    }
    int cap=32;
    for(int b=1;b<16;b++)if(b!=delta){
        int t=16;
        for(int v:nums[b])t=min(t,__builtin_popcount(v));
        cap+=t;
    }
    hist[cap]++;
    if(cap>194){
        okcases++;
        assert(cap==256);
        weigh(Bf);
    }else top=max(cap,top);
}
uint64_t dimensions[46];
// For each of the 15 projected words choose three bits specifying
// additions of delta to its first three rows. The low bit of each
// equation is its right hand side. Insert equations by leading pivot.
void lifts(){
    U basis[45]={};
    int d=45;
    // Assign no delta correction to index 0. This is a row shear.
    for(int i=0;i<3;i++){ basis[i]=bit(i+1);d--; }
    for(int i=0;i<15;i++)for(int j=0;j<i;j++){
        int v=B[i]^B[j];
        for(int p=1;p<8;p++)if(value[v][p]==0||value[v][p]==delta){
            int rhs=value[v][p]==0;
            U form=U(rhs)^(U(p)<<(1+3*i))^(U(p)<<(1+3*j));
            while(form>1){
                int z=62-__builtin_clzll(form);
                if(!basis[z]){basis[z]=form;d--;break;}
                form^=basis[z];
            }
            if(form==1)return;
        }
    }
    success++;dimensions[d]++;
    int corr[8]={};
    for(int i=0;i<8;i++)for(int j=0;j<3;j++)if(i>>j&1)corr[i]^=delta<<(4*j);
    assert(d<=6);
    for(int a=0;a<(1<<d);a++){
        U w=1;
        int v=a;
        for(int i=0;i<45;i++){
            if(!basis[i]){
                if(v&1)w|=bit(i+1);
                v>>=1;
            }else if(__builtin_parityll(basis[i]&w))w|=bit(i+1);
        }
        int Bf[16]={};
        for(int i=0;i<15;i++){
            Bf[i]=B[i]^corr[(w>>(1+3*i))&7]^(delta<<12);
            Bf[15]^=Bf[i];
        }
        for(int i=0;i<16;i++)for(int j=0;j<i;j++)assert(rank4[Bf[i]^Bf[j]]==3);
        for(int i=0;i<15;i++)for(int a:A)assert(rank4[Bf[i]^a]>=3);
        bound(Bf);
    }
}
// Increasing order eliminates duplicates. On each nonzero input of
// the 3-space the quotient buckets have capacity two.
void test(int l,U mask){
    calls++;
    if(l==15){
        projected++;lifts();
        return;
    }
    int left=15-l;
    if(__builtin_popcountll(mask)<left)return;
    for(int i=0;i<7;i++){
        int sum=0;
        for(int a=0;a<16;a++){
            if(a>(a^delta))continue;
            int j=i*16+a;
            sum+=min(2-us[j],__builtin_popcountll(mask&hit[j]));
        }
        if(sum<left)return;
    }
    while(__builtin_popcountll(mask)>=left){
        int j=__builtin_ctzll(mask);
        mask&=mask-1;
        B[l]=R[j];
        U e=mask&neighbors[j];
        for(int z:gr[j])if(++us[z]==2)e&=~hit[z];
        test(l+1,e);
        for(int z:gr[j])--us[z];
    }
}
// R contains precisely the projected words that respect the first
// fiber. A choice of lifts cannot affect compatibility with this fiber.
void group(){
    len=0;

    fill(hit,hit+112,0ull);
    for(int z=0;z<4096;z++)if(red(z,delta)==z){
        int y=z+4096*delta;
        bool ok=true;
        for(int a:A)if(rank4[y^a]<3){ok=false;break;}
        if(!ok)continue;
        assert(len<63);
        R[len]=z;
        for(int d=1;d<8;d++){
            int b=value[z][d];
            int r=gr[len][d-1]=16*(d-1)+min(b,b^delta);
            hit[r]|=bit(len);
        }
        len++;
    }
    for(int i=0;i<len;i++){
        neighbors[i]=0;
        for(int j=0;j<len;j++)
          if(rank4[(R[i]^R[j])+(delta<<12)]>=3)neighbors[i]|=bit(j);
    }
    uint64_t last=projected;
    test(0,bit(len)-1);
    if(projected>last)good++;
}
int main(int argc,char**argv){
    if(argc!=2)return 2;
    keep.open(argv[1]);assert(keep);
    int ntypes=0;
    for(int z=0;z<65536;z++){
        int f=0;
        for(int i=0;i<16;i++){
            int b=0;
            for(int j=0;j<4;j++)if((i>>j)&1)b^=z>>(4*j)&15;
            value[z][i]=b;
            f+=b==0;
        }
        rank4[z]=4-__builtin_ctz(f);
    }
    int d,aut,cnt;
    while(cin>>type>>d>>aut>>cnt){
        ++ntypes;
        assert(ntypes==type);
        for(auto& v:M){cin>>v;assert(cin && v>=0 && v<4096);}
        assert(M[0]==0);
        for(int i=0;i<16;i++)for(int j=0;j<i;j++)
            assert(rank4[M[i]^M[j]]==3);
        if(d==4)for(int i:M)for(int j:M)assert(find(M,M+16,i^j)!=M+16);
        uint64_t last=projected,step=calls;
        top=good=success=okcases=0;inspected=0;
        fill(dimensions,dimensions+46,0);
        
        for(omit=0;omit<(d==4?1:16);omit++){
            int i=0;
            for(int v:M)if(v!=M[omit])A[i++]=v;
            tail.clear();
            for(int y=4096;y<65536;y++){
                bool ok=true;
                for(int a:A)if(rank4[y^a]<3){ok=false;break;}
                if(ok)tail.push_back(y);
            }
            for(delta=1;delta<=15;delta++)group();
        }
        top_global=max(top_global,top);surviving+=okcases;
        cerr<<type<<" "<<good<<" "<<calls-step<<" "<<projected-last<<" maxother "<<top<<" tests "<<inspected<<" lifted "<<success<<" survived "<<okcases<<" hist";
        for(int k=0;k<46;k++)if(dimensions[k])cerr<<" "<<k<<":"<<dimensions[k];
        cerr<<endl;
    }
    keep.close();
    assert(ntypes==37 && mincost>=29 && lowwt>120000 && smallest_union>=41);
    assert(surviving==240 && top_global==194);
    cerr<<"minunion "<<smallest_union<<endl;
    cerr<<"checked "<<checked<<" comparisons "<<compared<<" minweight "<<lowwt<<" costs "<<cost29<<" "<<cost35<<" mincost "<<mincost<<" extra range "<<minExtra<<" "<<maxExtra<<endl;
    for(int i=0;i<=256;i++)if(hist[i])cout<<i<<" "<<hist[i]<<endl;
}
