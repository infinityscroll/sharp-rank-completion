// All possible exchanges of 29 neighbors for one new word in one
// Gabidulin set, plus losses, clean examples, and rejected inputs.
#ifdef NDEBUG
#error "Enable assertions"
#endif
#include "repair.hpp"
#include <cassert>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using rank_repair::Word;

// Gabidulin code x -> a x + b x^2 on F_16 with modulus x^4+x+1.
int mul(int a,int b){
    int z=0;
    while(b){
        if(b&1)z^=a;
        b>>=1;
        a<<=1;
        if(a&16)a^=19;
    }
    return z;
}
int true_rank(int m){
    int kernel=0;
    for(int x=0;x<16;x++){
        int y=0;
        for(int i=0;i<4;i++)if((x>>i)&1)y^=(m>>(i*4))&15;
        kernel+=!y;
    }
    int s=4;
    while(kernel>1){kernel>>=1;--s;}
    return s;
}
vector<Word> make_m(){
    vector<Word> words;
    for(int a=0;a<16;a++)for(int b=0;b<16;b++){
        int w=0;
        for(int i=0;i<4;i++){
            int x=1<<i;
            w|=(mul(a,x)^mul(b,mul(x,x)))<<(4*i);
        }
        words.push_back(w);
    }
    sort(words.begin(),words.end());
    return words;
}
int main(){
    auto M=make_m();
    vector<int> r(65536);
    for(int i=0;i<65536;i++){
        r[i]=true_rank(i);
        assert(r[i]==rank_repair::rank(i));
    }
    for(int i=0;i<256;i++)for(int j=0;j<i;j++)assert(r[M[i]^M[j]]>=3);
    int low=0,high=0;
    int checked=0;
    for(int g=0;g<65536;g++){
        if(binary_search(M.begin(),M.end(),g))continue;
        vector<Word> C;
        for(Word x:M)if(r[x^g]>=3)C.push_back(x);
        if(C.size()==221){high++;continue;}
        assert(C.size()==227);
        ++low;
        // Place the exceptional input across the stream so that matrix
        // ordering cannot be relied on by the recovery algorithm.
        for(int loss=0;loss<=3;loss++){
            vector<Word> Y(C.begin()+loss,C.end());
            if(g%2)reverse(Y.begin(),Y.end());
            Y.insert(Y.begin()+(g%(Y.size()+1)),Word(g));
            auto R=rank_repair::repair(Y.data(),Y.size());
            assert(R.remove==g && R.conflicts==29);
            for(auto x:R.full)assert(binary_search(M.begin(),M.end(),x));
            sort(R.full.begin(),R.full.end());
            assert(equal(R.full.begin(),R.full.end(),M.begin()));
            checked++;
        }
    }
    int clean=0;
    for(int i=0;i<256;i++){
        rotate(M.begin(),M.begin()+1,M.end());
        for(int k=0;k<=31;k++){
            auto z=rank_repair::repair(M.data()+k,M.size()-k);
            assert(z.remove<0);
            sort(z.full.begin(),z.full.end());
            vector<Word> U(M);
            sort(U.begin(),U.end());
            assert(equal(z.full.begin(),z.full.end(),U.begin()));
            clean++;
        }
    }
    int rejected=0;
    for(int k=0;k<3;k++){
        auto V=M;
        if(k==0)V.back()=V[0];
        if(k==1)V.back()=V[0]^1;
        if(k==2)V.resize(224);
        try{(void)rank_repair::repair(V.data(),V.size());}
        catch(const invalid_argument&){rejected++;}
    }
    assert(rejected==3 && low==57600 && high==7680 && checked==230400 && clean==8192);
    cout<<"neighbors29 "<<low<<" neighbors35 "<<high<<" repairs "<<checked
        <<" clean "<<clean<<" invalid "<<rejected<<endl;
}
