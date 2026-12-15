// Exact repair for 225 through 256 binary 4-by-4 matrices at distance three.
// C++17. Matrix entry (i,j) is bit 4*i+j. Output order is unspecified.
#pragma once
#include <array>
#include <cstdint>
#include <cstddef>
#include <algorithm>
#include <stdexcept>
#include <utility>

namespace rank_repair {
using Word = std::uint16_t;
struct Result {
    std::array<Word,256> full{};
    int remove = -1;
    int conflicts = 0;
};
inline int rank(Word x){
    unsigned head[4]={};
    int s=0;
    for(int j=0;j<4;j++,x>>=4){
        int a=x&15;
        for(int i=0;i<4;i++)if(a&(1<<i)){
            if(head[i])a^=head[i];
            else{head[i]=a;s++;break;}
        }
    }
    return s;
}

inline Result repair(const Word* data, std::size_t n){
    if(n<225 || n>256 || !data)throw std::invalid_argument("invalid size");
    std::array<std::uint64_t,1024> marks{};
    std::array<Word,10> chosen{};
    // Low 17 bits are augmented vectors and high bits record basis indices.
    std::array<unsigned,17> pivot{};
    unsigned d=0, used=0;
    for(std::size_t k=0;k<n;k++){
        Word x=data[k];
        auto& bucket=marks[x>>6];
        auto bit=std::uint64_t(1)<<(x&63);
        if(bucket&bit)throw std::invalid_argument("duplicate");
        bucket|=bit;
        unsigned v=65536u|x;
        bool independent=false;
        for(int b=16;b>=0;b--)if(v&(1u<<b)){
            if(pivot[b])v^=pivot[b];
            else{
                if(d==10)throw std::invalid_argument("span too large");
                chosen[d]=x;
                pivot[b]=v|(1u<<(17+d));
                d++;
                independent=true;
                break;
            }
        }
        if(!independent)used|=v>>17;
    }
    Result res;
    if(d==10){
        unsigned e=used^1023u;
        if(!e || (e&(e-1)))throw std::invalid_argument("no unique correction");
        unsigned i=0;
        while((1u<<i)!=e)i++;
        res.remove=chosen[i];
        chosen[i]=chosen[9];
        d--;
    }
    if(d!=9)throw std::invalid_argument("wrong span dimension");
    res.full[0]=chosen[0];
    for(int i=1;i<=8;i++){
        int n0=1<<(i-1);
        for(int j=0;j<n0;j++)res.full[j+n0]=res.full[j]^chosen[0]^chosen[i];
    }
    int present=0;
    for(Word x:res.full){
        if(x!=chosen[0] && rank(x^chosen[0])<3)
            throw std::invalid_argument("low rank in affine span");
        bool seen=(marks[x>>6]>>(x&63))&1u;
        present+=seen;
        if(res.remove>=0 && rank(x^Word(res.remove))<3){
            if(seen)throw std::invalid_argument("incompatible outlier");
            res.conflicts++;
        }
    }
    if(std::size_t(present)+(res.remove>=0)!=n || (res.remove>=0&&res.conflicts!=29))
        throw std::invalid_argument("failed validation");
    return res;
}
} // namespace rank_repair
