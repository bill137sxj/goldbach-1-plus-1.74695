// Lower simplex masses. The GMP product is an exact convolution of nonnegative
// coefficients packed as 128-bit digits. Each unpacked coefficient rounds down.
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using U = uint64_t;
using Wide = unsigned __int128;
constexpr U scale = 1000000000000000ULL;
struct Poly {
    int first;
    std::vector<U> c;
};
mpz_class pack(const std::vector<U>& c) {
    std::vector<Wide> words(c.begin(),c.end());
    mpz_class z;
    mpz_import(z.get_mpz_t(), words.size(), -1, sizeof(Wide), 0, 0, words.data());
    return z;
}
Poly multiply(const Poly& p,const Poly& q,const mpz_class& qz,int grid) {
    Wide sx=std::accumulate(p.c.begin(),p.c.end(),Wide(0));
    Wide sy=std::accumulate(q.c.begin(),q.c.end(),Wide(0));
    assert(sx < 100*scale && sy < 100*scale);
    // Their product is below 10^34, hence below the radix 2^128.
    mpz_class z=pack(p.c)*qz;
    std::vector<Wide> words(p.c.size()+q.c.size()-1);
    assert(mpz_sizeinbase(z.get_mpz_t(),2)<=128*words.size());
    size_t n=0;
    mpz_export(words.data(),&n,-1,sizeof(Wide),0,0,z.get_mpz_t());
    assert(n<=words.size());
    int first=p.first+q.first;
    int len=std::min<int>(words.size(),grid-first+1);
    assert(len>0);
    Poly result{first,std::vector<U>(len)};
    for (int i=0;i<len;++i) result.c[i]=static_cast<U>(words[i]/scale);
    return result;
}
int main() {
    int grid,bands,rows;
    std::cin>>grid>>bands>>rows;
    std::vector<Poly> bins; std::vector<mpz_class> base;
    std::vector<int> lnum(bands),lden(bands),hnum(bands),hden(bands);
    for(int i=0;i<bands;++i) {
        int start,n;
        std::cin>>lnum[i]>>lden[i]>>hnum[i]>>hden[i]>>start>>n;
        Poly p{start,std::vector<U>(n)};
        for (auto& x:p.c) std::cin>>x;
        base.push_back(pack(p.c)); bins.push_back(std::move(p));
    }
    std::vector<Poly> levels; std::vector<int> previous;
    for(int row=0;row<rows;++row) {
        int rank; std::cin>>rank;
        std::vector<int> s(rank);
        for(auto& x:s) std::cin>>x;
        int n=rank-1,j=0;
        while(j<n && j<(int)previous.size() && previous[j]==s[j]) ++j;
        levels.resize(j);
        while(j<n) {
            int b=s[j];
            if(!j) levels.push_back(bins[b]);
            else levels.push_back(multiply(levels.back(),bins[b],base[b],grid));
            ++j;
        }
        previous.assign(s.begin(),s.end()-1);
        int b=s.back();
        const Poly& pref=levels.back();
        int lower=((int64_t)grid*(hden[b]-hnum[b])+hden[b]-1)/hden[b];
        int upper=(int64_t)grid*(lden[b]-lnum[b])/lden[b]-n;
        lower=std::max(lower,pref.first);
        upper=std::min<int>(upper,pref.first+pref.c.size()-1);
        Wide sum=0;
        for(int k=lower;k<=upper;++k) {
            // Every prefix cell in this coefficient lies wholly inside the final band.
            // The greatest possible final exponent is (grid-k)/grid.
            sum+=Wide(pref.c[k-pref.first])*grid/(grid-k);
        }
        assert(sum<100*scale);
        std::cout<<static_cast<U>(sum)<<'\n';
    }
    assert(std::cin);
}
