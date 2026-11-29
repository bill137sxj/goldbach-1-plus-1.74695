// Recheck the prime certificates, sieve all integers through the largest
// difference, and count pairs for each even target using ordinary integer arrays.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>

using U64 = std::uint64_t;
using U128 = unsigned __int128;
constexpr U64 base = 4000000000000000000ULL;
constexpr int targets = 50000000;

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid certificate or count");
}

U64 read_number() {
    U64 value;
    require(bool(std::cin >> value));
    return value;
}

U64 power_mod(U64 a, U64 e, U64 n) {
    U64 result = 1;
    for (; e; e >>= 1) {
        if (e & 1) result = U128(result)*a % n;
        a = U128(a)*a % n;
    }
    return result;
}

std::set<U64> certified_primes() {
    std::set<U64> primes{2};
    auto records = read_number();
    for (U64 i = 0; i < records; ++i) {
        U64 n = read_number(), a = read_number(), factors = read_number();
        require(n > 2 && a > 1 && a < n && factors && power_mod(a,n-1,n)==1);
        U64 left = n-1;
        std::set<U64> divisors;
        for (U64 j = 0; j < factors; ++j) {
            U64 p = read_number(), k = read_number();
            require(primes.count(p) && divisors.insert(p).second && k > 0);
            for (U64 v = 0; v < k; ++v) {
                require(left % p == 0);
                left /= p;
            }
            U64 residue = power_mod(a,(n-1)/p,n);
            require(residue && std::gcd(residue-1,n)==1);
        }
        require(left == 1 && primes.insert(n).second);
    }
    return primes;
}

int main() {
    const auto known = certified_primes();
    const auto size = read_number();
    require(size == 512);
    std::set<int> gaps;
    for (U64 i = 0; i < size; ++i) {
        U64 q = read_number();
        require(known.count(q) && q < base && base-q <= 22023);
        require(gaps.insert(static_cast<int>(base-q)).second);
    }
    int largest = 2*targets + *gaps.rbegin();
    std::vector<unsigned char> prime(largest+1,1);
    prime[0] = prime[1] = 0;
    for (int p = 2; p <= largest/p; ++p)
        if (prime[p])
            for (int m = p*p; m <= largest; m += p) prime[m] = 0;

    constexpr int block = 16384;
    std::vector<unsigned short> count(block);
    U64 total = 0, first_minimum = 0;
    unsigned minimum = size+1;
    for (int start = 0; start < targets; start += block) {
        int length = std::min(block, targets-start);
        std::fill_n(count.begin(),length,0);
        for (int gap : gaps) {
            const unsigned char* first = prime.data()+2*(start+1)+gap;
            for (int j = 0; j < length; ++j) count[j] += first[2*j];
        }
        for (int j = 0; j < length; ++j) {
            total += count[j];
            if (count[j] < minimum) {
                minimum = count[j];
                first_minimum = base+2*U64(start+j+1);
            }
        }
    }
    require(minimum > 0);
    std::cout << "Verified " << targets << " even targets and " << size
              << " distinct certified large primes.\nMinimum " << minimum
              << "; first attained at " << first_minimum
              << "; total partitions " << total << ".\n";
}
