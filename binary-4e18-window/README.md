# Thirteen Goldbach partitions throughout a finite interval

**Xingjian Su and ChatGPT · 29 November 2026**

Put $B=4\cdot10^{18}$. There is one explicit set of 512 primes $Q\subset[B-22023,B-113]$ such that every even $B<N\le B+10^8$ has **at least 13 distinct pairs** $N=p+q$ with $p$ prime and $q\in Q$. The interval contains 50,000,000 even integers. All smaller summands satisfy $115\le p\le100022023$, so distinct values of $q$ give distinct unordered pairs.

Within this fixed set, the minimum is exactly 13. It is first attained at **4,000,000,000,075,979,206**. The total number of pairs from the set over the whole interval is **2,949,506,366**. One of the 13 pairs at the first minimum is

$$
4{,}000{,}000{,}000{,}075{,}979{,}206
=75{,}981{,}293+3{,}999{,}999{,}999{,}999{,}997{,}913.
$$

Oliveira e Silva, Herzog and Pardi verified binary Goldbach through the left endpoint. A separate live computation reports coverage beyond this window. The certificate here gives fixed large summands, multiplicities, and reproducible witnesses throughout the window. [2014 paper](https://doi.org/10.1090/S0025-5718-2013-02787-1) · [Live computation](https://goldbach.net01.io/)

## Why the certificate works

The JSON lists the 512 large primes and 2,676 recursive primality certificates, with 2 as base case. For a candidate $q$, the verifier checks a complete factorization of $q-1$ into previously certified primes and a base $a$ with $a^{q-1}=1\pmod q$. For each prime divisor $s\mid q-1$ it checks $\gcd(a^{(q-1)/s}-1,q)=1$. For every prime $\ell\mid q$, these identities force the order of $a$ modulo $\ell$ to equal $q-1$. Hence $q-1\mid\ell-1$, which forces $q=\ell$.

Write each target as $N=B+2(j+1)$ for $0\le j<50{,}000{,}000$. For every chosen $q$, set $s_q=(B+1-q)/2$. The complementary integer is exactly $2(j+s_q)+1$. An Eratosthenes sieve gives its primality. Summing the corresponding 512 indicators gives the exact number of partitions for that target.

The Python checker computes many counts at once as digits in base $2^{16}$. No digit exceeds 512, so addition creates no carries between targets. The independent C++ checker sieves all integers and increments a separate ordinary counter for each target. Both verify the large-prime certificates, the minimum, its first occurrence and the total. Neither uses any analytic conjecture. For any fixed finite set $Q$, distinct auxiliary odd primes $s_q$ and the Chinese remainder theorem give arbitrarily large even $N\equiv q\pmod{s_q}$ for every $q\in Q$. Once $N-q>s_q$, none of those differences is prime. An argument covering all even integers must allow the choice of summands to grow.

## Reproduce

Run in this directory with Python 3.10 or newer. The second checker uses a C++17 compiler supporting unsigned 128-bit integers.

```sh
python3 verify.py
python3 verify.py --witness 4000000000075979206
g++ -O3 -std=c++17 independent.cpp -o independent
python3 verify.py --plain | ./independent
```

The two full checks print the same summary. The witness command prints all 13 pairs at the first minimum. [Certificate](prime-certificate.json) · [Python checker](verify.py) · [C++ checker](independent.cpp)
