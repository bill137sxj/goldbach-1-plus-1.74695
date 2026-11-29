"""Certify binary Goldbach multiplicities for the 50 million even numbers above 4*10**18."""
import argparse
from array import array
import json
from math import gcd, isqrt, prod
from pathlib import Path
import sys

BASE = 4 * 10**18
COUNT = 50_000_000
BLOCK = 65_536
CERTIFICATE = Path(__file__).with_name('prime-certificate.json')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_primes(data):
    known = {2}
    for n, a, factors in data['primes']:
        require(n > 2 and n not in known and 1 < a < n, 'invalid prime record')
        require(len({p for p, _ in factors}) == len(factors), 'repeated factor')
        require(all(p in known and type(k) is int and k > 0 for p, k in factors), 'unknown factor')
        require(prod(p**k for p, k in factors) == n - 1, 'incomplete factorization')
        require(pow(a, n-1, n) == 1, 'failed Fermat identity')
        require(all(gcd(pow(a, (n-1)//p, n)-1, n) == 1 for p, _ in factors), 'failed order test')
        known.add(n)
    anchors = data['anchors']
    require(len(anchors) == len(set(anchors)) == 512, 'wrong number of distinct primes')
    require(all(q in known and BASE-22_023 <= q < BASE for q in anchors), 'invalid large prime')
    return anchors


def odd_prime_sieve(size):
    """Index j represents 2*j+1, for 0 <= j < size."""
    prime = bytearray([1]) * size
    prime[0] = 0
    for p in range(3, isqrt(2*size-1)+1, 2):
        if prime[p//2]:
            start = p*p//2
            prime[start::p] = bytes((size-1-start)//p+1)
    return prime


def block_counts(prime, start, size, shifts):
    """Count all valid shifts at once in base 2^16. Every digit is at most 512."""
    window = prime[start:start+size+max(shifts)]
    digits = bytearray(2*len(window))
    digits[::2] = window
    packed = int.from_bytes(digits, 'little')
    total = sum(packed >> (16*s) for s in shifts)
    mask = (1 << (16*size))-1
    counts = array('H')
    require(counts.itemsize == 2, 'requires 16-bit unsigned short')
    counts.frombytes((total & mask).to_bytes(2*size, 'little'))
    if sys.byteorder != 'little':
        counts.byteswap()
    return counts


def plain(data):
    print(len(data['primes']))
    for n, a, factors in data['primes']:
        print(n, a, len(factors), *(v for pair in factors for v in pair))
    print(len(data['anchors']))
    print(*data['anchors'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--witness', type=int, help='print every certified pair for one even target')
    parser.add_argument('--plain', action='store_true', help='emit the integers for independent.cpp')
    args = parser.parse_args()
    data = json.loads(CERTIFICATE.read_text())
    if args.plain:
        plain(data)
        return
    anchors = read_primes(data)
    shifts = [(BASE+1-q)//2 for q in anchors]
    prime = odd_prime_sieve(COUNT+max(shifts))
    if args.witness is not None:
        n = args.witness
        require(n % 2 == 0 and BASE < n <= BASE+2*COUNT, 'outside the verified interval')
        for q in anchors:
            if prime[(n-q)//2]:
                print(f'{n} = {n-q} + {q}')
        return
    minimum = len(anchors)+1
    first_minimum = total = 0
    for start in range(0, COUNT, BLOCK):
        counts = block_counts(prime, start, min(BLOCK, COUNT-start), shifts)
        local_minimum = min(counts)
        if local_minimum < minimum:
            minimum = local_minimum
            first_minimum = BASE+2*(start+counts.index(minimum)+1)
        total += sum(counts)
    require(minimum > 0, 'an even target was uncovered')
    print(f'Verified {COUNT} even targets and {len(anchors)} distinct certified large primes.')
    print(f'Minimum {minimum}; first attained at {first_minimum}; total partitions {total}.')


if __name__ == '__main__':
    main()
