# Factor-restricted Goldbach at 1 + 1.73789

**Xingjian Su and ChatGPT · 29 November 2026**

Assuming the Li and Chan sieve estimates listed in the paper, every sufficiently large even $N$ has a representation $N=p+rq$, where $p,q$ are prime, $r$ is 1 or prime, and $r^{100000}\le q^{73789}$. This includes the requested exponent $0.738$. For $D_b(N)$, the number of qualifying prime summands, the normalized lower coefficient is greater than $0.00107177$ at $b=0.738$ and greater than $0.00006385$ at $b=0.73789$. The threshold is ineffective. A semiprime complement remains possible.

The calculation subtracts the counts of small prime-factor triples in 13 band patterns. Using Lichtman's moving-residue level of distribution, their combined normalized cost is at most 0.3654052649. A directed lower sum on 4,449 affected product patterns saves at least 0.0588318682 in the positive mass. Together with the signed lower bound 91.65193309 and the product constant 6.7617368, this proves the stated conditional bounds.

[Paper (PDF)](Goldbach_1_plus_1_738.pdf) · [LaTeX](Goldbach_1_plus_1_738.tex) · [Python verifier](verify.py) · [Integer convolution](mass_lower.cpp) · [Lean check](Goldbach1738.lean)

## Reproduce

From the root of the repository, with Python 3.10+, a C++17 compiler with GMP development headers, and Lean 4.36.0, run

~~~sh
python3 1-plus-1.738/verify.py
mkdir -p .lean-check
lean -o .lean-check/Goldbach174695.olean Goldbach174695.lean
LEAN_PATH=.lean-check lean 1-plus-1.738/Goldbach1738.lean
~~~

The Python program checks the rational bounds in the paper using signed endpoints imported from the earlier calculation. The earlier pinned-table verification can be rerun using the commands in the root README. Lean checks the rational endpoints, the geometry of the thirteen patterns, and the final implication from eventual prime-count bounds. The distribution theorems and sieve estimates used to derive those bounds are set out in the paper. [Earlier signed bound](../1-plus-1.73808) · [Li](https://imar.ro/journals/Mathematical_Reports/Pdfs/2026/1_2/3.pdf) · [Chan](https://aixiv.science/pdf/aixiv.261111.000001v1.0.pdf) · [Lichtman](https://arxiv.org/abs/2309.08522)
