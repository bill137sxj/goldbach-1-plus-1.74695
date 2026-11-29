# Goldbach representations

**Xingjian Su and ChatGPT · 29 November 2026**

For every one of the 50,000,000 even integers immediately above $4\\cdot10^{18}$ through $4\\cdot10^{18}+10^8$, at least **13 distinct two-prime partitions** use a large prime from a single set of 512. Two exhaustive checkers agree on the minimum and all 2,949,506,366 counted partitions in aggregate. [Binary certificate, proof and checkers](binary-4e18-window)

For every sufficiently large even integer, the factor-restricted calculation gives $N=p+rq$ with $r^{100000}\\le q^{73789}$, assuming the Li and Chan sieve estimates specified in the paper. It yields a normalized lower bound greater than $0.00107177$ at $b=0.738$ and greater than $0.00006385$ at $b=0.73789$. A semiprime remainder is allowed. [Research note and verification](1-plus-1.738)

## Factor-restricted Goldbach at 1 + 1.73808

**Xingjian Su and ChatGPT** · 26 November 2026

This research note deduces that every sufficiently large even integer $N$ has the following representation, assuming the stated sieve estimates in Runbo Li’s article and Slava Chan’s preprint. The threshold for $N$ is ineffective. [Li’s journal article](https://imar.ro/journals/Mathematical_Reports/Pdfs/2026/1_2/3.pdf) · [Chan’s preprint](https://aixiv.science/pdf/aixiv.261111.000001v1.0.pdf)

$$
N=p+rq,\qquad p,q\text{ prime},\quad r=1\text{ or prime},\qquad r^{6250}\le q^{4613}.
$$

Here $4613/6250=0.73808$. For $D_b(N)$, the count of distinct qualifying prime summands, and the normalization $H_N$ on page 1, the printed bounds give

$$
\liminf_{\substack{N\to\infty\\2\mid N}}\frac{D_{0.73808}(N)}{H_N}
\ \ge\ \frac{10\,554\,391\,267}{2\,250\,000\,000\,000\,000}\ >\ 0.00000469.
$$

Pages 3–4 check the three-factor grouping needed to apply Chan’s distribution estimate to the signed sieve coefficients. Page 5 derives a lower bound of 0.97581960 for Li’s two-mark term and shows every signed contribution to the final margin. Using the printed bounds individually rounds the signed coefficient down to 91.65193309.

[Read the paper (PDF)](1-plus-1.73808/Goldbach_1_plus_1_73808.pdf) · [LaTeX source](1-plus-1.73808/Goldbach_1_plus_1_73808.tex) · [Python certificate](1-plus-1.73808/verify_goldbach_173808.py) · [Lean source](1-plus-1.73808/Goldbach173808.lean)

## Reproduce the verification

Run these commands from the repository root with Python 3.10 or newer and Lean 4.36.0. The programs use their respective standard libraries. The external table is pinned to the authors’ commit.

```sh
git clone https://github.com/UyNewNas/chen-imbalanced-semiprimes.git chan-source
git -C chan-source checkout --detach 3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e
table=chan-source/verification/data/expanded-w2-midpoint-table248-v1.json
python3 1-plus-1.7395/verify_goldbach_target.py
python3 1-plus-1.738173/verify_goldbach_173.py --table "$table"
python3 1-plus-1.73808/verify_goldbach_173808.py --table "$table"
mkdir -p .lean-check
lean -o .lean-check/Goldbach174695.olean Goldbach174695.lean
lean 1-plus-1.7395/GoldbachPairedWeight.lean
LEAN_PATH=.lean-check lean 1-plus-1.73808/Goldbach173808.lean
```

The last Python command prints the exact fraction above. The Lean checks cover the pointwise weight, grouping induction, medium-size inequalities, numerical margin and the representation from eventual bounds on the two counts. The paper supplies the analytic passage to those bounds using the cited results.

The upstream numerical replay can also be run with Python 3.11 or newer. It checks the input manifest, the finite recurrence against the depth-248 table, and the product constant. Its output reports which calculations it replays. [Upstream verification package](https://github.com/UyNewNas/chen-imbalanced-semiprimes/tree/3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e/verification)

```sh
python3 chan-source/verification/run_verification.py
```

## Earlier result at 1 + 1.738173

**Xingjian Su and ChatGPT** · 26 November 2026

Using the sieve estimates in Runbo Li’s article and Slava Chan’s preprint, together with Chan’s depth-248 numerical table, we obtain the following representation for every sufficiently large even integer $N$. [Li’s article](https://doi.org/10.59277/mrar.2026.28.78.1.2.39) · [Chan’s preprint](https://aixiv.science/pdf/aixiv.261111.000001v1.0.pdf) · [Pinned table](https://github.com/UyNewNas/chen-imbalanced-semiprimes/blob/3ffa2d159c9974e2ca6d5f930c0f2c16baa0135e/verification/data/expanded-w2-midpoint-table248-v1.json)

$$
N=p+rq, \qquad p,q\text{ prime}, \qquad r=1\text{ or prime}, \qquad r^{1000000}\le q^{738173}.
$$

The last inequality is equivalent to $r\le q^{0.738173}$. Let $D_b(N)$ count admissible prime summands and let $H_N$ be the normalization on page 1 of the paper. The published endpoints give

$$
\liminf_{\substack{N\to\infty\\2\mid N}}\frac{D_{0.738173}(N)}{H_N}
\ \ge\ \frac{7145641267}{2250000000000000}\ >\ 0.00000317.
$$

The threshold for $N$ is unevaluated. The stronger exponent $0.73$ remains open in this argument. Page 4 gives a sufficient estimate on primes in arithmetic progressions for that exponent.

[Read the paper (PDF)](1-plus-1.738173/Goldbach_1_plus_1_738173.pdf) · [LaTeX source](1-plus-1.738173/Goldbach_1_plus_1_738173.tex) · [Python verifier](1-plus-1.738173/verify_goldbach_173.py) · [Lean source](1-plus-1.738173/Goldbach173.lean)

### Reproduce the 1 + 1.738173 checks

Run the following commands from the repository root using Python 3.10 or later and Lean 4.36.0. Both programs use their standard libraries.

```sh
python3 1-plus-1.7395/verify_goldbach_target.py
python3 1-plus-1.738173/verify_goldbach_173.py
lean 1-plus-1.738173/Goldbach173.lean
```

The first command reproduces the inherited signed bound and the mass for ranks four and higher. The second encloses the new integrals and prints the exact margin. To check all 400 embedded table entries against their source, download the pinned JSON above and pass its local path to the second command with `--table`. Lean checks the rational implications and the inequalities used to select marked prime factors. The analytic sieve estimates enter as external inputs.

## Earlier result at 1 + 1.7395

**Xingjian Su and ChatGPT** · 26 November 2026

Taking the sieve estimates of Runbo Li and Slava Chan as inputs, every sufficiently large even integer $N$ has a representation

$$
N=p+rq, \qquad p,q\text{ prime}, \qquad r=1\text{ or prime}, \qquad r^{2000}\le q^{1479}.
$$

The last inequality is exactly $r\le q^{0.7395}$. In the normalization $H_N$ defined in the note, the lower coefficient for all Chen representations is at least $2.04060891$. The upper coefficient for representations excluded by the factor restriction is at most $2.04056368$. The resulting positive margin exceeds $0.00004523$. The threshold for $N$ is unevaluated. The argument uses Section 4 of Li's published paper and the moving-residue and positive-product estimates in Chan's preprint. [Li's article](https://doi.org/10.59277/mrar.2026.28.78.1.2.39) · [Chan's preprint](https://aixiv.science/pdf/aixiv.261111.000001v1.0.pdf)

[Read the proof (PDF)](1-plus-1.7395/Goldbach_1_plus_1_7395.pdf) · [LaTeX source](1-plus-1.7395/Goldbach_1_plus_1_7395.tex) · [Python verifier](1-plus-1.7395/verify_goldbach_target.py) · [Lean source](1-plus-1.7395/GoldbachPairedWeight.lean)

### Reproduce the 1 + 1.7395 checks

Run from the repository root with Python 3.10 or later and Lean 4.36.0. Both use their standard libraries.

```sh
python3 1-plus-1.7395/verify_goldbach_target.py
lean 1-plus-1.7395/GoldbachPairedWeight.lean
```

Python encloses the integrals with outward rounding. Lean checks the pointwise counting inequality and the rational subtraction. The analytic sieve estimates are external inputs. The stricter $1+1.7353$ remains open in this argument. Page 4 gives a sufficient upper bound for one specified family of triple products.

## Earlier result at 1 + 1.74184

**Xingjian Su and ChatGPT** · 26 November 2026

Taking the sieve estimates of Runbo Li and Slava Chan as inputs, every sufficiently large even integer $N$ has a representation

$$
N=p+rq,\qquad p,q\text{ prime},\qquad r=1\text{ or prime},\qquad r^{12500}\le q^{9273}.
$$

The last inequality is equivalent to $r\le q^{0.74184}$. The argument uses the individual bounds in Section 4 of Li’s published paper and Proposition 4.1 of Chan’s preprint. The normalized count of admissible prime summands has limit inferior at least $0.00007734$ as $N$ ranges through even integers. The threshold for $N$ has not been evaluated. [Li’s paper](https://doi.org/10.59277/mrar.2026.28.78.1.2.39) · [Chan’s preprint](https://aixiv.science/pdf/aixiv.261111.000001v1.0.pdf)

[Read the proof (PDF)](1-plus-1.74184/Goldbach_1_plus_1_74184.pdf) · [LaTeX source](1-plus-1.74184/Goldbach_1_plus_1_74184.tex) · [Python verifier](1-plus-1.74184/verify_goldbach_moments.py) · [Lean source](1-plus-1.74184/GoldbachMomentWeights.lean)

### Reproduce the 1 + 1.74184 checks

Run these commands from the repository root with Python 3.10 or later and Lean 4.36.0. Both programs use their respective standard libraries.

```sh
python3 1-plus-1.74184/verify_goldbach_moments.py
lean 1-plus-1.74184/GoldbachMomentWeights.lean
```

The Python program bounds the integrals with rational arithmetic. Its seven-weight calculation gives a lower coefficient of $2.01927863$ for all Chen representations and an upper coefficient of $2.01920129$ for those excluded by the factor restriction. Lean checks the pointwise counting inequalities and the final rational subtraction. The analytic sieve estimates enter through the written proof.

The $1+1.7$ question remains open in this project. Page 4 identifies a sufficient bound on nine weighted triple products. The separate $1+1.7353$ calculation on page 5 requires an additional four-prime estimate.

## Earlier result at 1 + 1.74495

Assuming the sieve estimates below, every sufficiently large even integer $N$ has a representation

$$
N=p+rq, \qquad r\le q^{0.74495},
$$

where $p$ and $q$ are prime and $r$ is either 1 or prime. The factor restriction can also be written exactly as $r^{20000}\le q^{14899}$.

The note uses Lemma 3.1 and the individual estimates in Section 4 of Runbo Li’s published paper, together with Proposition 4.1 of Slava Chan’s November 2026 preprint. Re-estimating three sums in Li’s sieve gives a positive lower coefficient of at least $0.00018654$ for the number of admissible prime summands, in the normalization defined in the note. At the stricter exponent $0.7$, this argument leaves the existence of a representation open. [Li’s paper](https://doi.org/10.59277/mrar.2026.28.78.1.2.39) · [Chan’s preprint](https://aixiv.science/pdf/aixiv.261111.000001v1.0.pdf)

- [Read the 1 + 1.74495 research note (PDF)](1-plus-1.74495/Goldbach_1_7_Fixed_Target_Estimate.pdf)
- [Inspect the numerical verifier (Python)](1-plus-1.74495/verify_goldbach170_fixed.py)

### Verify the 1 + 1.74495 numerical bounds

Run this command from the repository root with Python 3. The script uses only the standard library and checks the numerical inequalities with integer and rational arithmetic. It takes the cited analytic estimates as inputs.

```sh
python3 1-plus-1.74495/verify_goldbach170_fixed.py
```

## Earlier result at 1 + 1.74695

**Xingjian Su and ChatGPT** · 26 November 2026

Every sufficiently large even integer admits a representation $N=p+rq$ with $p,q$ prime, $r$ either 1 or prime, and $r^{20000}\leq q^{14939}$, **assuming the two sieve estimates below**. The exponent is $14939/20000=0.74695$.

This research note combines Runbo Li’s published lower bound for all Chen representations with Slava Chan’s preprint upper bound for the excluded semiprimes. The difference in their normalized coefficients exceeds $0.000015$. The PDF derives this margin and explains how the two estimates imply the integer inequalities used in Lean.

- [Read the mathematical explanation (PDF)](Goldbach_1_plus_1.74695.pdf)
- [Read the Lean source](Goldbach174695.lean)

### Reproduce the earlier Lean check

With Lean 4.36.0 installed, run the following from the repository root. The included `lean-toolchain` selects this version when using elan.

```sh
lean Goldbach174695.lean
```

The file imports only `Std`. The declaration `Goldbach174695.target_74695_of_sieve_bounds` proves the representation from explicit bounds on two counts. The declarations `log_substitution_checked` and `nearby_margin_checked` verify the rational arithmetic. The source prints its axiom dependencies. The logarithm enclosure is proved in the PDF, and the two analytic estimates enter as hypotheses in the formal theorem.

### Analytic inputs for the earlier result

1. Runbo Li, “On Chen’s theorem, Goldbach’s conjecture and almost prime twins II,” *Mathematical Reports* 28(78), 39–61 (2026), Theorem 1.1. [Published article (PDF)](https://imar.ro/journals/Mathematical_Reports/Pdfs/2026/1_2/3.pdf)
2. Slava Chan, “Theorem (1+1.75) on the Goldbach Conjecture,” preprint, 6 November 2026, equations (1), (5), (54) and (55). [Preprint (PDF)](https://aixiv.online/pdf/2611.00586)
