# Factor-restricted Goldbach at 1 + 1.74695

**Xingjian Su and ChatGPT** · 26 November 2026

Every sufficiently large even integer admits a representation $N=p+rq$ with $p,q$ prime, $r$ either 1 or prime, and $r^{20000}\leq q^{14939}$, **assuming the two sieve estimates below**. The exponent is $14939/20000=0.74695$.

This research note combines Runbo Li’s published lower bound for all Chen representations with Slava Chan’s preprint upper bound for the excluded semiprimes. The difference in their normalized coefficients exceeds $0.000015$. The PDF derives this margin and explains how the two estimates imply the integer inequalities used in Lean.

- [Read the mathematical explanation (PDF)](Goldbach_1_plus_1.74695.pdf)
- [Read the Lean source](Goldbach174695.lean)

## Reproduce the formal check

With Lean 4.36.0 installed, run the following from the repository root. The included `lean-toolchain` selects this version when using elan.

```sh
lean Goldbach174695.lean
```

The file imports only `Std`. The declaration `Goldbach174695.target_74695_of_sieve_bounds` proves the representation from explicit bounds on two counts. The declarations `log_substitution_checked` and `nearby_margin_checked` verify the rational arithmetic. The source prints its axiom dependencies. The logarithm enclosure is proved in the PDF, and the two analytic estimates enter as hypotheses in the formal theorem.

## Analytic inputs

1. Runbo Li, “On Chen’s theorem, Goldbach’s conjecture and almost prime twins II,” *Mathematical Reports* 28(78), 39–61 (2026), Theorem 1.1. [Published article (PDF)](https://imar.ro/journals/Mathematical_Reports/Pdfs/2026/1_2/3.pdf)
2. Slava Chan, “Theorem (1+1.75) on the Goldbach Conjecture,” preprint, 6 November 2026, equations (1), (5), (54) and (55). [Preprint (PDF)](https://aixiv.online/pdf/2611.00586)
