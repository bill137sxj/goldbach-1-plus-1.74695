import Std

/-!
# Factor-restricted Goldbach at 1 + 1.74695

Authors: Xingjian Su and ChatGPT
Date: 2026-11-26

This file formalizes a corollary of two external sieve estimates. Runbo Li's
Theorem 1.1 bounds the total Chen count from below. Equation (54) of Slava
Chan's 2026 preprint bounds the excluded count from above. The arguments
establishing those estimates are external inputs to the main Lean theorem.

See the accompanying PDF for the two source statements, the real-logarithm
bound, and the derivation of the rounded hypotheses with scale floor(H_n).
Run with Lean 4.36.0, using only the standard library.
-/

namespace Goldbach174695

/-- The elementary factorization definition of a prime natural number. -/
def Prime (n : Nat) : Prop :=
  2 ≤ n ∧ ∀ a b : Nat, n = a * b → a = 1 ∨ b = 1

/-- A direct comparison with the usual definition in terms of divisors. -/
theorem prime_iff_divisors (n : Nat) :
    Prime n ↔ 2 ≤ n ∧ ∀ d : Nat, d ∣ n → d = 1 ∨ d = n := by
  constructor
  · rintro ⟨h, hfac⟩
    refine ⟨h, ?_⟩
    rintro d ⟨e, he⟩
    rcases hfac d e he with hd | rfl
    · exact Or.inl hd
    · exact Or.inr (by simpa using he.symm)
  · rintro ⟨h, hd⟩
    refine ⟨h, ?_⟩
    intro a b hab
    rcases hd a ⟨b, hab⟩ with ha | ha
    · exact Or.inl ha
    · right
      have hpos : 0 < a := by omega
      apply Nat.eq_of_mul_eq_mul_left hpos
      simpa using hab.symm.trans ha.symm

def Semiprime (m : Nat) : Prop :=
  ∃ r q : Nat, Prime r ∧ Prime q ∧ r ≤ q ∧ m = r * q

def ChenAt (n m : Nat) : Prop := Prime (n - m) ∧ (Prime m ∨ Semiprime m)

/-- Cardinality of the natural numbers m < bound satisfying a predicate P. -/
noncomputable def countBelow (P : Nat → Prop) : Nat → Nat
  | 0 => 0
  | k + 1 => countBelow P k + @ite Nat (P k) (Classical.propDecidable _) 1 0

/-- The target with rational exponent num/den encoded by natural powers. -/

def RepresentsWith (n num den : Nat) : Prop :=
  ∃ p r q : Nat, Prime p ∧ Prime q ∧ (r = 1 ∨ Prime r) ∧
    n = p + r * q ∧ r ^ den ≤ q ^ num

/-- A Chen remainder whose ordered prime factors fail the desired size bound. -/

def BadAtExponent (n num den m : Nat) : Prop :=
  Prime (n - m) ∧ ∃ r q, Prime r ∧ Prime q ∧ r ≤ q ∧ m = r * q ∧ q ^ num < r ^ den

private theorem countBelow_mono {P Q : Nat → Prop} (limit : Nat)
    (incl : ∀ m, m < limit → P m → Q m) : countBelow P limit ≤ countBelow Q limit := by
  classical
  induction limit with
  | zero => exact Nat.le_refl _
  | succ k ih =>
    have hprev := ih (fun m hm => incl m (Nat.lt_trans hm (Nat.lt_succ_self k)))
    by_cases hp : P k
    · have hq := incl k (Nat.lt_succ_self k) hp
      simp only [countBelow, ite_eq_left hp, ite_eq_left hq]
      omega
    · by_cases hq : Q k <;> simp [countBelow, hp, hq] <;> omega

private theorem bad_all_if_no_representation {n num den m : Nat}
    (hf : ¬ RepresentsWith n num den) (hm : m < n) (hc : ChenAt n m) :
    BadAtExponent n num den m := by
  obtain ⟨hp, hprime | ⟨r, q, hr, hq, hle, he⟩⟩ := hc
  · have hpos : 0 < m := Nat.lt_of_lt_of_le (by decide : 0 < 2) hprime.1
    have hpow : 1 ≤ m ^ num := Nat.pow_pos hpos
    exact False.elim (hf ⟨n - m, 1, m, hp, hprime, Or.inl rfl, by simpa using (show n = n - m + m by omega),
      by simpa using hpow⟩)
  · by_cases good : r ^ den ≤ q ^ num
    · exact False.elim (hf ⟨n - m, r, q, hp, hq, Or.inr hr, by omega, good⟩)
    · exact ⟨hp, r, q, hr, hq, hle, he, by omega⟩

private def logFour (z : Rat) : Rat :=
  2 * (z + z ^ 3 / 3 + z ^ 5 / 5 + z ^ 7 / 7)

/-- Writing b = 14939/20000, this is the exact substitution z = (1-b)/(1+b). -/
theorem log_substitution_checked :
    (1 - (14939 / 20000 : Rat)) / (1 + 14939 / 20000) = 5061 / 34939 := by
  decide +kernel

/-- Four terms with a geometric upper bound on the remaining log series. -/
def rationalUpper74695 : Rat :=
  let z : Rat := 5061 / 34939
  (8452171 / 1250000) * (logFour z + 2 * z ^ 9 / (9 * (1 - z ^ 2)))

theorem nearby_margin_checked : rationalUpper74695 < (1972785 : Rat) / 1000000 := by
  decide +kernel

/-- At b = 0.74695, Li's lower estimate and Chan's equation (54), rounded
    with slack, suffice on their own for every sufficiently large even integer. -/
theorem target_74695_of_sieve_bounds (n₀ : Nat) (scale : Nat → Nat)
    (estimates : ∀ n, n₀ ≤ n → n % 2 = 0 →
      0 < scale n ∧ 1972790 * scale n ≤ 1000000 * countBelow (ChenAt n) n ∧
      1000000 * countBelow (BadAtExponent n 14939 20000) n ≤ 1972786 * scale n) :
    ∃ start : Nat, ∀ n, start ≤ n → n % 2 = 0 → RepresentsWith n 14939 20000 := by
  refine ⟨n₀, ?_⟩
  intro n hn heven
  obtain ⟨hpos, hc, hu⟩ := estimates n hn heven
  apply Classical.byContradiction
  intro hfail
  have hle : countBelow (ChenAt n) n ≤ countBelow (BadAtExponent n 14939 20000) n :=
    countBelow_mono n (fun _ hm hc' => bad_all_if_no_representation hfail hm hc')
  omega

#print axioms log_substitution_checked
#print axioms nearby_margin_checked
#print axioms target_74695_of_sieve_bounds

end Goldbach174695
