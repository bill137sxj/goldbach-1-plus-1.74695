import Std

/-!
# Checks for the factor-restricted Goldbach estimate

Xingjian Su and ChatGPT, 26 November 2026. Lean 4.36.0 with Std.
The four arguments of each weight are the prime-factor counts in the
four marked intervals. The fifth interval is unmarked. This file proves
the pointwise counting inequalities and the final arithmetic with the
stated endpoints. The analytic estimates and the integral bounds are inputs.
-/

namespace GoldbachMomentWeights

def pairs (n : Nat) : Nat := n * (n - 1) / 2

def seven (i j k m : Nat) : Int :=
  6 + (if i = 0 then 1 else 0) - 4 * (Int.ofNat i + j) - 3 * k - 2 * m
    + Int.ofNat (i * (i - 1) + 2 * i * j + i * k)

def four (i j k m : Nat) : Int :=
  3 + (if i = 0 then 1 else 0) - 2 * (Int.ofNat i + j + k) - m
    + Int.ofNat (pairs i + i * (j + k)) - Int.ofNat ((i - 2) * (j + k))

private theorem small_table :
    ∀ i j k m : Fin 3, i.val + j.val + k.val + m.val ≤ 2 →
      seven i.val j.val k.val m.val ≤ 7 ∧ four i.val j.val k.val m.val ≤ 4 := by
  decide +kernel

/-- Counts in the unmarked band contribute to total rank, too. -/
theorem small_rank (i j k m unmarked : Nat) (h : i + j + k + m + unmarked ≤ 2) :
    seven i j k m ≤ 7 ∧ four i j k m ≤ 4 := by
  exact small_table ⟨i, by omega⟩ ⟨j, by omega⟩ ⟨k, by omega⟩ ⟨m, by omega⟩
    (by dsimp; omega)

/-- Subtracting positive excess on the higher ranks gives equation (2)
pointwise on the rough, squarefree support. -/
theorem seven_with_excess (i j k m unmarked : Nat) :
    let rank := i + j + k + m + unmarked
    let w := seven i j k m
    w - (if 3 ≤ rank then max w 0 else 0) ≤ (if rank ≤ 2 then 7 else 0) := by
  dsimp only
  by_cases low : i + j + k + m + unmarked ≤ 2
  · have high : ¬ 3 ≤ i + j + k + m + unmarked := by omega
    simpa [low, high] using (small_rank i j k m unmarked low).1
  · have high : 3 ≤ i + j + k + m + unmarked := by omega
    simp only [high, low, ite_true, ite_false]
    have := Int.le_max_left (seven i j k m) 0
    omega

/-- Twice the pointwise bound used to sieve the shorter marked interval.
The natural subtraction counts the band primes after the two least ones. -/
theorem band_indicator (n : Nat) :
    (if n = 0 then (2 : Int) else 0) ≤ 2 - (n : Int) + Int.ofNat (n - 2) := by
  cases n with
  | zero => decide
  | succ n =>
    cases n with
    | zero => decide
    | succ n =>
      change (0 : Int) ≤ 2 - ((n : Int) + 1 + 1) + (n : Int)
      omega

/-- Use the product constant from Chan's preprint and the outward decimal endpoints.
All four constants here are rationals. -/
theorem positive_margin :
    ((3574677869 / 100000000 : Rat)
      - (8452171 / 1250000) * (319619485 / 100000000)) / 7
      - (201920129 / 100000000) > 7 / 100000 := by decide +kernel

/-- A bound of 18.03 for the weighted triple count suffices at b = 7/10. -/
theorem triple_criterion_margin :
    ((3574677869 / 100000000 : Rat) - 1803 / 100
      - (8452171 / 1250000) * (12274075 / 100000000)) / 7
      - (241174210 / 100000000) > 66 / 100000 := by decide +kernel

#print axioms triple_criterion_margin
#print axioms small_rank
#print axioms seven_with_excess
#print axioms band_indicator
#print axioms positive_margin

end GoldbachMomentWeights
