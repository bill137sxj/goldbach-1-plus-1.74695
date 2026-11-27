import Goldbach174695

/-!
Factor-restricted Goldbach with exponent 4613/6250.
Xingjian Su and ChatGPT, 26 November 2026.

The written argument uses the analytic estimates of Li and Chan. This file
checks the factor grouping, constants and passage from count bounds to the
integer representation. Imports the project's definitions of primes and counts.
-/

namespace Goldbach173808

open Goldbach174695

/-- The residual exponent budget before each insertion must cover twice the slot. -/
def Squares : Int → List Int → Prop
  | _, [] => True
  | cap, t :: more => 0 ≤ t ∧ 2*t ≤ cap ∧ Squares (cap-t) more

/-- Assignment of whole slots to two named capacities, paying for each once. -/
inductive Fits : Int → Int → List Int → Prop where
  | nil (a b : Int) : Fits a b []
  | left {a b t : Int} {more : List Int} :
      0 ≤ t → t ≤ a → Fits (a-t) b more → Fits a b (t :: more)
  | right {a b t : Int} {more : List Int} :
      0 ≤ t → t ≤ b → Fits a (b-t) more → Fits a b (t :: more)

theorem packWholeSlots (xs : List Int) (a b : Int) (ha : 0 ≤ a) (hb : 0 ≤ b)
    (cover : Squares (a+b) xs) : Fits a b xs := by
  induction xs generalizing a b with
  | nil => exact .nil a b
  | cons t more ih =>
    obtain ⟨ht, hcap, htail⟩ := cover
    by_cases h : t ≤ a
    · apply Fits.left ht h
      apply ih (a-t) b (by omega) hb
      simpa only [show a-t+b = a+b-t by omega] using htail
    · have h' : t ≤ b := by omega
      apply Fits.right ht h'
      apply ih a (b-t) ha (by omega)
      simpa only [show a+(b-t) = a+b-t by omega] using htail

/-- Medium exponents, after clearing one common positive denominator d.
    z is the reserve between the medium length and the first capacity. -/
theorem mediumBounds (d y z l b g₁ g₂ g₃ : Int) (hz : 0 < z)
    (h₁ : g₁ ≤ y-z) (h₂ : g₂ ≤ b) (h₃ : g₃ ≤ l-(y-z)-b)
    (c₁ : 2*l-b+2*z < d) (c₂ : 7*d+32*(2*l+3*b+z) < 64*d)
    (c₃ : 78*l+68*b+46*z < 64*d) :
    g₁ < y ∧ 2*y+g₂+2*g₃ < d ∧
    7*d+32*(y+g₁+5*g₂+2*g₃) < 64*d ∧
    46*y+32*g₁+146*g₂+78*g₃ < 64*d := by omega

theorem emptyThirdCap (y z l : Int) :
    2*l-(l-(y-z))+2*z = l+y+z := by omega

theorem rootReserves :
    (17/8 : Rat)*(24/100)+(39/16)*(153/256) < 2 ∧
    (17/8 : Rat)*(57/224)+(39/16)*(33/64) < 2 ∧
    ((153/256 : Rat)+57/224)/2 = 1527/3584 ∧
    (1527/3584 : Rat) < 1/2 := by decide +kernel

/-- The five-slot example, at every medium exponent between .250 and .260. -/
theorem fiveSlotExample (s y : Int) (hs : 0 < s) (hy : 250*s ≤ y)
    (hy' : y ≤ 260*s) :
    231*s < y ∧ 2*y+181*s+2*(99*s) < 1000*s ∧
    7*(1000*s)+32*(y+231*s+5*(181*s)+2*(99*s)) < 64*(1000*s) ∧
    46*y+32*(231*s)+146*(181*s)+78*(99*s) < 64*(1000*s) := by omega

def chenFloor : Rat := (9165193309/100000000-(8452171/1250000)*(808782823/100000000))/18
def badCeiling : Rat := 205356016/100000000

theorem numericalMargin :
    chenFloor - badCeiling = 10554391267/2250000000000000 ∧
    chenFloor - badCeiling > 469/100000000 ∧
    chenFloor > 20535640/10000000 ∧ badCeiling < 20535610/10000000 := by
  decide +kernel

private theorem countsMonotone {P Q : Nat → Prop} (bound : Nat)
    (incl : ∀ m, m < bound → P m → Q m) :
    countBelow P bound ≤ countBelow Q bound := by
  classical
  induction bound with
  | zero => exact Nat.le_refl _
  | succ k ih =>
    have prev := ih (fun m hm => incl m (Nat.lt_trans hm (Nat.lt_succ_self k)))
    by_cases hp : P k
    · have hq := incl k (Nat.lt_succ_self k) hp
      simp only [countBelow, ite_eq_left hp, ite_eq_left hq]
      omega
    · by_cases hq : Q k <;> simp [countBelow, hp, hq] <;> omega

private theorem oneLePow (m k : Nat) (hm : 0 < m) : 1 ≤ m ^ k := Nat.pow_pos hm

/-- The article derives these eventual bounds with scale = floor(H_n).
    Both predicates in the hypotheses are about actual integer factorizations. -/
theorem eventualRepresentation (n₀ : Nat) (scale : Nat → Nat)
    (estimates : ∀ n, n₀ ≤ n → n % 2 = 0 →
      0 < scale n ∧
      20535640 * scale n ≤ 10000000 * countBelow (ChenAt n) n ∧
      10000000 * countBelow (BadAtExponent n 4613 6250) n ≤ 20535610 * scale n) :
    ∀ n, n₀ ≤ n → n % 2 = 0 → RepresentsWith n 4613 6250 := by
  intro n hn hEven
  obtain ⟨hpos, hall, hbad⟩ := estimates n hn hEven
  apply Classical.byContradiction
  intro hnone
  have subset : ∀ m, m < n → ChenAt n m → BadAtExponent n 4613 6250 m := by
    intro m hm hc
    obtain ⟨hp, hprime | ⟨r, q, hr, hq, horder, hprod⟩⟩ := hc
    · have hmpos : 0 < m := Nat.lt_of_lt_of_le (by decide : 0 < 2) hprime.1
      have hpow := oneLePow m 4613 hmpos
      exact False.elim (hnone ⟨n-m, 1, m, hp, hprime, Or.inl rfl,
        by simpa using (show n = n-m+m by omega), by simpa using hpow⟩)
    · by_cases hsize : r^6250 ≤ q^4613
      · exact False.elim (hnone ⟨n-m, r, q, hp, hq, Or.inr hr, by omega, hsize⟩)
      · exact ⟨hp, r, q, hr, hq, horder, hprod, by omega⟩
  have hcount := countsMonotone n subset
  omega

#print axioms packWholeSlots
#print axioms mediumBounds
#print axioms emptyThirdCap
#print axioms rootReserves
#print axioms fiveSlotExample
#print axioms numericalMargin
#print axioms eventualRepresentation

end Goldbach173808
