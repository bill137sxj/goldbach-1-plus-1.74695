import Std

/-!
# Paired weight for the factor-restricted Goldbach count

Xingjian Su and ChatGPT. Lean 4.36.0.
The six arguments count prime factors in the six marked bands, in order.
The last band is unmarked. The analytic inputs and integral enclosures
are external to this file.
-/

namespace GoldbachPairedWeight

def chooseTwo (n : Nat) : Nat := n * (n - 1) / 2

def weight (i j x y z m : Nat) : Int :=
  let k := x + y + z
  let early := i + j
  18 - 11 * (early : Int) - 6 * ((k + m : Nat) : Int) - (k : Int)
    + Int.ofNat (6 * chooseTwo i + 5 * i * j + i * k)
    - (i : Int) + Int.ofNat (4 * chooseTwo j) - 3 * (x : Int)
    + Int.ofNat (3 * early * x + 2 * chooseTwo x)
    - 2 * (y : Int) + Int.ofNat (2 * early * y)

private theorem smallTable :
    ∀ i j x y z m : Fin 3,
      i.val + j.val + x.val + y.val + z.val + m.val ≤ 2 →
      weight i.val j.val x.val y.val z.val m.val ≤ 18 := by
  decide +kernel

theorem lowRank (i j x y z m large : Nat)
    (h : i + j + x + y + z + m + large ≤ 2) : weight i j x y z m ≤ 18 := by
  exact smallTable ⟨i, by omega⟩ ⟨j, by omega⟩ ⟨x, by omega⟩
    ⟨y, by omega⟩ ⟨z, by omega⟩ ⟨m, by omega⟩ (by dsimp; omega)

theorem subtractExcess (i j x y z m large : Nat) :
    let rank := i + j + x + y + z + m + large
    let w := weight i j x y z m
    w - (if 3 ≤ rank then max w 0 else 0) ≤ (if rank ≤ 2 then 18 else 0) := by
  dsimp only
  by_cases low : i + j + x + y + z + m + large ≤ 2
  · have high : ¬ 3 ≤ i + j + x + y + z + m + large := by omega
    simpa [low, high] using lowRank i j x y z m large low
  · have high : 3 ≤ i + j + x + y + z + m + large := by omega
    simp only [high, low, ite_true, ite_false]
    have := Int.le_max_left (weight i j x y z m) 0
    omega

def productConstant : Rat := 8452171 / 1250000
def signedLower : Rat := 9142096050 / 100000000
def massUpper : Rat := 808815866 / 100000000

theorem intermediateMargin :
    (signedLower - productConstant * massUpper) / 18 - 204056368 / 100000000 >
      4 / 100000 := by decide +kernel

/-- Exact difference using the conservative decimal endpoints printed in the note. -/
theorem publishedMargin :
    (signedLower - productConstant * massUpper) / 18 - 204056368 / 100000000 =
      50887777457 / 1125000000000000 := by decide +kernel

theorem publishedMarginPositive :
    (50887777457 / 1125000000000000 : Rat) > 4523 / 100000000 := by decide +kernel

theorem markedTripleWeight : weight 1 0 0 0 0 0 = 6 := by decide +kernel

/-- A bound on the one selected triple family would give the requested exponent. -/
theorem oneFamilyCriterion :
    (signedLower - productConstant * (massUpper - 6 * (48125 / 100000))
       - 6 * (3138 / 1000)) / 18 - 207907652 / 100000000 > 2 / 10000 := by
  decide +kernel

#print axioms lowRank
#print axioms subtractExcess
#print axioms intermediateMargin
#print axioms publishedMargin
#print axioms publishedMarginPositive
#print axioms markedTripleWeight
#print axioms oneFamilyCriterion

end GoldbachPairedWeight
