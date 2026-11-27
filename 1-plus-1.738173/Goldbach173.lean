import Std

/-!
# The factor-restricted Goldbach bound at 1 + 1.738173
Xingjian Su and ChatGPT. Tested with Lean 4.36.0.

The integral enclosures, the sieve estimates, and the passage from asymptotic
counts to these rational endpoints are inputs. The scaled-integer lemmas
describe the two cases of the selected-slot conditions in Chan's appendix C.
-/

namespace Goldbach173

def K : Rat := 8452171 / 1250000
def excessMass : Rat := 808782823 / 100000000
def signedLower : Rat := 9163657072 / 100000000
def beforeTail : Rat := 10708657035 / 100000000
def badTarget : Rat := 212799123 / 100000000
def chenLower : Rat := (signedLower - K * excessMass) / 18
def targetMargin (tail : Rat) : Rat :=
  (beforeTail - 6 * tail - K * excessMass) / 18 - badTarget

/-- Excluded coefficient for b = 738173 / 1000000, rounded upward. -/
theorem publishedMarginExact :
    chenLower - 205270821 / 100000000 = 7145641267 / 2250000000000000 := by
  decide +kernel

theorem intermediateMargin :
    chenLower - 205270821 / 100000000 > 317 / 100000000 := by decide +kernel

theorem targetSignedEstimate :
    (-7527985 / 100000000 : Rat) < chenLower - badTarget ∧ chenLower - badTarget < 0 := by
  decide +kernel

theorem singleCountThreshold :
    (beforeTail - K * excessMass - 18 * badTarget) / 6 >
      234916040 / 100000000 := by decide +kernel

/-- The generic upper sieve at total level 0.527 gives this numerical endpoint
    if the restricted arithmetic progression estimate in the note holds. -/
theorem distributionMargin :
    targetMargin (234514358 / 100000000) > 13389 / 10000000 := by decide +kernel

/-- A common denominator d clears the rational exponents in the two lemmas. -/
theorem largestSelected (d t s v : Int) (hin : t ≤ s) (hfull : 2*t ≤ v)
    (hcap : 96*s + 64*v ≤ 57*d) : 224*t ≤ 57*d := by omega

theorem largestUnselected (d t s v : Int) (hfloor : 2*v-d ≤ s)
    (hsquare : s+2*t ≤ v) (habove : d < 2*v) : 4*t < d := by omega

/-- On a common exponent scale, selecting the smaller mark gives both full squares. -/
theorem smallerMarkSquares (t u v : Int) (hu : 0 ≤ u) (horder : u ≤ t)
    (hselected : u + 2*t < v) : 2*t < v ∧ t + 2*u < v := by omega

/-- If the residual level is positive, this inequality gives residual ratio at least two. -/
theorem residualRatioFloor (d x t u v : Int) (hlevel : 2*v ≤ d+x)
    (hselected : x ≤ t+u) : 2*(v-t-u) ≤ d-t-u := by omega

#print axioms publishedMarginExact
#print axioms intermediateMargin
#print axioms targetSignedEstimate
#print axioms singleCountThreshold
#print axioms distributionMargin
#print axioms largestSelected
#print axioms largestUnselected
#print axioms smallerMarkSquares
#print axioms residualRatioFloor

end Goldbach173
