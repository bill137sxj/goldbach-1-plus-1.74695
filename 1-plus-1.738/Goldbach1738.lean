import Goldbach174695

/-!
Finite deductions for the 13-triple correction. The paper supplies the analytic
majorants, the logarithm remainder proof, and the passage to eventual counts.
-/
namespace Goldbach1738Corrected

open Goldbach174695

def chenFloor : Rat :=
  (9165193309/100000000 - 3654052649/10000000000 -
    (8452171/1250000)*(808782823/100000000 - 588318682/10000000000))/18

def logUpper (b : Rat) : Rat :=
  let z := (1-b)/(1+b)
  let s := (List.range 8).foldl (fun total j =>
    total + 2*z^(2*j+1)/((2*j+1 : Nat) : Rat)) (0 : Rat)
  s + 2*z^17/(17*(1-z^2))

theorem rationalMargins :
    (8452171/1250000 : Rat)*logUpper (369/500) < 20542930914/10000000000 ∧
    (8452171/1250000 : Rat)*logUpper (73789/100000) < 20553010135/10000000000 ∧
    chenFloor - 20542930914/10000000000 > 107177/100000000 ∧
    chenFloor - 20553010135/10000000000 > 6385/100000000 ∧
    chenFloor > 205535/100000 ∧ (20553010135/10000000000 : Rat) < 205531/100000 := by
  decide +kernel

def admissible (sizes : Nat × Nat × Nat) : Bool :=
  let (t,u,v) := sizes
  3*t < 5975 && t+3*u < 5975 && t+u+3*v < 5975 && t+u+v ≤ 3640

/-- Upper endpoints in decreasing order in units of 1/10000. -/
theorem allThirteen :
    [(1000,1000,1000), (1120,1000,1000), (1230,1000,1000), (1400,1000,1000),
     (1120,1120,1000), (1230,1120,1000), (1400,1120,1000), (1230,1230,1000),
     (1400,1230,1000), (1120,1120,1120), (1230,1120,1120), (1400,1120,1120),
     (1230,1230,1120)].all admissible = true ∧
    (5975/10000 : Rat)+5/100000 < 5976/10000 ∧ (5976/10000 : Rat)<153/256 ∧
    (2:Rat) < 3*(5975/10000-364/1000)/(4*(100/1149)) ∧
    (3:Rat)*(5975/10000-3*(100/1149))/(4*(100/1149)) < 3 := by
  decide +kernel

private theorem count_mono {P Q : Nat → Prop} (n : Nat)
    (h : ∀ m, m < n → P m → Q m) : countBelow P n ≤ countBelow Q n := by
  classical
  induction n with
  | zero => exact Nat.le_refl _
  | succ k ih =>
    have prev := ih (fun m hm => h m (Nat.lt_trans hm (Nat.lt_succ_self k)))
    by_cases hp : P k
    · have hq := h k (Nat.lt_succ_self k) hp
      simp only [countBelow, ite_eq_left hp, ite_eq_left hq]
      omega
    · by_cases hq : Q k <;> simp [countBelow, hp, hq] <;> omega

theorem represents_of_count (n num den : Nat)
    (h : countBelow (BadAtExponent n num den) n < countBelow (ChenAt n) n) :
    RepresentsWith n num den := by
  apply Classical.byContradiction
  intro no
  have cover : ∀ m, m < n → ChenAt n m → BadAtExponent n num den m := by
    intro m hm hc
    obtain ⟨hp, hprime | ⟨r, q, hr, hq, order, eqprod⟩⟩ := hc
    · have hmpos : 0 < m := Nat.lt_of_lt_of_le (by decide : 0 < 2) hprime.1
      have power : 1 ≤ m^num := Nat.pow_pos hmpos
      exact False.elim (no ⟨n-m,1,m,hp,hprime,Or.inl rfl,
        by simpa using (show n=n-m+m by omega), by simpa using power⟩)
    · by_cases good : r^den ≤ q^num
      · exact False.elim (no ⟨n-m,r,q,hp,hq,Or.inr hr,by omega,good⟩)
      · exact ⟨hp,r,q,hr,hq,order,eqprod,by omega⟩
  exact (Nat.not_lt_of_ge (count_mono n cover)) h

theorem eventualRepresentation (start : Nat) (scale : Nat → Nat)
    (estimates : ∀ n, start ≤ n → n % 2 = 0 → 0 < scale n ∧
      205535*scale n ≤ 100000*countBelow (ChenAt n) n ∧
      100000*countBelow (BadAtExponent n 73789 100000) n ≤ 205531*scale n) :
    ∀ n, start ≤ n → n % 2 = 0 → RepresentsWith n 73789 100000 := by
  intro n hn he
  obtain ⟨positive, h1, h2⟩ := estimates n hn he
  apply represents_of_count
  omega

#print axioms rationalMargins
#print axioms allThirteen
#print axioms eventualRepresentation

end Goldbach1738Corrected
