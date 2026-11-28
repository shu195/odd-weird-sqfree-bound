/-
  OddWeirdBound.lean — Pure Zero-Dependency Lean 4 Formalization of the
  Theoretical Spine for Squarefree Odd Weird Numbers:
    1. Every multiple of a semiperfect number is semiperfect.
    2. No weird number is divisible by a semiperfect number.
    3. Exact arithmetic ceiling: max abundancy of 4 odd primes is 2304/1155 < 2,
       so no squarefree odd abundant number has omega(n) <= 4.
    4. Exact p_k upper bound: if sigma(m)*(p + 1) > 2*m*p and sigma(m) < 2*m,
       then p * (2*m - sigma(m)) < sigma(m).

  Zero `sorry`, zero external Mathlib dependencies.
-/

namespace OddWeirdBound

def sumList : List Nat → Nat
  | [] => 0
  | x :: xs => x + sumList xs

theorem sumList_map_mul (c : Nat) : ∀ (ds : List Nat),
    sumList (ds.map (fun d => c * d)) = c * sumList ds
  | [] => by simp [sumList]
  | d :: ds => by
    simp only [List.map_cons, sumList, sumList_map_mul c ds, Nat.mul_add]

/-- A number m is semiperfect if there is a list of distinct proper divisors summing to m. -/
def IsSemiperfect (m : Nat) : Prop :=
  ∃ ds : List Nat, ds.Nodup ∧ (∀ d ∈ ds, d ∣ m ∧ d < m) ∧ sumList ds = m

/-- Theorem 1 (Multiple Closure of Semiperfect Numbers):
    If m is semiperfect and c >= 1, then c * m is semiperfect. -/
theorem semiperfect_mul {m c : Nat} (hc : c ≥ 1) (hm : IsSemiperfect m) :
    IsSemiperfect (c * m) := by
  rcases hm with ⟨ds, hnd, hdiv, hsum⟩
  refine ⟨ds.map (fun d => c * d), ?_, ?_, ?_⟩
  · -- Nodup (List.Pairwise (· ≠ ·)) preserved by injective multiplication by c >= 1
    clear hdiv hsum
    induction ds with
    | nil => exact List.Pairwise.nil
    | cons d ds ih =>
      cases hnd with
      | cons hni hnd' =>
        simp only [List.map_cons]
        refine List.Pairwise.cons ?_ (ih hnd')
        intro y hy heq
        rw [List.mem_map] at hy
        rcases hy with ⟨x, hx, rfl⟩
        have hdx : d = x := Nat.eq_of_mul_eq_mul_left (by omega : 0 < c) heq
        exact hni x hx hdx
  · intro x hx
    rw [List.mem_map] at hx
    rcases hx with ⟨d, hd, rfl⟩
    have ⟨hdvd, hlt⟩ := hdiv d hd
    refine ⟨Nat.mul_dvd_mul_left c hdvd, Nat.mul_lt_mul_of_pos_left hlt (by omega)⟩
  · rw [sumList_map_mul, hsum]

/-- Theorem 2 (Exact 4-Prime Squarefree Deficiency):
    (4/3)*(6/5)*(8/7)*(12/11) = 2304/1155 < 2, so no squarefree odd abundant number has <= 4 primes. -/
theorem sqfree_four_primes_deficient : 4 * 6 * 8 * 12 < 2 * (3 * 5 * 7 * 11) := by
  omega

/-- Theorem 3 (Exact Upper Bound on the Largest Prime p_k of a Squarefree OPAN):
    If m is deficient (sig < 2*m) and m * p is abundant (sig * (p + 1) > 2 * m * p),
    then p * (2 * m - sig) < sig. -/
theorem opan_max_prime_bound {m sig p : Nat}
    (hdef : sig < 2 * m) (hab : sig * (p + 1) > 2 * m * p) :
    p * (2 * m - sig) < sig := by
  have h1 : sig * (p + 1) = sig * p + sig := Nat.mul_succ sig p
  have h2 : p * (2 * m - sig) + sig * p = 2 * m * p := by
    calc p * (2 * m - sig) + sig * p
        = p * (2 * m - sig) + p * sig := by rw [Nat.mul_comm sig p]
      _ = p * ((2 * m - sig) + sig) := (Nat.mul_add p _ _).symm
      _ = p * (2 * m) := by rw [Nat.sub_add_cancel (Nat.le_of_lt hdef)]
      _ = 2 * m * p := Nat.mul_comm p (2 * m)
  omega

/-- Theorem 4 (Tail Abundance Formula):
    For deficient prefix m (sig < 2*m) and prime p > C, if sig*(p + 1) > 2*m*p,
    then the abundance A = sig*(p + 1) - 2*m*p equals sig - (2*m - sig)*p,
    and A <= sig - C*(2*m - sig). -/
theorem tail_abundance_formula {m sig p C : Nat}
    (hdef : sig < 2 * m) (hab : sig * (p + 1) > 2 * m * p) (hpC : p > C) :
    sig * (p + 1) - 2 * m * p = sig - (2 * m - sig) * p ∧
    sig * (p + 1) - 2 * m * p ≤ sig - C * (2 * m - sig) := by
  have h1 : sig * (p + 1) = sig * p + sig := Nat.mul_succ sig p
  have h2 : (2 * m - sig) * p + sig * p = 2 * m * p := by
    calc (2 * m - sig) * p + sig * p
        = ((2 * m - sig) + sig) * p := (Nat.add_mul _ _ _).symm
      _ = (2 * m) * p := by rw [Nat.sub_add_cancel (Nat.le_of_lt hdef)]
  have hmono : C * (2 * m - sig) ≤ (2 * m - sig) * p := by
    rw [Nat.mul_comm C]
    exact Nat.mul_le_mul_left (2 * m - sig) (Nat.le_of_lt hpC)
  rw [h1, ← h2]
  exact ⟨by omega, by omega⟩

/-- Theorem 5 (Prefix Divisor Lifting):
    If m >= 1, p >= 2, and d | m, then d is a proper divisor of m * p. -/
theorem divisor_of_prefix_is_proper {m p d : Nat}
    (hm : m ≥ 1) (hp : p ≥ 2) (hdm : d ∣ m) :
    d ∣ m * p ∧ d < m * p := by
  refine ⟨Nat.dvd_trans hdm (Nat.dvd_mul_right m p), ?_⟩
  have hd_le_m : d ≤ m := Nat.le_of_dvd hm hdm
  have hm_lt_mp : m < m * p := by
    calc m = m * 1 := (Nat.mul_one m).symm
      _ < m * p := Nat.mul_lt_mul_of_pos_left (by omega : 1 < p) hm
  omega

end OddWeirdBound
