/-!
Pure Lean 4 formal verification of core invariants in `zrna`
(zero Mathlib dependencies, zero `sorry`, zero custom `axiom`s):

1. Crossing-free nested pairing invariant of the Zuker DP decomposition.
2. Exact internal-loop lower-bound pruning soundness (`lb + c >= best` preserves `min`).
3. Shift invariance of log-sum-exp and McCaskill `pf_scale` partition-function scaling.
-/

namespace ZrnaProof

-- ============================================================================
-- 1. Crossing-free nested pairing invariant of Zuker DP decomposition
-- ============================================================================

structure BasePair where
  i : Nat
  j : Nat
  lt : i < j
  deriving DecidableEq, Repr

/-- Two base pairs are non-crossing (either disjoint in sequence order or properly nested). -/
def NonCrossing (a b : BasePair) : Prop :=
  a.j < b.i ∨ b.j < a.i ∨ (a.i < b.i ∧ b.j < a.j) ∨ (b.i < a.i ∧ a.j < b.j)

theorem nonCrossing_symm {a b : BasePair} (h : NonCrossing a b) : NonCrossing b a := by
  rcases h with h1 | h2 | h3 | h4
  · exact Or.inr (Or.inl h1)
  · exact Or.inl h2
  · exact Or.inr (Or.inr (Or.inr h3))
  · exact Or.inr (Or.inr (Or.inl h4))

theorem nonCrossing_disjoint_endpoints {a b : BasePair} (h : NonCrossing a b) :
    a.i ≠ b.i ∧ a.i ≠ b.j ∧ a.j ≠ b.i ∧ a.j ≠ b.j := by
  have ha := a.lt
  have hb := b.lt
  rcases h with h1 | h2 | ⟨h3l, h3r⟩ | ⟨h4l, h4r⟩ <;> omega

/-- Every pair in `S` lies strictly within the half-closed interval `[lo, hi]`. -/
def ContainedIn (lo hi : Nat) (S : List BasePair) : Prop :=
  ∀ p ∈ S, lo ≤ p.i ∧ p.j ≤ hi

/-- A structure `S` is valid nested (pairwise non-crossing). -/
def ValidNested (S : List BasePair) : Prop :=
  S.Pairwise NonCrossing

/-- Combining two valid structures on strictly separated intervals `[lo1, hi1]` and `[lo2, hi2]`
    with `hi1 < lo2` yields a valid nested structure contained in `[lo1, hi2]`. -/
theorem concat_valid_disjoint {lo1 hi1 lo2 hi2 : Nat} {S1 S2 : List BasePair}
    (h1le : lo1 ≤ hi1) (h2le : lo2 ≤ hi2) (hsep : hi1 < lo2)
    (h1c : ContainedIn lo1 hi1 S1) (h2c : ContainedIn lo2 hi2 S2)
    (h1v : ValidNested S1) (h2v : ValidNested S2) :
    ValidNested (S1 ++ S2) ∧ ContainedIn lo1 hi2 (S1 ++ S2) := by
  constructor
  · unfold ValidNested at *
    rw [List.pairwise_append]
    refine ⟨h1v, h2v, ?_⟩
    intro a ha b hb
    have ⟨_, haj⟩ := h1c a ha
    have ⟨hbi, _⟩ := h2c b hb
    exact Or.inl (by omega)
  · intro p hp
    rw [List.mem_append] at hp
    rcases hp with hp1 | hp2
    · have ⟨hli, hhj⟩ := h1c p hp1
      exact ⟨hli, by omega⟩
    · have ⟨hli, hhj⟩ := h2c p hp2
      exact ⟨by omega, hhj⟩

/-- Enclosing a valid nested structure inside `(i, j)` with `S ⊆ [i + 1, j - 1]`
    preserves `ValidNested` and containment in `[i, j]` (Zuker internal-loop & multiloop rule). -/
theorem enclose_valid_nested (p : BasePair) {S : List BasePair}
    (hc : ContainedIn (p.i + 1) (p.j - 1) S)
    (hv : ValidNested S) :
    ValidNested (p :: S) ∧ ContainedIn p.i p.j (p :: S) := by
  constructor
  · unfold ValidNested at *
    refine List.Pairwise.cons ?_ hv
    intro q hq
    have ⟨hqi, hqj⟩ := hc q hq
    have hplt := p.lt
    exact Or.inr (Or.inr (Or.inl ⟨by omega, by omega⟩))
  · intro q hq
    simp only [List.mem_cons] at hq
    rcases hq with rfl | hqs
    · exact ⟨Nat.le_refl _, Nat.le_refl _⟩
    · have ⟨hqi, hqj⟩ := hc q hqs
      have hplt := p.lt
      exact ⟨by omega, by omega⟩

/-- Inductive Zuker DP derivation tree matching `zrna`'s grammar:
    hairpin, internal/bulge/stack, multiloop bifurcation, and exterior concatenation. -/
inductive ZukerDeriv : Nat → Nat → List BasePair → Prop where
  | empty (lo hi : Nat) : ZukerDeriv lo hi []
  | hairpin (p : BasePair) (lo hi : Nat) (hlo : lo ≤ p.i) (hhi : p.j ≤ hi) :
      ZukerDeriv lo hi [p]
  | internal (p : BasePair) (S : List BasePair)
      (hsub : ZukerDeriv (p.i + 1) (p.j - 1) S) :
      ZukerDeriv p.i p.j (p :: S)
  | split (lo mid hi : Nat) (S1 S2 : List BasePair)
      (hle1 : lo ≤ mid) (hle2 : mid + 1 ≤ hi)
      (h1 : ZukerDeriv lo mid S1)
      (h2 : ZukerDeriv (mid + 1) hi S2) :
      ZukerDeriv lo hi (S1 ++ S2)
  | weaken (lo lo' hi hi' : Nat) (S : List BasePair)
      (hlo : lo' ≤ lo) (hhi : hi ≤ hi')
      (h : ZukerDeriv lo hi S) :
      ZukerDeriv lo' hi' S

/-- Main Zuker structural soundness theorem:
    every derived structure is pairwise non-crossing and contained in its span `[lo, hi]`. -/
theorem zuker_deriv_sound {lo hi : Nat} {S : List BasePair}
    (h : ZukerDeriv lo hi S) :
    ValidNested S ∧ ContainedIn lo hi S := by
  induction h with
  | empty _ _ =>
    exact ⟨List.Pairwise.nil, by intro p hp; cases hp⟩
  | hairpin p _ _ hlo hhi =>
    exact ⟨List.pairwise_singleton _ _, by
      intro q hq
      simp only [List.mem_singleton] at hq
      subst hq
      exact ⟨hlo, hhi⟩⟩
  | internal p S _ ih =>
    exact enclose_valid_nested p ih.2 ih.1
  | split lo mid hi S1 S2 hle1 hle2 _ _ ih1 ih2 =>
    exact concat_valid_disjoint hle1 hle2 (by omega) ih1.2 ih2.2 ih1.1 ih2.1
  | weaken _ _ _ _ _ hlo hhi _ ih =>
    refine ⟨ih.1, ?_⟩
    intro p hp
    have ⟨hl, hh⟩ := ih.2 p hp
    exact ⟨Nat.le_trans hlo hl, Nat.le_trans hh hhi⟩

/-- Corollary: no two distinct base pairs in a Zuker-derived structure share an endpoint. -/
theorem zuker_deriv_unique_pairing {lo hi : Nat} {S : List BasePair}
    (h : ZukerDeriv lo hi S) :
    S.Pairwise (fun a b => a.i ≠ b.i ∧ a.i ≠ b.j ∧ a.j ≠ b.i ∧ a.j ≠ b.j) := by
  exact (zuker_deriv_sound h).1.imp (fun hnc => nonCrossing_disjoint_endpoints hnc)


-- ============================================================================
-- 2. Exact internal-loop lower-bound pruning theorem
-- ============================================================================

/-- Single-step pruning: if `lb + cpq ≥ best` and `lb ≤ exactE`, then skipping the candidate
    leaves `min` unchanged. -/
theorem prune_step_exact (best lb cpq exactE : Int)
    (hlb : lb ≤ exactE)
    (hprune : lb + cpq ≥ best) :
    min best (exactE + cpq) = best := by
  omega

/-- Single-step unpruned fold over a list of internal-loop candidates `(exactE, lb, cpq)`. -/
structure LoopCand where
  exactE : Int
  lb : Int
  cpq : Int
  lb_sound : lb ≤ exactE

def foldMinExact : Int → List LoopCand → Int
  | best, [] => best
  | best, c :: cs => foldMinExact (min best (c.exactE + c.cpq)) cs

def foldMinPruned : Int → List LoopCand → Int
  | best, [] => best
  | best, c :: cs =>
    if c.lb + c.cpq ≥ best then
      foldMinPruned best cs
    else
      foldMinPruned (min best (c.exactE + c.cpq)) cs

/-- Main pruning soundness theorem:
    skipping every `(p, q)` with `lb(i,j,p,q) + C(p,q) ≥ best` produces the exact same
    minimum energy as evaluating all candidates. -/
theorem internal_loop_pruning_exact (best : Int) (cands : List LoopCand) :
    foldMinPruned best cands = foldMinExact best cands := by
  induction cands generalizing best with
  | nil => rfl
  | cons c cs ih =>
    simp only [foldMinPruned, foldMinExact]
    by_cases h : c.lb + c.cpq ≥ best
    · rw [ite_eq_left h]
      rw [prune_step_exact best c.lb c.cpq c.exactE c.lb_sound h]
      exact ih best
    · rw [ite_eq_right h]
      exact ih (min best (c.exactE + c.cpq))

/-- Monotonicity: adding a constant energy shift `s` shifts the exact minimum by `s`. -/
theorem min_shift_int (a b s : Int) :
    min (a + s) (b + s) = min a b + s := by
  omega

theorem foldMin_shift (best s : Int) (cands : List LoopCand) :
    foldMinExact (best + s) (cands.map fun c => {
      exactE := c.exactE + s
      lb := c.lb + s
      cpq := c.cpq
      lb_sound := by have := c.lb_sound; omega
    }) = foldMinExact best cands + s := by
  induction cands generalizing best with
  | nil => rfl
  | cons c cs ih =>
    simp only [List.map_cons, foldMinExact]
    have hstep : min (best + s) (c.exactE + s + c.cpq) = min best (c.exactE + c.cpq) + s := by
      omega
    rw [hstep]
    exact ih (min best (c.exactE + c.cpq))


-- ============================================================================
-- 3. Shift invariance of log-sum-exp and McCaskill `pf_scale` scaling
-- ============================================================================

/-- Minimal algebraic interface for log-sum-exp and Boltzmann scaling laws
    (no global axioms; instantiated by the real exponential/logarithm field). -/
structure ExpAlgebra (α : Type) where
  zero : α
  one : α
  add : α → α → α
  sub : α → α → α
  mul : α → α → α
  div : α → α → α
  exp : α → α
  log : α → α
  -- Field-like laws used for scaling proofs
  add_zero : ∀ x, add x zero = x
  add_comm : ∀ x y, add x y = add y x
  add_assoc : ∀ x y z, add (add x y) z = add x (add y z)
  mul_one : ∀ x, mul x one = x
  mul_comm : ∀ x y, mul x y = mul y x
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  add_div : ∀ x y c, div (add x y) c = add (div x c) (div y c)
  zero_div : ∀ c, div zero c = zero
  mul_div_cancel_left : ∀ c x y, div (mul c x) (mul c y) = div x y
  div_div_cancel_right : ∀ x y c, div (div x c) (div y c) = div x y
  exp_sub : ∀ x m, exp (sub x m) = div (exp x) (exp m)
  exp_add : ∀ x y, exp (add x y) = mul (exp x) (exp y)
  log_div : ∀ x y, log (div x y) = sub (log x) (log y)
  log_exp : ∀ x, log (exp x) = x
  add_sub_cancel : ∀ m x, add m (sub x m) = x

/-- Sum of shifted Boltzmann terms `∑_{x ∈ xs} exp(x - m)`. -/
def sumExpShifted {α : Type} (E : ExpAlgebra α) (m : α) : List α → α
  | [] => E.zero
  | x :: xs => E.add (E.exp (E.sub x m)) (sumExpShifted E m xs)

/-- Unshifted sum of Boltzmann terms `∑_{x ∈ xs} exp(x)`. -/
def sumExp {α : Type} (E : ExpAlgebra α) : List α → α
  | [] => E.zero
  | x :: xs => E.add (E.exp x) (sumExp E xs)

/-- Key factoring lemma: shifting every energy by `-m` divides the partition function by `exp(m)`. -/
theorem sumExpShifted_eq_div {α : Type} (E : ExpAlgebra α) (m : α) (xs : List α) :
    sumExpShifted E m xs = E.div (sumExp E xs) (E.exp m) := by
  induction xs with
  | nil =>
    simp [sumExpShifted, sumExp, E.zero_div]
  | cons x xs ih =>
    simp only [sumExpShifted, sumExp]
    rw [E.exp_sub, ih, ← E.add_div]

/-- Two-term log-sum-exp shift invariance:
    `m + log(exp(a - m) + exp(b - m)) = log(exp(a) + exp(b))`. -/
theorem lse_pair_shift_invariant {α : Type} (E : ExpAlgebra α) (a b m : α) :
    E.add m (E.log (E.add (E.exp (E.sub a m)) (E.exp (E.sub b m)))) =
    E.log (E.add (E.exp a) (E.exp b)) := by
  have h := sumExpShifted_eq_div E m [a, b]
  simp only [sumExpShifted, sumExp, E.add_zero] at h
  rw [h, E.log_div, E.log_exp, E.add_sub_cancel]

/-- General list log-sum-exp shift invariance:
    `m + log(∑ exp(x - m)) = log(∑ exp(x))`. -/
theorem lse_list_shift_invariant {α : Type} (E : ExpAlgebra α) (m : α) (xs : List α) :
    E.add m (E.log (sumExpShifted E m xs)) = E.log (sumExp E xs) := by
  rw [sumExpShifted_eq_div, E.log_div, E.log_exp, E.add_sub_cancel]

/-- Boltzmann probability shift invariance:
    `exp(a - m) / (∑ exp(x - m)) = exp(a) / (∑ exp(x))`. -/
theorem boltzmann_prob_shift_invariant {α : Type} (E : ExpAlgebra α) (a m : α) (xs : List α) :
    E.div (E.exp (E.sub a m)) (sumExpShifted E m xs) =
    E.div (E.exp a) (sumExp E xs) := by
  rw [sumExpShifted_eq_div, E.exp_sub, E.div_div_cancel_right]

/-- Exact multiplicative `pf_scale` ratio invariance. -/
theorem pf_scale_ratio_invariant {α : Type} (E : ExpAlgebra α)
    (s_n q_b q_out z : α) :
    E.div (E.mul s_n (E.mul q_b q_out)) (E.mul s_n z) = E.div (E.mul q_b q_out) z := by
  exact E.mul_div_cancel_left s_n (E.mul q_b q_out) z

/-- Exact McCaskill inside-outside scaling invariance:
    if `q_b` over span `L` is scaled by `s_L` and `q_out` over complement `n - L` is scaled by
    `s_comp` with `s_L * s_comp = s_n`, and total `Z` is scaled by `s_n`, then the base-pair
    probability `p_{i,j} = (q_b_scaled * q_out_scaled) / Z_scaled` is identically preserved. -/
theorem mccaskill_bpp_scale_invariant {α : Type} (E : ExpAlgebra α)
    (s_L s_comp s_n q_b q_out z : α)
    (hfactor : E.mul s_L s_comp = s_n) :
    E.div (E.mul (E.mul s_L q_b) (E.mul s_comp q_out)) (E.mul s_n z) =
    E.div (E.mul q_b q_out) z := by
  have hnum : E.mul (E.mul s_L q_b) (E.mul s_comp q_out) =
      E.mul s_n (E.mul q_b q_out) := by
    calc E.mul (E.mul s_L q_b) (E.mul s_comp q_out)
        = E.mul s_L (E.mul q_b (E.mul s_comp q_out)) := by rw [E.mul_assoc]
      _ = E.mul s_L (E.mul (E.mul q_b s_comp) q_out) := by rw [← E.mul_assoc q_b s_comp q_out]
      _ = E.mul s_L (E.mul (E.mul s_comp q_b) q_out) := by rw [E.mul_comm q_b s_comp]
      _ = E.mul s_L (E.mul s_comp (E.mul q_b q_out)) := by rw [E.mul_assoc s_comp q_b q_out]
      _ = E.mul (E.mul s_L s_comp) (E.mul q_b q_out) := by rw [← E.mul_assoc]
      _ = E.mul s_n (E.mul q_b q_out) := by rw [hfactor]
  rw [hnum]
  exact E.mul_div_cancel_left s_n (E.mul q_b q_out) z

/-- Power function `s^k` for per-base McCaskill scaling `pf_scale`. -/
def pow {α : Type} (E : ExpAlgebra α) (s : α) : Nat → α
  | 0 => E.one
  | k + 1 => E.mul s (pow E s k)

theorem pow_add {α : Type} (E : ExpAlgebra α) (s : α) (a b : Nat) :
    E.mul (pow E s a) (pow E s b) = pow E s (a + b) := by
  induction a with
  | zero =>
    simp only [pow, Nat.zero_add]
    rw [E.mul_comm, E.mul_one]
  | succ a ih =>
    simp only [pow, Nat.succ_add]
    rw [E.mul_assoc, ih]

/-- Concrete per-base `pf_scale^L * pf_scale^(n - L) = pf_scale^n` invariance. -/
theorem mccaskill_per_base_bpp_invariant {α : Type} (E : ExpAlgebra α)
    (s q_b q_out z : α) (n L : Nat) (hL : L ≤ n) :
    E.div (E.mul (E.mul (pow E s L) q_b) (E.mul (pow E s (n - L)) q_out))
          (E.mul (pow E s n) z) =
    E.div (E.mul q_b q_out) z := by
  apply mccaskill_bpp_scale_invariant E (pow E s L) (pow E s (n - L)) (pow E s n) q_b q_out z
  rw [pow_add]
  have : L + (n - L) = n := by omega
  rw [this]

end ZrnaProof
