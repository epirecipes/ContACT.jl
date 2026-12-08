import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.CategoryTheory.Category.Basic
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse

/-!
*Source: `ConstrainedLift.lean`*

# Constrained Lift Properties

The constrained lift (`⊠` with a `ConstrainedGeneralizedLift`, `constrained_generalize`
in `src/constrained_lift.jl`) in total-contact (count) space, together with three
lemmas about coarsening counts.

`constrainedLift` models the deterministic proportionate solver only, starting from the
aligned intermediate counts: it takes `A a v`, the total contacts of target base group
`a` with source fine group `v`, as given, and does not model
`align_source_stratified_matrix`, the final conversion to mean contacts, or the
structural-zero check. Nothing here covers `ParameterizedConstrainedLift`
(`_parameterized_transport`). Results hold in exact arithmetic, where Julia compares
block totals to a tolerance.

Conventions:
- C_fine[i,j] is the total contacts between fine groups i and j
- coarsenCounts C f I J = sum over f(i)=I, f(j)=J of C[i,j]
- coarsenSources A p a b = sum over p(v)=b of A[a,v]

## Summary of Results

| # | Result | Status |
|---|--------|--------|
| 1 | Proportionate transport with equal marginals is symmetric | ✅ |
| 2 | Coarsening a matrix whose block sums are `blockTotal` returns `blockTotal` | ✅ |
| 3 | A fibre whose rows and columns are all zero coarsens to a zero row and column | ✅ |
| 4 | The constrained lift is symmetric and keeps zero source columns zero | ✅ |
| 5 | With nonnegative counts it is nonnegative | ✅ |
| 6 | Adding symmetric source-coarsened totals, it keeps the source marginals and coarsens to those totals | ✅ |

Result 2 is the definition of `coarsenCounts` restated: its hypothesis is its
conclusion written entrywise. The work of showing that a particular lift has those block
sums is done by whoever applies it, as `coarsenTotal_blockLift` in `ContactCat.lean`
does for `generalize`'s block lift, and `constrainedLift_spec` does here.

Results 4 to 6 are `constrainedLift_spec`. The symmetric-totals hypothesis is what
alignment provides: it makes the source-coarsened totals the symmetrised base totals
`(C + Cᵀ)/2`, except where a base total of at most `1e-8` has no observed contacts and
is left at zero.

Symmetric source-coarsened totals are also necessary: by `coarsen_preserves_symmetry`,
any symmetric lift that preserves every marginal coarsens to `coarsenSources A p`, so
those totals are symmetric.
-/

/-- Proportionate transport: C[i,j] = r[i] * c[j] / T.
    The unique matrix with given row and column marginals under
    proportionate mixing. -/
noncomputable def proportionateTransport {n m : ℕ}
    (r : Fin n → ℝ) (c : Fin m → ℝ) (T : ℝ) : Matrix (Fin n) (Fin m) ℝ :=
  fun i j => if T = 0 then 0 else r i * c j / T

/-- Proportionate transport with equal row and column marginals is symmetric. -/
theorem proportionate_symmetric {n : ℕ}
    (r : Fin n → ℝ)
    (T : ℝ)
    (hT : T ≠ 0) :
    Matrix.transpose (proportionateTransport r r T) =
    proportionateTransport r r T := by
  ext i j
  simp only [Matrix.transpose_apply, proportionateTransport, if_neg hT]
  ring

/-- A partition map f : Fin m -> Fin n induces coarsening by summing over fibers. -/
noncomputable def coarsenCounts {m n : ℕ}
    (C : Matrix (Fin m) (Fin m) ℝ)
    (f : Fin m → Fin n) : Matrix (Fin n) (Fin n) ℝ :=
  fun I J => ∑ i ∈ Finset.univ.filter (fun i => f i = I),
             ∑ j ∈ Finset.univ.filter (fun j => f j = J),
             C i j

/-- If every block sum of `C` equals `blockTotal I J`, coarsening `C` returns
    `blockTotal`. The hypothesis is the conclusion written entrywise; this restates
    `coarsenCounts` in a form `coarsenTotal_blockLift` can apply. -/
theorem coarsen_block_assembly {m n : ℕ}
    (f : Fin m → Fin n)
    (blockTotal : Fin n → Fin n → ℝ)
    (C : Matrix (Fin m) (Fin m) ℝ)
    (hblock : ∀ I J,
      ∑ i ∈ Finset.univ.filter (fun i => f i = I),
      ∑ j ∈ Finset.univ.filter (fun j => f j = J),
      C i j = blockTotal I J) :
    coarsenCounts C f = fun I J => blockTotal I J := by
  ext I J
  simp only [coarsenCounts]
  exact hblock I J

/-- Structural zeros (fiber version): if C[i, .] = 0 and C[., j] = 0 for ALL
    elements in the fiber of a base group I0, then the coarsened matrix has
    zero row and column at I0. -/
theorem structural_zeros_fiber {m n : ℕ}
    (f : Fin m → Fin n)
    (C : Matrix (Fin m) (Fin m) ℝ)
    (I0 : Fin n)
    (hrow : ∀ i, f i = I0 → ∀ j, C i j = 0)
    (hcol : ∀ j, f j = I0 → ∀ i, C i j = 0) :
    (∀ J, coarsenCounts C f I0 J = 0) ∧
    (∀ I, coarsenCounts C f I I0 = 0) := by
  constructor
  · intro J
    simp only [coarsenCounts]
    apply Finset.sum_eq_zero
    intro i hi
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hi
    apply Finset.sum_eq_zero
    intro j _
    exact hrow i hi j
  · intro I
    simp only [coarsenCounts]
    apply Finset.sum_eq_zero
    intro i _
    apply Finset.sum_eq_zero
    intro j hj
    simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hj
    exact hcol j hj i

/-- If C is symmetric and we coarsen it, the result is symmetric. -/
theorem coarsen_preserves_symmetry {m n : ℕ}
    (C : Matrix (Fin m) (Fin m) ℝ)
    (f : Fin m → Fin n)
    (hsym : ∀ i j, C i j = C j i) :
    ∀ I J, coarsenCounts C f I J = coarsenCounts C f J I := by
  intro I J
  simp only [coarsenCounts]
  conv_rhs => rw [Finset.sum_comm]
  congr 1
  ext i
  congr 1
  ext j
  exact hsym i j

-- ═══════════════════════════════════════════════════════════════════════════
-- The constrained lift: `constrained_generalize` after alignment
-- ═══════════════════════════════════════════════════════════════════════════

/-- Source coarsening of a rectangular total-contact matrix. `A a v` is the total
    contacts of target (contactee) base group `a` with source (participant) fine group
    `v`; the result sums the source groups that `p` sends to base group `b`. Julia:
    `coarsen_sources` (`src/source_stratified.jl`) in total contacts. -/
noncomputable def coarsenSources {m n : ℕ} (A : Fin n → Fin m → ℝ) (p : Fin m → Fin n) :
    Matrix (Fin n) (Fin n) ℝ :=
  fun a b => ∑ v ∈ Finset.univ.filter (fun v => p v = b), A a v

/-- The block plan `constrained_generalize` builds for the base pair `(a, b)`, with
    `a` the target base group and `b` the source base group. Its row marginal is
    `A b u`, its column marginal is `A a v`, and it divides by the row total
    `coarsenSources A p b a`, giving zero when that total is zero, as
    `_proportionate_transport` does. Only the entries with `p u = a` and `p v = b` are
    used. -/
noncomputable def constrainedBlock {m n : ℕ} (A : Fin n → Fin m → ℝ) (p : Fin m → Fin n)
    (a b : Fin n) : Matrix (Fin m) (Fin m) ℝ :=
  proportionateTransport (fun u => A b u) (fun v => A a v) (coarsenSources A p b a)

/-- **The constrained lift** (`constrained_generalize`, `src/constrained_lift.jl`), in
    total contacts, starting from the aligned intermediate counts `A`
    (`intermediate_counts`) and the map `p` from fine groups to base groups
    (`source_base`). Julia computes a block only for `p u ≤ p v` and writes it at
    `(u, v)`; for `p u < p v` it also writes the transpose at `(v, u)`. So an entry with
    `p u > p v` is the mirror block's entry at `(v, u)`. -/
noncomputable def constrainedLift {m n : ℕ} (A : Fin n → Fin m → ℝ) (p : Fin m → Fin n) :
    Matrix (Fin m) (Fin m) ℝ :=
  fun u v => if p u ≤ p v then constrainedBlock A p (p u) (p v) u v
    else constrainedBlock A p (p v) (p u) v u

/-- Correctness of the proportionate constrained lift in exact contact totals,
    starting from aligned counts `A`.

    The construction is symmetric and preserves zero source columns as zero rows
    and columns. Nonnegative aligned counts give a nonnegative lift. If the
    source-coarsened totals are also symmetric, summing over a target fiber
    recovers the aligned source marginal, and coarsening the lift recovers the
    source-coarsened totals. Symmetric source-coarsened totals are what Julia
    checks, to a tolerance, before each off-diagonal division
    (`_proportionate_transport`). -/
theorem constrainedLift_spec {m n : ℕ} (A : Fin n → Fin m → ℝ) (p : Fin m → Fin n) :
    (∀ u v, constrainedLift A p u v = constrainedLift A p v u) ∧
    (∀ v, (∀ a, A a v = 0) → ∀ u,
      constrainedLift A p u v = 0 ∧ constrainedLift A p v u = 0) ∧
    ((∀ a v, 0 ≤ A a v) →
      (∀ u v, 0 ≤ constrainedLift A p u v) ∧
      ((∀ a b, coarsenSources A p a b = coarsenSources A p b a) →
        (∀ a v, ∑ u ∈ Finset.univ.filter (fun u => p u = a),
          constrainedLift A p u v = A a v) ∧
        coarsenCounts (constrainedLift A p) p = coarsenSources A p)) := by
  have hsymm : ∀ u v, constrainedLift A p u v = constrainedLift A p v u := by
    intro u v
    rcases lt_trichotomy (p u) (p v) with h | h | h
    · simp only [constrainedLift, if_pos h.le, if_neg (not_le.mpr h)]
    · simp [constrainedLift, h, constrainedBlock, proportionateTransport, mul_comm]
    · simp only [constrainedLift, if_neg (not_le.mpr h), if_pos h.le]

  refine ⟨hsymm, ?_, ?_⟩
  · intro v hv u
    have hcol : constrainedLift A p u v = 0 := by
      unfold constrainedLift constrainedBlock proportionateTransport
      split_ifs <;> simp [hv]
    exact ⟨hcol, (hsymm v u).trans hcol⟩

  intro hA
  have hSnn : ∀ a b, 0 ≤ coarsenSources A p a b := by
    intro a b
    unfold coarsenSources
    exact Finset.sum_nonneg fun v _ => hA a v

  refine ⟨?_, ?_⟩
  · intro u v
    unfold constrainedLift constrainedBlock proportionateTransport
    split_ifs
    all_goals first
      | exact le_refl 0
      | exact div_nonneg (mul_nonneg (hA _ _) (hA _ _)) (hSnn _ _)

  intro hS
  have hmarg : ∀ a v, ∑ u ∈ Finset.univ.filter (fun u => p u = a),
      constrainedLift A p u v = A a v := by
    intro a v
    have hterm : ∀ u ∈ Finset.univ.filter (fun u => p u = a),
        constrainedLift A p u v =
          if coarsenSources A p (p v) a = 0 then 0
          else A (p v) u * A a v / coarsenSources A p (p v) a := by
      intro u hu
      have hpu : p u = a := (Finset.mem_filter.mp hu).2
      by_cases huv : p u ≤ p v
      · simp only [constrainedLift, if_pos huv]
        simp only [constrainedBlock, proportionateTransport, hpu]
      · -- The mirrored block uses the opposite divisor.
        simp only [constrainedLift, if_neg huv]
        simp only [constrainedBlock, proportionateTransport, hpu, hS a (p v), mul_comm]

    rw [Finset.sum_congr rfl hterm]
    by_cases h0 : coarsenSources A p (p v) a = 0
    · simp only [if_pos h0, Finset.sum_const_zero]
      have h0' : coarsenSources A p a (p v) = 0 := (hS a (p v)).trans h0
      unfold coarsenSources at h0'
      rw [Finset.sum_eq_zero_iff_of_nonneg fun w _ => hA a w] at h0'
      exact (h0' v (by simp)).symm
    · simp only [if_neg h0]
      calc
        ∑ u ∈ Finset.univ.filter (fun u => p u = a),
            A (p v) u * A a v / coarsenSources A p (p v) a
          = (∑ u ∈ Finset.univ.filter (fun u => p u = a), A (p v) u) *
              (A a v / coarsenSources A p (p v) a) := by
            rw [Finset.sum_mul]
            exact Finset.sum_congr rfl fun u _ => mul_div_assoc _ _ _
        _ = coarsenSources A p (p v) a *
              (A a v / coarsenSources A p (p v) a) := rfl
        _ = A a v := by field_simp [h0]

  refine ⟨hmarg, ?_⟩
  refine coarsen_block_assembly p (coarsenSources A p) _ fun a b => ?_
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun v _ => hmarg a v
