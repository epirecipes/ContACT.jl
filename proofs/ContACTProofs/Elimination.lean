import Mathlib.LinearAlgebra.Matrix.SchurComplement
import Mathlib.Data.Matrix.ColumnRowPartitioned

/-!
*Source: `Elimination.lean`*

# Eliminating groups from a next-generation matrix

`eliminate_groups(K, groups)` in `src/utils.jl` removes groups from a next-generation
matrix and counts the infections that pass through them. Writing `k` for the groups
kept and `e` for the groups eliminated, the result is

    H = K_kk + K_ke (1 - K_ee)⁻¹ K_ek,

so that `1 - H` is the Schur complement of `1 - K_ee` in `1 - K`.

This file proves that eliminating in two steps agrees with eliminating at once: removing
the groups `a` and then the groups `b` gives the same matrix as removing `b ⊕ a`
together, whenever both steps are defined. This is the Crabtree–Haynsworth quotient
formula for Schur complements. It also proves that, once the first step is defined, the
second step is defined exactly when the joint elimination is; that relabelling the
groups commutes with elimination; and that eliminating no groups returns the kept block
unchanged.

## Scope

The results hold over any field, with invertibility of `1 - K_ee` as the domain.
Julia defines the elimination where the spectral radius of `K_ee` is below 1, checked
through positive pivots of `1 - K_ee`, which implies invertibility. So whenever Julia
computes both steps, `eliminate_eliminate` applies and the two routes give the same
matrix.

The domain result needs the first step to be defined. Without it, the joint elimination
is defined on strictly more matrices over a field: with 1×1 blocks `K_aa = 1`,
`K_bb = 0` and `K_ab = K_ba = 1`, `1 - K_ee` is invertible but `1 - K_aa` is not.

What is not formalised is that Julia's own domains agree: for nonnegative `K`,
`ρ(K_ee) < 1` exactly when `ρ(K_aa) < 1` and `ρ(H_bb) < 1`. That rests on M-matrix
theory, and does not follow from `eliminate_domain`, since invertibility is a wider
domain (`K_aa = 2` gives an invertible `1 - K_aa`). It is pinned by the Julia testset
`"eliminate_groups: identity, composition and domain"`.

Groups are given as sum types rather than as index subsets of `1:n`. Julia keeps the
remaining groups in increasing index order and factorises the eliminated ones in sorted
order, so the two routes may list the same groups differently; `eliminateBlock_reindex`
shows that relabelling the groups does not change the result beyond the same
relabelling. `nineBlocksAssoc_eq_reindex` states that `nineBlocksAssoc` is `nineBlocks`
with its groups regrouped.

## Summary of Results

| # | Result | Status |
|---|--------|--------|
| 1 | Eliminating `a` then `b` equals eliminating `b ⊕ a`, where both steps are defined (`eliminate_eliminate`) | ✅ |
| 2 | Given that the first step is defined, the second is defined exactly when the joint elimination is (`eliminate_domain`) | ✅ |
| 3 | Relabelling the kept and eliminated groups commutes with elimination (`eliminateBlock_reindex`) | ✅ |
| 4 | Eliminating no groups returns the kept block (`eliminate_of_isEmpty`) | ✅ |

-/

open Matrix

/-- The groups `k` kept after eliminating the groups `e`:
`K_kk + K_ke (1 - K_ee)⁻¹ K_ek`, the arithmetic of `_eliminate` in `src/utils.jl`. -/
noncomputable def eliminateBlock {𝕜 m e : Type*} [Field 𝕜] [Fintype e] [DecidableEq e]
    (K : Matrix (m ⊕ e) (m ⊕ e) 𝕜) : Matrix m m 𝕜 :=
  K.toBlocks₁₁ + K.toBlocks₁₂ * (1 - K.toBlocks₂₂)⁻¹ * K.toBlocks₂₁

/-- A next-generation matrix over the groups `k ⊕ (b ⊕ a)`, from its nine blocks. -/
def nineBlocks {𝕜 k b a : Type*}
    (Kkk : Matrix k k 𝕜) (Kkb : Matrix k b 𝕜) (Kka : Matrix k a 𝕜)
    (Kbk : Matrix b k 𝕜) (Kbb : Matrix b b 𝕜) (Kba : Matrix b a 𝕜)
    (Kak : Matrix a k 𝕜) (Kab : Matrix a b 𝕜) (Kaa : Matrix a a 𝕜) :
    Matrix (k ⊕ (b ⊕ a)) (k ⊕ (b ⊕ a)) 𝕜 :=
  fromBlocks Kkk (fromCols Kkb Kka) (fromRows Kbk Kak) (fromBlocks Kbb Kba Kab Kaa)

/-- The same matrix over the groups `(k ⊕ b) ⊕ a`, ready for eliminating `a` first. -/
def nineBlocksAssoc {𝕜 k b a : Type*}
    (Kkk : Matrix k k 𝕜) (Kkb : Matrix k b 𝕜) (Kka : Matrix k a 𝕜)
    (Kbk : Matrix b k 𝕜) (Kbb : Matrix b b 𝕜) (Kba : Matrix b a 𝕜)
    (Kak : Matrix a k 𝕜) (Kab : Matrix a b 𝕜) (Kaa : Matrix a a 𝕜) :
    Matrix ((k ⊕ b) ⊕ a) ((k ⊕ b) ⊕ a) 𝕜 :=
  fromBlocks (fromBlocks Kkk Kkb Kbk Kbb) (fromRows Kka Kba) (fromCols Kak Kab) Kaa

/-- `nineBlocksAssoc` is `nineBlocks` with its groups regrouped, and nothing else. -/
theorem nineBlocksAssoc_eq_reindex {𝕜 k b a : Type*}
    (Kkk : Matrix k k 𝕜) (Kkb : Matrix k b 𝕜) (Kka : Matrix k a 𝕜)
    (Kbk : Matrix b k 𝕜) (Kbb : Matrix b b 𝕜) (Kba : Matrix b a 𝕜)
    (Kak : Matrix a k 𝕜) (Kab : Matrix a b 𝕜) (Kaa : Matrix a a 𝕜) :
    nineBlocksAssoc Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa =
      (nineBlocks Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa).reindex
        (Equiv.sumAssoc k b a).symm (Equiv.sumAssoc k b a).symm := by
  ext ((i | i) | i) ((j | j) | j) <;> rfl

/-- `1 - K_ee` for the eliminated groups `b ⊕ a`, written in blocks. -/
theorem one_sub_fromBlocks {𝕜 b a : Type*} [Field 𝕜] [DecidableEq b] [DecidableEq a]
    (Kbb : Matrix b b 𝕜) (Kba : Matrix b a 𝕜) (Kab : Matrix a b 𝕜) (Kaa : Matrix a a 𝕜) :
    (1 : Matrix (b ⊕ a) (b ⊕ a) 𝕜) - fromBlocks Kbb Kba Kab Kaa =
      fromBlocks (1 - Kbb) (-Kba) (-Kab) (1 - Kaa) := by
  ext (i | i) (j | j) <;> simp [Matrix.one_apply]

/-- The intermediate matrix after eliminating `a`, in blocks over `k ⊕ b`. -/
theorem eliminateBlock_nineBlocksAssoc {𝕜 k b a : Type*} [Field 𝕜]
    [Fintype b] [Fintype a] [DecidableEq a]
    (Kkk : Matrix k k 𝕜) (Kkb : Matrix k b 𝕜) (Kka : Matrix k a 𝕜)
    (Kbk : Matrix b k 𝕜) (Kbb : Matrix b b 𝕜) (Kba : Matrix b a 𝕜)
    (Kak : Matrix a k 𝕜) (Kab : Matrix a b 𝕜) (Kaa : Matrix a a 𝕜) :
    eliminateBlock (nineBlocksAssoc Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa) =
      fromBlocks (Kkk + Kka * (1 - Kaa)⁻¹ * Kak) (Kkb + Kka * (1 - Kaa)⁻¹ * Kab)
        (Kbk + Kba * (1 - Kaa)⁻¹ * Kak) (Kbb + Kba * (1 - Kaa)⁻¹ * Kab) := by
  simp only [eliminateBlock, nineBlocksAssoc, toBlocks_fromBlocks₁₁, toBlocks_fromBlocks₁₂,
    toBlocks_fromBlocks₂₁, toBlocks_fromBlocks₂₂, fromRows_mul, mul_fromCols,
    fromCols_fromRows_eq_fromBlocks, fromBlocks_add]

/-- **Eliminating `a` and then `b` equals eliminating `b ⊕ a` at once.** The hypotheses are
that both steps are defined: `1 - K_aa` is invertible, and so is `1 - H_bb` for the
intermediate matrix `H`. -/
theorem eliminate_eliminate {𝕜 k b a : Type*} [Field 𝕜]
    [Fintype b] [Fintype a] [DecidableEq b] [DecidableEq a]
    (Kkk : Matrix k k 𝕜) (Kkb : Matrix k b 𝕜) (Kka : Matrix k a 𝕜)
    (Kbk : Matrix b k 𝕜) (Kbb : Matrix b b 𝕜) (Kba : Matrix b a 𝕜)
    (Kak : Matrix a k 𝕜) (Kab : Matrix a b 𝕜) (Kaa : Matrix a a 𝕜)
    (hA : IsUnit (1 - Kaa).det)
    (hS : IsUnit (1 - (eliminateBlock
      (nineBlocksAssoc Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa)).toBlocks₂₂).det) :
    eliminateBlock (eliminateBlock (nineBlocksAssoc Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa)) =
      eliminateBlock (nineBlocks Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa) := by
  rw [eliminateBlock_nineBlocksAssoc] at hS ⊢
  rw [toBlocks_fromBlocks₂₂] at hS
  -- The Schur complement of `1 - K_aa` in `1 - K_ee`, as Mathlib writes it.
  have hSchur : (1 - Kbb) - (-Kba) * (1 - Kaa)⁻¹ * (-Kab) =
      1 - (Kbb + Kba * (1 - Kaa)⁻¹ * Kab) := by
    simp only [Matrix.neg_mul, Matrix.mul_neg, neg_neg, sub_sub]
  letI : Invertible (1 - Kaa) := invertibleOfIsUnitDet _ hA
  letI : Invertible ((1 - Kbb) - (-Kba) * ⅟(1 - Kaa) * (-Kab)) :=
    invertibleOfIsUnitDet _ (by rwa [invOf_eq_nonsing_inv, hSchur])
  letI := fromBlocks₂₂Invertible (1 - Kbb) (-Kba) (-Kab) (1 - Kaa)
  simp only [eliminateBlock, nineBlocks, toBlocks_fromBlocks₁₁, toBlocks_fromBlocks₁₂,
    toBlocks_fromBlocks₂₁, toBlocks_fromBlocks₂₂]
  rw [one_sub_fromBlocks, ← invOf_eq_nonsing_inv (fromBlocks (1 - Kbb) (-Kba) (-Kab) (1 - Kaa)),
    invOf_fromBlocks₂₂_eq]
  simp only [fromCols_mul_fromBlocks, fromCols_mul_fromRows, invOf_eq_nonsing_inv, hSchur]
  set D := (1 - Kaa)⁻¹
  set S := (1 - (Kbb + Kba * D * Kab))⁻¹
  simp only [Matrix.mul_add, Matrix.add_mul, Matrix.mul_neg, Matrix.neg_mul, Matrix.mul_assoc]
  abel

/-- **Given the first step, the two routes are defined on the same matrices.** When
`1 - K_aa` is invertible, `1 - K_ee` for `e = b ⊕ a` is invertible exactly when the
second step, `1 - H_bb`, is. The hypothesis on `1 - K_aa` is needed: see the module
docstring for a matrix where the joint elimination is defined and the first step is not. -/
theorem eliminate_domain {𝕜 k b a : Type*} [Field 𝕜]
    [Fintype b] [Fintype a] [DecidableEq b] [DecidableEq a]
    (Kkk : Matrix k k 𝕜) (Kkb : Matrix k b 𝕜) (Kka : Matrix k a 𝕜)
    (Kbk : Matrix b k 𝕜) (Kbb : Matrix b b 𝕜) (Kba : Matrix b a 𝕜)
    (Kak : Matrix a k 𝕜) (Kab : Matrix a b 𝕜) (Kaa : Matrix a a 𝕜)
    (hA : IsUnit (1 - Kaa).det) :
    IsUnit (1 - (nineBlocks Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa).toBlocks₂₂).det ↔
      IsUnit (1 - (eliminateBlock
        (nineBlocksAssoc Kkk Kkb Kka Kbk Kbb Kba Kak Kab Kaa)).toBlocks₂₂).det := by
  rw [eliminateBlock_nineBlocksAssoc, toBlocks_fromBlocks₂₂, nineBlocks,
    toBlocks_fromBlocks₂₂, one_sub_fromBlocks]
  letI : Invertible (1 - Kaa) := invertibleOfIsUnitDet _ hA
  have hSchur : (1 - Kbb) - (-Kba) * ⅟(1 - Kaa) * (-Kab) =
      1 - (Kbb + Kba * (1 - Kaa)⁻¹ * Kab) := by
    rw [invOf_eq_nonsing_inv]
    simp only [Matrix.neg_mul, Matrix.mul_neg, neg_neg, sub_sub]
  rw [← isUnit_iff_isUnit_det, ← isUnit_iff_isUnit_det,
    isUnit_fromBlocks_iff_of_invertible₂₂, hSchur]

/-- **Eliminating no groups returns the kept block.** -/
theorem eliminate_of_isEmpty {𝕜 m e : Type*} [Field 𝕜] [Fintype e] [DecidableEq e]
    [IsEmpty e] (K : Matrix (m ⊕ e) (m ⊕ e) 𝕜) :
    eliminateBlock K = K.toBlocks₁₁ := by
  ext i j
  simp [eliminateBlock, Matrix.mul_apply, Finset.univ_eq_empty]

/-- **Relabelling the groups commutes with elimination.** Renaming the kept groups by `σ`
and the eliminated groups by `τ` before eliminating gives the result renamed by `σ`. So
the order in which the eliminated groups are listed does not change the result, and
eliminating with the kept groups listed in another order permutes the result. -/
theorem eliminateBlock_reindex {𝕜 m m' e e' : Type*} [Field 𝕜]
    [Fintype e] [DecidableEq e] [Fintype e'] [DecidableEq e']
    (σ : m' ≃ m) (τ : e' ≃ e) (K : Matrix (m ⊕ e) (m ⊕ e) 𝕜) :
    eliminateBlock (K.submatrix (Equiv.sumCongr σ τ) (Equiv.sumCongr σ τ)) =
      (eliminateBlock K).submatrix σ σ := by
  have h11 : (K.submatrix (Equiv.sumCongr σ τ) (Equiv.sumCongr σ τ)).toBlocks₁₁ =
      K.toBlocks₁₁.submatrix σ σ := rfl
  have h12 : (K.submatrix (Equiv.sumCongr σ τ) (Equiv.sumCongr σ τ)).toBlocks₁₂ =
      K.toBlocks₁₂.submatrix σ τ := rfl
  have h21 : (K.submatrix (Equiv.sumCongr σ τ) (Equiv.sumCongr σ τ)).toBlocks₂₁ =
      K.toBlocks₂₁.submatrix τ σ := rfl
  have h22 : (K.submatrix (Equiv.sumCongr σ τ) (Equiv.sumCongr σ τ)).toBlocks₂₂ =
      K.toBlocks₂₂.submatrix τ τ := rfl
  have hsub : 1 - K.toBlocks₂₂.submatrix τ τ = (1 - K.toBlocks₂₂).submatrix τ τ := by
    conv_lhs => rw [← Matrix.submatrix_one_equiv τ]
    rfl
  rw [eliminateBlock, eliminateBlock, h11, h12, h21, h22, hsub, Matrix.inv_submatrix_equiv,
    Matrix.submatrix_mul_equiv, Matrix.submatrix_mul_equiv]
  rfl
