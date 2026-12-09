import ContACTProofs.ContactCat

/-!
*Source: `Survey.lean`*

# Survey Totals

`compute_matrix` (`▷`, `src/functor.jl`) reads a survey through two sums. With
participant weights `w`, a participant group assignment `p`, a contact group assignment
`c`, and `r` sending each contact record to the participant who reported it:

    C[i,j] = Σ { w(r k) : c k = i, p (r k) = j }     weighted contacts
    W[j]   = Σ { w q    : p q = j }                  weighted participant mass

Rows index the contact (contactee) group and columns the participant group, as
everywhere in ContACT. A record whose group is missing is dropped (`Option`), as Julia
drops it. A contact whose participant id is unknown, which only a survey mutated after
construction can contain, is modelled by a participant with no group; duplicate ids by
the `r` that Julia's `Dict` lookup builds, which keeps the last occurrence. The matrix is `M[i,j] = C[i,j]/W_j`, and `0` where `W_j = 0`; Julia tests
`W_j > 0`, which is the same thing because weights are nonnegative. With
`population=nothing` the attached population is `W`.

`(W, C)` has the shape of a contact structure, with participant mass in place of
population, and the results below are stated through it.

**Every result assumes the coarse partition agrees with the map.** The coarse
assignments are `Option.map f ∘ p` and `Option.map f ∘ c`: each record gets the image
under `f` of its fine group, and the records dropped at one partition are exactly those
dropped at the other. Julia's `compute_matrix(survey, coarse)` uses the coarse
partition's own assignment, and nothing checks that it agrees with a `PartitionMap`.
Interval maps that raise the lowest limit, projections that marginalise a factor with
missing values, and categorical merges whose coarse levels the raw data do not use all
break it, and the two routes then differ even with `population=nothing`. The `_of_assign`
forms take the agreement as named hypotheses.

1. **Pushforward.** Building the totals at a coarse partition that agrees with `f`
   gives the pushforward of the fine totals along `f`
   (`surveyObj_map`). This holds for any weights and any map, and it is the morphism
   `surveyHom`.
2. **Support.** Nonnegative weights make the totals column-supported: a participant
   group with zero mass reports no contacts (`surveyObj_colSupported`). This is the
   domain condition the next result needs, and it comes from Julia's input validation.
3. **The exact law.** On column-supported totals,
   `build((f×f)_*C, f_*W) = weightedCoarsen(build(C, W), W, f)`
   (`build_push`). Combined with 1 and 2, `▷` at a coarse partition that agrees with
   `f` equals `▷` at the fine one followed by `↓`, for any nonnegative weights, when
   the population is `W` (`computeMatrix_coarsen`, `computeMatrix_coarsen_of_assign`).
   This is why `population=nothing` agrees.
4. **Calibration.** With an external population `N`, the same holds if, in every coarse
   participant fibre `J` that carries participant mass, `N_j = λ_J·W_j` with
   `λ_J ≠ 0` (`build_push_calibrated`, `computeMatrix_coarsen_calibrated`,
   `computeMatrix_coarsen_calibrated_of_assign`), again on a coarse partition that
   agrees with `f`. The constant may differ between fibres. Fibres with no participant
   mass need no condition, but within a fibre that has mass the equation forces
   `N_j = 0` for every fine group with no participants. In Julia populations are
   nonnegative, so `λ_J ≠ 0` is `λ_J > 0`.
5. **Neither hypothesis can be dropped.** On one two-participant survey, an
   uncalibrated population changes the result (`computeMatrix_coarsen_uncalibrated`),
   and so does `λ_J = 0`, which satisfies the proportionality equation verbatim
   (`computeMatrix_coarsen_zero_lambda`). These are single counterexamples: they do not
   show that calibration is necessary for every survey.
6. **Composition.** Mapping each record's group in two steps or one gives the same
   assignment: that is the composition law of `assignFunctor`, which is `Option.map_map`,
   and it is why `mapped_partition` may store one composite map. `surveyObj_map_map` is
   its consequence for the totals. More generally, building survey
   totals is a functor from the assignments of a fixed survey, with fixed weights, to
   contact structures (`surveyFunctor`, induced by the natural transformation
   `surveyNat`, whose naturality is `surveyObj_map`). The functor lands on the totals
   `(W, C)`, not on the matrix, since `computeMatrix` divides by `W`. As with
   `symFunctor`, that it keeps every map is true of any functor built this way, so it
   is not evidence about the construction. `surveyObj_map_comp` is the composite law on
   objects, a corollary.
7. **What Julia checks.** `agrees_on` and `validate_assignment` compare every
   participant, and only those contacts whose participant has a group. A contact whose
   participant has none adds nothing to the totals (`surveyCounts_congr_contacts`), so
   that check suffices (`computeMatrix_coarsen_of_agree`,
   `computeMatrix_coarsen_calibrated_of_agree`). A coarse partition built with
   `mapped_partition` satisfies it by construction.

The results are about the matrix. The attached population of `↓` is `f_*N`, so the full
objects agree only when the direct build is given `f_*N` as its population.

## Summary of Results

| # | Result | Status |
|---|--------|--------|
| 1 | Survey totals at a coarse assignment that agrees with `f` are the pushforward of the fine totals, for any weights and any map | ✅ |
| 2 | Nonnegative weights make the totals column-supported | ✅ |
| 3 | `build((f×f)_*C, f_*W) = weightedCoarsen(build(C, W), W, f)` on column-supported totals; hence `▷` then `↓` equals `▷` at a coarse partition that agrees with `f` when the population is `W` | ✅ |
| 4 | The same with an external population calibrated per coarse fibre (`N_j = λ_J·W_j`, `λ_J ≠ 0` on fibres with participant mass) | ✅ |
| 5 | Neither the calibration nor `λ_J ≠ 0` can be dropped (counterexamples on one survey) | ✅ |
| 6 | Building survey totals is a functor from the assignments of a fixed survey, with fixed weights, to contact structures; mapping in two steps or one gives the same totals | ✅ |
| 7 | The contact condition is needed only for contacts whose participant has a group, which is what Julia's `agrees_on` checks | ✅ |

-/

open CategoryTheory

-- ═══════════════════════════════════════════════════════════════════════════
-- The totals
-- ═══════════════════════════════════════════════════════════════════════════

/-- Weighted contacts: `C[i,j]` sums the weight of the reporting participant over the
    contact records in contact group `i` reported by a participant in group `j`. -/
noncomputable def surveyCounts {P K : Type*} [Fintype K] {n : ℕ}
    (p : P → Option (Fin n)) (c : K → Option (Fin n)) (r : K → P) (w : P → ℝ) :
    Matrix (Fin n) (Fin n) ℝ :=
  fun i j => ∑ k, if c k = some i ∧ p (r k) = some j then w (r k) else 0

/-- Weighted participant mass: `W[j]` sums the weights of the participants in group
    `j`. -/
noncomputable def surveyMass {P : Type*} [Fintype P] {n : ℕ}
    (p : P → Option (Fin n)) (w : P → ℝ) : Fin n → ℝ :=
  fun j => ∑ q, if p q = some j then w q else 0

/-- The totals as a contact structure, with participant mass as its population. -/
noncomputable def surveyObj {P K : Type*} [Fintype P] [Fintype K] (n : ℕ)
    (p : P → Option (Fin n)) (c : K → Option (Fin n)) (r : K → P) (w : P → ℝ) :
    ContactObj :=
  ContactObj.mk n (surveyMass p w) (surveyCounts p c r w)

/-- `compute_matrix`: weighted contacts divided by participant mass, column by column,
    and `0` where the mass is zero. -/
noncomputable def computeMatrix {P K : Type*} [Fintype P] [Fintype K] {n : ℕ}
    (p : P → Option (Fin n)) (c : K → Option (Fin n)) (r : K → P) (w : P → ℝ) :
    Matrix (Fin n) (Fin n) ℝ :=
  ofCounts (surveyCounts p c r w) (surveyMass p w)

-- ═══════════════════════════════════════════════════════════════════════════
-- 1. Pushforward
-- ═══════════════════════════════════════════════════════════════════════════

/-- Summing an indicator over a fibre: for a fixed optional group `o`, the fine groups
    `i` in the fibre of `I` with `o = some i` contribute exactly when `o` maps to `I`. -/
private lemma sum_fibre_indicator {m n : ℕ} (f : Fin m → Fin n) (o : Option (Fin m))
    (I : Fin n) (x : ℝ) :
    (∑ i ∈ Finset.univ.filter (fun i => f i = I), if o = some i then x else 0) =
      if o.map f = some I then x else 0 := by
  cases o with
  | none => simp
  | some i0 =>
    simp only [Option.some.injEq, Option.map_some]
    rw [Finset.sum_ite_eq]
    simp only [Finset.mem_filter, Finset.mem_univ, true_and]

/-- A conjunction of two `Option` tests splits into a product of indicators. -/
private lemma ite_and_split {α : Type*} [DecidableEq α] (o o' : Option α) (A B : α)
    (x : ℝ) : (if o = some A ∧ o' = some B then x else 0) =
      (if o = some A then 1 else 0) * (if o' = some B then x else 0) := by
  rw [ite_zero_mul_ite_zero, one_mul]

/-- Pushing participant mass forward is the mass at the coarse assignment. -/
theorem surveyMass_map {P : Type*} [Fintype P] {m n : ℕ}
    (p : P → Option (Fin m)) (w : P → ℝ) (f : Fin m → Fin n) :
    surveyMass (fun q => (p q).map f) w = coarsenPop (surveyMass p w) f := by
  funext J
  simp only [surveyMass, coarsenPop]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun q _ => ?_
  exact (sum_fibre_indicator f (p q) J (w q)).symm

/-- Pushing weighted contacts forward is the weighted contacts at the coarse
    assignments. -/
theorem surveyCounts_map {P K : Type*} [Fintype K] {m n : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (f : Fin m → Fin n) :
    surveyCounts (fun q => (p q).map f) (fun k => (c k).map f) r w =
      coarsenTotal (surveyCounts p c r w) f := by
  funext I J
  simp only [surveyCounts, coarsenTotal]
  simp_rw [ite_and_split]
  -- move the record sum outside both fibre sums
  rw [Finset.sum_congr rfl fun i _ =>
      Finset.sum_comm (s := Finset.univ.filter (fun j => f j = J)) (t := Finset.univ),
    Finset.sum_comm (s := Finset.univ.filter (fun i => f i = I)) (t := Finset.univ)]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← Finset.sum_mul_sum, sum_fibre_indicator f (c k) I 1,
    sum_fibre_indicator f (p (r k)) J (w (r k))]

/-- **The totals push forward**: building them at the coarse assignment, each record's
    fine group followed by `f`, gives the pushforward of the fine totals along `f`,
    for any weights and any map. -/
theorem surveyObj_map {P K : Type*} [Fintype P] [Fintype K] {m n : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (f : Fin m → Fin n) :
    surveyObj n (fun q => (p q).map f) (fun k => (c k).map f) r w =
      (surveyObj m p c r w).push f := by
  show ContactObj.mk n _ _ = ContactObj.mk n _ _
  rw [surveyMass_map, surveyCounts_map]
  rfl

/-- The morphism along `f` from the fine totals to the coarse ones. -/
noncomputable def surveyHom {P K : Type*} [Fintype P] [Fintype K] {m n : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (f : Fin m → Fin n) :
    surveyObj m p c r w ⟶ surveyObj n (fun q => (p q).map f) (fun k => (c k).map f) r w :=
  ContactObj.homMk f (surveyMass_map p w f).symm (surveyCounts_map p c r w f).symm

-- ═══════════════════════════════════════════════════════════════════════════
-- 2. Support
-- ═══════════════════════════════════════════════════════════════════════════

/-- **Nonnegative weights make the totals column-supported**: participant mass is
    nonnegative, and a participant group with zero mass reports no contacts, since every
    contact it reports carries the weight of a participant in it. -/
theorem surveyObj_colSupported {P K : Type*} [Fintype P] [Fintype K] {n : ℕ}
    (p : P → Option (Fin n)) (c : K → Option (Fin n)) (r : K → P) (w : P → ℝ)
    (hw : ∀ q, 0 ≤ w q) : ColSupported (surveyObj n p c r w) := by
  have hterm : ∀ (j : Fin n) (q : P), 0 ≤ (if p q = some j then w q else 0) := by
    intro j q; split_ifs <;> simp [hw q]
  unfold surveyObj
  rw [ColSupported_mk_iff]
  refine ⟨fun j => Finset.sum_nonneg fun q _ => hterm j q, fun i j hj => ?_⟩
  have hzero : ∀ q, p q = some j → w q = 0 := by
    intro q hq
    have := (Finset.sum_eq_zero_iff_of_nonneg (fun q _ => hterm j q)).mp hj q
      (Finset.mem_univ q)
    rwa [if_pos hq] at this
  refine Finset.sum_eq_zero fun k _ => ?_
  split_ifs with h
  · exact hzero (r k) h.2
  · rfl

-- ═══════════════════════════════════════════════════════════════════════════
-- 3. The exact law
-- ═══════════════════════════════════════════════════════════════════════════

/-- **Build commutes with pushforward**: when a zero-mass participant group reports no
    contacts, building from pushed-forward totals equals building and then coarsening
    with participant mass as the population. Nothing is assumed about the map. -/
theorem build_push {m n : ℕ} (C : Matrix (Fin m) (Fin m) ℝ) (W : Fin m → ℝ)
    (f : Fin m → Fin n) (hC : ∀ i j, W j = 0 → C i j = 0) :
    ofCounts (coarsenTotal C f) (coarsenPop W f) = weightedCoarsen (ofCounts C W) W f := by
  rw [weightedCoarsen_eq_ofCounts, toCounts_ofCounts C W hC]

/-- **`▷` then `↓` is `▷` at the coarse partition**, when the population is the
    participant mass (`population=nothing`) and the coarse assignment is the fine one
    followed by `f`. Holds for any nonnegative weights and any map. -/
theorem computeMatrix_coarsen {P K : Type*} [Fintype P] [Fintype K] {m n : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (f : Fin m → Fin n) (hw : ∀ q, 0 ≤ w q) :
    computeMatrix (fun q => (p q).map f) (fun k => (c k).map f) r w =
      weightedCoarsen (computeMatrix p c r w) (surveyMass p w) f := by
  unfold computeMatrix
  rw [surveyMass_map, surveyCounts_map]
  exact build_push _ _ f (surveyObj_colSupported p c r w hw).2

-- ═══════════════════════════════════════════════════════════════════════════
-- 4. Calibration
-- ═══════════════════════════════════════════════════════════════════════════

/-- **Build commutes with pushforward at a calibrated population.** If, in every coarse
    participant fibre with nonzero participant mass, the population is a nonzero multiple
    of participant mass, then coarsening the built matrix with that population equals
    building from pushed-forward totals. The multiple may differ between fibres, and
    fibres with zero mass need no condition. -/
theorem build_push_calibrated {m n : ℕ} (C : Matrix (Fin m) (Fin m) ℝ)
    (W N : Fin m → ℝ) (f : Fin m → Fin n) (hs : ColSupported (ContactObj.mk m W C))
    (hcal : ∀ J, coarsenPop W f J ≠ 0 →
      ∃ l : ℝ, l ≠ 0 ∧ ∀ j, f j = J → N j = l * W j) :
    weightedCoarsen (ofCounts C W) N f = ofCounts (coarsenTotal C f) (coarsenPop W f) := by
  obtain ⟨hW, hC⟩ := (ColSupported_mk_iff W C).mp hs
  funext I J
  rw [weightedCoarsen_apply]
  show _ = coarsenTotal C f I J / coarsenPop W f J
  by_cases hJ : coarsenPop W f J = 0
  · -- every participant group in the fibre has zero mass, so reports no contacts
    have hz := fibre_zero W f hW J hJ
    have hnum : coarsenTotal (fun i j => ofCounts C W i j * N j) f I J = 0 :=
      Finset.sum_eq_zero fun i _ => Finset.sum_eq_zero fun j hj => by
        simp only [ofCounts, hC i j (hz j hj), zero_div, zero_mul]
    rw [hnum, hJ, zero_div, div_zero]
  · obtain ⟨l, hl, hN⟩ := hcal J hJ
    have hnum : coarsenTotal (fun i j => ofCounts C W i j * N j) f I J =
        l * coarsenTotal C f I J := by
      simp only [coarsenTotal, Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j hj => ?_
      rw [Finset.mem_filter] at hj
      rw [hN j hj.2, ofCounts]
      by_cases hWj : W j = 0
      · rw [hC i j hWj]; ring
      · field_simp
    have hpop : coarsenPop N f J = l * coarsenPop W f J := by
      simp only [coarsenPop, Finset.mul_sum]
      exact Finset.sum_congr rfl fun j hj => hN j (Finset.mem_filter.mp hj).2
    rw [hnum, hpop, mul_div_mul_left _ _ hl]

/-- **`▷` then `↓` is `▷` at the coarse partition, at a calibrated external
    population**: the matrix built with any population `N`, coarsened with `N`, equals
    the matrix built at the coarse partition, when `N` is calibrated per coarse fibre and
    the coarse assignment is the fine one followed by `f`.
    The attached populations differ unless the direct build is given `f_*N`. -/
theorem computeMatrix_coarsen_calibrated {P K : Type*} [Fintype P] [Fintype K] {m n : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (N : Fin m → ℝ) (f : Fin m → Fin n) (hw : ∀ q, 0 ≤ w q)
    (hcal : ∀ J, coarsenPop (surveyMass p w) f J ≠ 0 →
      ∃ l : ℝ, l ≠ 0 ∧ ∀ j, f j = J → N j = l * surveyMass p w j) :
    weightedCoarsen (computeMatrix p c r w) N f =
      computeMatrix (fun q => (p q).map f) (fun k => (c k).map f) r w := by
  unfold computeMatrix
  rw [surveyMass_map, surveyCounts_map]
  exact build_push_calibrated _ _ N f (surveyObj_colSupported p c r w hw) hcal

/-- `computeMatrix_coarsen` with the coarse assignments as separate arguments, so the
    hypothesis that they agree with `f` is named: `hp` and `hc` hold exactly when each
    record's coarse group is the image of its fine group, and a record is dropped at one
    partition exactly when it is dropped at the other. -/
theorem computeMatrix_coarsen_of_assign {P K : Type*} [Fintype P] [Fintype K] {m n : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (pc : P → Option (Fin n)) (cc : K → Option (Fin n)) (f : Fin m → Fin n)
    (hp : ∀ q, pc q = (p q).map f) (hc : ∀ k, cc k = (c k).map f) (hw : ∀ q, 0 ≤ w q) :
    computeMatrix pc cc r w = weightedCoarsen (computeMatrix p c r w) (surveyMass p w) f := by
  obtain rfl : pc = fun q => (p q).map f := funext hp
  obtain rfl : cc = fun k => (c k).map f := funext hc
  exact computeMatrix_coarsen p c r w f hw

/-- `computeMatrix_coarsen_calibrated` with the coarse assignments as separate arguments
    and their agreement with `f` as the named hypotheses `hp` and `hc`. -/
theorem computeMatrix_coarsen_calibrated_of_assign {P K : Type*} [Fintype P] [Fintype K]
    {m n : ℕ} (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (pc : P → Option (Fin n)) (cc : K → Option (Fin n)) (N : Fin m → ℝ)
    (f : Fin m → Fin n) (hp : ∀ q, pc q = (p q).map f) (hc : ∀ k, cc k = (c k).map f)
    (hw : ∀ q, 0 ≤ w q)
    (hcal : ∀ J, coarsenPop (surveyMass p w) f J ≠ 0 →
      ∃ l : ℝ, l ≠ 0 ∧ ∀ j, f j = J → N j = l * surveyMass p w j) :
    weightedCoarsen (computeMatrix p c r w) N f = computeMatrix pc cc r w := by
  obtain rfl : pc = fun q => (p q).map f := funext hp
  obtain rfl : cc = fun k => (c k).map f := funext hc
  exact computeMatrix_coarsen_calibrated p c r w N f hw hcal

-- ═══════════════════════════════════════════════════════════════════════════
-- Composition and the checked hypothesis
-- ═══════════════════════════════════════════════════════════════════════════

/-- Mapping each record's group along `f` and then `g` builds the same totals as mapping
    it along `g ∘ f`: the consequence for the totals of `Option.map_map`, the record-level
    law that lets `mapped_partition` store one composite map in place of two. -/
theorem surveyObj_map_map {P K : Type*} [Fintype P] [Fintype K] {m n l : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (f : Fin m → Fin n) (g : Fin n → Fin l) :
    surveyObj l (fun q => ((p q).map f).map g) (fun k => ((c k).map f).map g) r w =
      surveyObj l (fun q => (p q).map (g ∘ f)) (fun k => (c k).map (g ∘ f)) r w := by
  simp only [Option.map_map]

/-- The totals built at the assignment mapped along `g ∘ f` are the fine totals pushed
    forward along `f` and then along `g`. A corollary of `surveyObj_map` and
    `ContactObj.push_comp`; `surveyFunctor` packages the same fact. -/
theorem surveyObj_map_comp {P K : Type*} [Fintype P] [Fintype K] {m n l : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (f : Fin m → Fin n) (g : Fin n → Fin l) :
    surveyObj l (fun q => (p q).map (g ∘ f)) (fun k => (c k).map (g ∘ f)) r w =
      ((surveyObj m p c r w).push f).push g := by
  rw [surveyObj_map, ContactObj.push_comp]
  rfl

/-- A contact whose participant has no group adds nothing to the weighted contacts, so
    its own group does not matter. -/
theorem surveyCounts_congr_contacts {P K : Type*} [Fintype K] {n : ℕ}
    (p : P → Option (Fin n)) (c c' : K → Option (Fin n)) (r : K → P) (w : P → ℝ)
    (h : ∀ k, p (r k) ≠ none → c k = c' k) :
    surveyCounts p c r w = surveyCounts p c' r w := by
  funext i j
  refine Finset.sum_congr rfl fun k _ => ?_
  by_cases hk : p (r k) = none
  · simp [hk]
  · rw [h k hk]

/-- The matrix, likewise, does not depend on the group of a contact whose participant
    has no group. -/
theorem computeMatrix_congr_contacts {P K : Type*} [Fintype P] [Fintype K] {n : ℕ}
    (p : P → Option (Fin n)) (c c' : K → Option (Fin n)) (r : K → P) (w : P → ℝ)
    (h : ∀ k, p (r k) ≠ none → c k = c' k) :
    computeMatrix p c r w = computeMatrix p c' r w := by
  unfold computeMatrix
  rw [surveyCounts_congr_contacts p c c' r w h]

/-- **The hypothesis `agrees_on` checks.** `computeMatrix_coarsen_of_assign`, with the
    contact condition required only for contacts whose participant has a group, which
    are the only contacts `agrees_on` checks. -/
theorem computeMatrix_coarsen_of_agree {P K : Type*} [Fintype P] [Fintype K] {m n : ℕ}
    (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (pc : P → Option (Fin n)) (cc : K → Option (Fin n)) (f : Fin m → Fin n)
    (hp : ∀ q, pc q = (p q).map f)
    (hc : ∀ k, p (r k) ≠ none → cc k = (c k).map f) (hw : ∀ q, 0 ≤ w q) :
    computeMatrix pc cc r w = weightedCoarsen (computeMatrix p c r w) (surveyMass p w) f := by
  obtain rfl : pc = fun q => (p q).map f := funext hp
  rw [computeMatrix_congr_contacts _ cc (fun k => (c k).map f) r w
    fun k hk => hc k fun h => hk (by simp [h])]
  exact computeMatrix_coarsen p c r w f hw

/-- `computeMatrix_coarsen_calibrated` under the hypothesis `agrees_on` checks. -/
theorem computeMatrix_coarsen_calibrated_of_agree {P K : Type*} [Fintype P] [Fintype K]
    {m n : ℕ} (p : P → Option (Fin m)) (c : K → Option (Fin m)) (r : K → P) (w : P → ℝ)
    (pc : P → Option (Fin n)) (cc : K → Option (Fin n)) (N : Fin m → ℝ)
    (f : Fin m → Fin n) (hp : ∀ q, pc q = (p q).map f)
    (hc : ∀ k, p (r k) ≠ none → cc k = (c k).map f) (hw : ∀ q, 0 ≤ w q)
    (hcal : ∀ J, coarsenPop (surveyMass p w) f J ≠ 0 →
      ∃ l : ℝ, l ≠ 0 ∧ ∀ j, f j = J → N j = l * surveyMass p w j) :
    weightedCoarsen (computeMatrix p c r w) N f = computeMatrix pc cc r w := by
  obtain rfl : pc = fun q => (p q).map f := funext hp
  rw [computeMatrix_congr_contacts _ cc (fun k => (c k).map f) r w
    fun k hk => hc k fun h => hk (by simp [h])]
  exact computeMatrix_coarsen_calibrated p c r w N f hw hcal

-- ═══════════════════════════════════════════════════════════════════════════
-- Building survey totals as a functor
-- ═══════════════════════════════════════════════════════════════════════════

/-- **The assignments of a fixed survey**, as a functor on the index category. It sends
    `Fin n` to the pairs of a participant assignment and a contact assignment into
    `Fin n`, and a map `f` to mapping every record's group along `f`. Its functor laws
    are `Option.map_id` and `Option.map_map`. -/
def assignFunctor (P K : Type) : FinIdx ⥤ Type where
  obj A := (P → Option (Fin A.n)) × (K → Option (Fin A.n))
  map f := TypeCat.ofHom fun x => (fun q => (x.1 q).map f, fun k => (x.2 k).map f)
  map_id A := by
    refine ConcreteCategory.hom_ext _ _ fun x => ?_
    show (fun q => (x.1 q).map id, fun k => (x.2 k).map id) = x
    simp
  map_comp {A B C} f g := by
    refine ConcreteCategory.hom_ext _ _ fun x => ?_
    show (fun q => (x.1 q).map (g ∘ f), fun k => (x.2 k).map (g ∘ f)) =
      (fun q => ((x.1 q).map f).map g, fun k => ((x.2 k).map f).map g)
    simp [Option.map_map]

/-- **Building survey totals is a natural transformation** from the assignments to the
    total-contact pushforward functor, for fixed reporters `r` and weights `w`. Its
    naturality is `surveyMass_map` and `surveyCounts_map`. -/
noncomputable def surveyNat (P K : Type) [Fintype P] [Fintype K] (r : K → P) (w : P → ℝ) :
    assignFunctor P K ⟶ pushforward where
  app A := TypeCat.ofHom fun x => (surveyMass x.1 w, surveyCounts x.1 x.2 r w)
  naturality A B f := by
    refine ConcreteCategory.hom_ext _ _ fun x => ?_
    show (surveyMass (fun q => (x.1 q).map f) w,
        surveyCounts (fun q => (x.1 q).map f) (fun k => (x.2 k).map f) r w) =
      (coarsenPop (surveyMass x.1 w) f, coarsenTotal (surveyCounts x.1 x.2 r w) f)
    exact Prod.ext (surveyMass_map x.1 w f) (surveyCounts_map x.1 x.2 r w f)

/-- **Building survey totals is a functor** from assignments of a fixed survey, with
    fixed weights, to contact structures: the functor Mathlib's construction induces from
    `surveyNat` (`CategoryOfElements.map`). It lands on the totals `(W, C)`, not on the
    matrix: `computeMatrix` divides by `W`, and that step is not functorial. -/
noncomputable def surveyFunctor (P K : Type) [Fintype P] [Fintype K] (r : K → P)
    (w : P → ℝ) : (assignFunctor P K).Elements ⥤ ContactObj :=
  CategoryOfElements.map (surveyNat P K r w)

/-- On objects, `surveyFunctor` is `surveyObj`. -/
theorem surveyFunctor_obj {P K : Type} [Fintype P] [Fintype K] (r : K → P) (w : P → ℝ)
    (n : ℕ) (p : P → Option (Fin n)) (c : K → Option (Fin n)) :
    (surveyFunctor P K r w).obj ⟨⟨n⟩, (p, c)⟩ = surveyObj n p c r w :=
  rfl

/-- On morphisms, `surveyFunctor` keeps the map. -/
theorem surveyFunctor_map_val {P K : Type} [Fintype P] [Fintype K] (r : K → P)
    (w : P → ℝ) {X Y : (assignFunctor P K).Elements} (φ : X ⟶ Y) :
    ((surveyFunctor P K r w).map φ).val = φ.val :=
  rfl

-- ═══════════════════════════════════════════════════════════════════════════
-- 5. Counterexamples
-- ═══════════════════════════════════════════════════════════════════════════

/-! Both counterexamples use the same survey: two participants of weight `1`, one in
each of two fine groups, and one contact, in group `0`, reported by the participant in
group `0`. Merging the two groups gives one participant group of mass `2` reporting one
contact, so the direct coarse build is `1/2`. -/

/-- The two-participant survey's participant groups. -/
private def exP : Fin 2 → Option (Fin 2) := fun q => some q
/-- Its one contact record is in group `0`. -/
private def exC : Fin 1 → Option (Fin 2) := fun _ => some 0
/-- Its one contact record is reported by participant `0`. -/
private def exR : Fin 1 → Fin 2 := fun _ => 0
/-- The map merging the two groups. -/
private def exF : Fin 2 → Fin 1 := fun _ => 0

private lemma ex_direct :
    computeMatrix (fun q => (exP q).map exF) (fun k => (exC k).map exF) exR (fun _ => 1)
      0 0 = 1 / 2 := by
  simp [computeMatrix, ofCounts, surveyCounts, surveyMass, exP, exC, exR, exF]

private lemma ex_coarsened (N : Fin 2 → ℝ) :
    weightedCoarsen (computeMatrix exP exC exR (fun _ => 1)) N exF 0 0 =
      N 0 / (N 0 + N 1) := by
  simp [weightedCoarsen, computeMatrix, ofCounts, surveyCounts, surveyMass, coarsenTotal,
    coarsenPop, exP, exC, exR, exF, Fin.sum_univ_two]

/-- **Calibration cannot be dropped from the theorem**: on this survey, with a positive
    population not proportional to participant mass, `▷` then `↓` gives `1/4` where `▷` at the coarse partition gives
    `1/2`. -/
theorem computeMatrix_coarsen_uncalibrated :
    ∃ (p : Fin 2 → Option (Fin 2)) (c : Fin 1 → Option (Fin 2)) (r : Fin 1 → Fin 2)
      (w N : Fin 2 → ℝ) (f : Fin 2 → Fin 1),
      (∀ q, 0 ≤ w q) ∧ (∀ j, 0 < N j) ∧
      weightedCoarsen (computeMatrix p c r w) N f ≠
        computeMatrix (fun q => (p q).map f) (fun k => (c k).map f) r w := by
  refine ⟨exP, exC, exR, fun _ => 1, fun j => if j = 0 then 1 else 3, exF,
    fun _ => zero_le_one, fun j => by dsimp only; split_ifs <;> norm_num, fun h => ?_⟩
  have h00 := congrFun (congrFun h 0) 0
  rw [ex_coarsened, ex_direct] at h00
  norm_num at h00

/-- **`λ_J ≠ 0` cannot be dropped from the theorem**: `N = 0·W` satisfies the proportionality equation
    in a fibre with participant mass `2`, and `▷` then `↓` gives `0` where `▷` at the
    coarse partition gives `1/2`. -/
theorem computeMatrix_coarsen_zero_lambda :
    ∃ (p : Fin 2 → Option (Fin 2)) (c : Fin 1 → Option (Fin 2)) (r : Fin 1 → Fin 2)
      (w N : Fin 2 → ℝ) (f : Fin 2 → Fin 1),
      (∀ q, 0 ≤ w q) ∧ (∀ j, N j = 0 * surveyMass p w j) ∧
      (∀ J, coarsenPop (surveyMass p w) f J ≠ 0) ∧
      weightedCoarsen (computeMatrix p c r w) N f ≠
        computeMatrix (fun q => (p q).map f) (fun k => (c k).map f) r w := by
  refine ⟨exP, exC, exR, fun _ => 1, fun _ => 0, exF,
    fun _ => zero_le_one, fun j => by simp, fun J => ?_, fun h => ?_⟩
  · fin_cases J
    simp [coarsenPop, surveyMass, exP, exF]
  · have h00 := congrFun (congrFun h 0) 0
    rw [ex_coarsened, ex_direct] at h00
    norm_num at h00
