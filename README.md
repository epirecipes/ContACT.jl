# ContACT.jl

**Category theory applied to contact matrices** — a Julia package for building, composing, and manipulating structured contact matrices using applied category theory.

## Overview

ContACT.jl provides a categorical framework for:
- Computing contact matrices from individual-level survey data over arbitrary finite partitions (▷)
- Composing setting-specific matrices (home, work, school) via **additive composition** (⊕)
- Changing partition resolution via **coarsening** (population-weighted pushforward) and **refinement** (its section, given a population prior)
- Refining reciprocal matrices by respondent social activity, following Britton-Ball-style high/low or quantile activity strata (⤊)
- Lifting age matrices to generalized age × SES/contact matrices with explicit mixing assumptions (⊠)
- Reconstructing generalized matrices from partial participant-side covariates with source-stratified intermediate matrices
- Adding spatial structure via **stratification** (Kronecker product) (⊗)
- Enforcing reciprocity via **symmetrisation** (↔)

Structural operations are verified with formal Lean 4 proofs of their claimed algebraic laws (see the proof table below), while numerical utilities, such as spectral radius, R₀ helpers, and epidemic bounds, undergo standard testing.

## Quick Start

```julia
using ContACT
using DataFrames

# Define an age partition (age is one interval-valued partition)
partition = AgePartition([0, 5, 18, 65])

# Or define a categorical partition using symbols from the survey data
sex = CategoricalPartition(:sex;
    participant_col=:part_sex,
    contact_col=:cnt_sex,
    levels=["F", "M"],
)

# Compute contact matrix from survey data
cm = compute_matrix(survey, partition; population=pop)

# Compose setting-specific matrices
total = cm_home ⊕ cm_work ⊕ cm_school ⊕ cm_other

# Coarsen to fewer age groups
coarse = AgePartition([0, 18, 65])
cm_coarse = cm ↓ coarse

# Stratify across 3 regions
coupling = [0.8 0.1 0.1; 0.1 0.8 0.1; 0.1 0.1 0.8]
cm_spatial = cm ⊗ coupling

# Symmetrise (enforce reciprocity)
cm_sym = ↔(cm)

# Lift to age × activity strata using respondent contact rates
spec = ActivityRefinement(survey; n=2, mixing=:proportionate)
cm_activity = cm_sym ⤊ spec

# Lift to age × SES strata using an explicit generalized-matrix assumption
ses = CategoricalPartition(:ses; levels=["low", "middle", "high"])
gcm_spec = GeneralizedLift(ses; distribution=[0.35, 0.45, 0.20])
cm_age_ses = cm_sym ⊠ gcm_spec

# For partial data, build an intermediate matrix with richer participant columns
partial = compute_source_stratified_matrix(survey, partition, partition × ses)
```

## Operators

| Symbol | LaTeX | Operation | Structure |
|--------|-------|-----------|-------------------|
| `⊕` | `\oplus` | Additive composition | Commutative monoid at fixed partition, population, and semantics |
| `⊗` | `\otimes` | Stratification | Kronecker product with a coupling matrix |
| `↓` | `\downarrow` | Coarsening | Population-weighted pushforward |
| `↑` | `\uparrow` | Population-based refinement | Section of coarsening |
| `⤊` | `\Uuparrow` | Activity refinement | Hidden-stratum lift |
| `⊠` | `\boxtimes` | Generalized product lift | Section of product coarsening (`GeneralizedLift`, reciprocal base); marginal-preserving lift (constrained lifts) |
| `▷` | `\triangleright` | Survey-to-matrix construction | Normalisation of survey contact counts by participant mass |
| `∘` | `\circ` | PartitionMap composition | Partition-map composition |
| `↔` | `\leftrightarrow` | Symmetrisation | Reciprocity projection |
| `ρ` | `\rho` | Spectral radius | R₀ proxy |

`⊕` is entrywise addition in a fixed partition-, population- and unit-semantics fibre:
the commutative-monoid laws are proved, but addition and categorical coproduct are
distinct constructions and no coproduct universal property is claimed.

CategoricalInterventions.jl also exports a `⊕`, which composes intervention programs
and is a different operation. It is associative, with the empty program as identity,
but not commutative in general, and it throws when two interventions on the same
target overlap in time with no rule for combining them. The two are separate functions,
so with both packages loaded by `using`, a bare `⊕` is an error. The same happens
with `using Catlab`, which exports its own `⊕`. Use `import ContACT: ⊕` for contact
matrices, or write `ContACT.:⊕(a, b)`.

`⊗` is Kronecker stratification of a contact matrix, not the slice-category pullback
used to stratify an epidemic model. Model stratification belongs to AlgebraicPetri's
`typed_product`; constructing a contact matrix over a product partition is a separate
operation.

The stratified matrix is dense over strata × groups, so it grows quadratically with the
number of strata. When the next step is to coarsen it, as in an area-level
unconstrained-mixing model that sums over areas, use
`stratify_coarsen(cms, coupling, f)`. It returns `coarsen(stratify(cms, coupling), f)`
block by block without building the stratified matrix. Build `f` on
`stratified_partition(partition, n_strata)`, and pass a `Diagonal` coupling when strata do
not mix. On 2,157 SA2 areas with block-diagonal coupling it takes about 10 ms and 3 MB,
against 1.6 s and 2.2 GB for the dense route, and it agrees with that route to roundoff.

`↓` is not the ordinary left Kan extension of the `MeanContacts` matrix. In the
straightforward discrete, vector-valued interpretation, a left Kan extension along the
partition map — on both contact axes — first produces the coproduct/direct sum over
each fibre. Obtaining a scalar contact total then requires the additive fold, after
which the shipped operation additionally divides by the pushed-forward participant
population.

At the record level, `migrate_coarsen` simply postcomposes participant- and
contact-group assignments with the partition map. For each group-labelled family
`X → G` this is the dependent sum `Σ_f`, equivalently the left Kan extension along the
discrete map `f`; unlike matrix coarsening it needs neither an additive fold nor
population normalisation. A universal property for the migration of the whole
`ContactSurveyACSet` has not been established.

`⊠` is built to coarsen back to its base matrix and population:
- **Product populations** must sum to the base population in every base group, to a relative
  tolerance of `1e-8` and exactly for an empty group. They are then rescaled to sum exactly.
- **Mixing distributions and kernels** are rescaled to sum to one.
- **The base matrix** must be reciprocal pair by pair, and the lift splits its symmetrised
  total contacts.

Recovery is regression-tested for all three lift types. For `GeneralizedLift` it is also
proved in Lean: `weightedCoarsen_generalize` (`ContactCat.lean`) shows that coarsening the
lift returns the symmetrised base matrix, which is the base itself when the base is exactly
reciprocal.

For `ConstrainedGeneralizedLift`, `constrainedLift_spec` (`ConstrainedLift.lean`) covers
the deterministic solver in total contacts, starting from the aligned intermediate counts:
- **Unconditionally**, the reconstructed matrix is symmetric, and a source group with no
  intermediate contacts gets a zero row and column.
- **With nonnegative counts**, the matrix is nonnegative.
- **When the source-coarsened totals are also symmetric**, summing the lift over each base
  group's fine groups returns every aligned intermediate marginal, and coarsening the lift
  returns those totals. That symmetry is also necessary for any reciprocal lift that keeps
  every marginal.

Alignment is not formalised. It makes the source-coarsened totals the symmetrised base
totals, so they are symmetric, and it rejects any positive base total that the intermediate
matrix never observes. No theorem covers `ParameterizedConstrainedLift`.

## Categorical Framework

### Objects
A `ContactMatrix` bundles:
- An n×n real matrix, read in whichever representation its unit-semantics tag names
- An `AbstractPartition` (age, sex, region, or a product such as age × sex)
- A population vector, required at construction and used by every population-weighted
  operation (symmetrisation, coarsening, refinement, transport, unit conversion)
- Unit semantics (mean contacts / counts / per-capita rates)

### Morphisms
- **Coarsening** (via `PartitionMap`; `AgeMap` is the age-specific alias): partition maps that push contact structure forward along their fibres. Surjectivity is not required — a coarse group hit by no fine group is empty and carries no contacts
- **Refinement** (via `RefinementPrior`): splits each coarse group's contacts between
  its fine subgroups in proportion to a population prior. A section of coarsening —
  coarsening the result recovers the original matrix — but not an inverse, since
  coarsening discards the within-group structure the prior then has to supply
- **Activity refinement** (via `ActivityRefinement`): assumption-driven lift to a product partition such as age × activity
- **Generalized lifts** (via `GeneralizedLift`): lifts from a base partition to a product partition such as age × SES. On a reciprocal base matrix each is a section of product
  coarsening: coarsening the lift along `P × Q → P` returns the base matrix. The mixing
  kernel chooses which section, so it is an assumption, not something the data identify
- **Constrained partial-data lifts** (via `SourceStratifiedContactMatrix` and `ConstrainedGeneralizedLift`): reconstruct product matrices constrained by participant-side covariates, coarsening, and reciprocity
- **Symmetrisation**: idempotent endomorphism preserving reciprocity
- **Setting composition**: commutative monoid structure (additive)
- **Open composition** (via `OpenContactMatrix` and Catlab's `oapply`): adds matrices
  whose group sets only partly overlap, by gluing them along their shared groups. When
  both cover the same groups the result is `⊕`, and glued groups must agree on
  population and label. The sum suits separate settings over overlapping groups; it
  double-counts two surveys of the same contacts over overlapping age ranges
- **Population transport** (via `transport_population`): changes the population at a
  fixed partition while holding each pair's total contacts fixed. On strictly positive
  populations it satisfies identity, composition and inverse laws, and it commutes
  with coarsening for any partition map. An empty source group whose participant
  column is zero admits a one-way extension of this
- **Demographic reprojection** (via `reproject`): changes the population at a fixed
  partition while establishing reciprocity under the new one, following Arregui et
  al. Unlike population transport it is not functorial in the population and does not
  commute with coarsening — it repairs the matrix rather than carrying it across

### Survey-to-matrix construction
`compute_matrix` (`▷`) normalises two survey totals: the weighted
contact counts `C[i,j]` from participant group `j` into contactee group `i`, and the
weighted participant mass `W_j` per group, giving `M[i,j] = C[i,j]/W_j`.

Building at a fine partition and then coarsening does **not** always agree with
building directly at the coarse partition, because the two normalise by different
quantities: `compute_matrix` divides by participant mass, while `coarsen` weights by
population. Writing `f` for the partition map, the two routes are guaranteed to give
the same **matrix** whenever, within each coarse **participant/source** fibre `J`,

    N_j = λ_J · W_j        for all j ∈ f⁻¹(J)

with `λ_J > 0`, required only on fibres carrying participant mass — on the others,
`N` is unconstrained. The constant cancels in the derivation, but it must be
nonzero; on ContACT's nonnegative population domain this means strictly positive.
The equation covers every fine group in such a fibre, so a fine group with no
participants must have `N_j = 0`. A positive census count for an unsampled group,
such as 90+ merged into 65+, breaks agreement.

This condition is sufficient for every survey, provided the coarse partition agrees
with the map (below). It is expected to be the condition required for agreement for
arbitrary contact-count data, but that is not proved. A particular survey may agree without
it — for example, when all fine participant groups in a fibre have the same coarse
contact profile — but the operations themselves do not guarantee it. A fibre with no
participant mass contributes zero source columns on both routes, so the matrix values
agree there for any `N`.

When an external fine population `N` is used, agreement of the matrix values does not
by itself imply agreement of the attached populations. To guarantee agreement of the
full `ContactMatrix` objects, the direct coarse build should also be supplied with the
pushed-forward population `f_*N`.

- With `population=nothing`, the condition holds automatically: `compute_matrix`
  attaches `W` itself as the population, so `λ_J = 1`.
- With an external target population, it becomes a **calibration
  (post-stratification) condition** on the survey weights: weighted participant mass
  must be proportional to the target population within each coarse fibre. The
  proportionality constant may differ between fibres, but the condition must hold in
  every fibre carrying participant mass; supplying `weights=` is not by itself
  sufficient.

When the condition fails, the two routes are generally estimating different quantities
rather than one of them being incorrect, so they need not agree. This behaviour is
pinned by the `"▷ then ↓ versus ▷ at the coarse partition"` testset, and the
sufficiency of the condition is proved in `proofs/ContACTProofs/Survey.lean`.

These results assume the coarse partition **agrees with the map**: every record's
coarse group is the image under `f` of its fine group, and a record is dropped at one
partition exactly when it is dropped at the other. The map inferred from two interval
partitions agrees whenever both read the same survey columns, because it requires the
coarse limits to be a subset of the fine ones and both partitions to start at the same
limit. Explicit maps are not checked, and three kinds the package accepts break it, making the two routes differ
even with `population=nothing`:

- an explicit interval map that sends ages below the coarse partition's first limit
  into a coarse group;
- a projection that marginalises a factor with missing values;
- a categorical merge whose coarse levels never appear in the raw data.

These are pinned by the `"▷ then ↓ needs a coarse partition that agrees with the map"`
testset.

There are two ways to get a coarse partition that agrees:

- `mapped_partition(f)` derives it from the fine one: each record is assigned with the
  fine partition and its group is then sent along `f`. It agrees by construction, and
  keeps exactly the records the fine partition keeps. For the categorical merge above it
  assigns `"a"` and `"b"` to `ab`. For the age × sex projection it drops participants
  with a missing sex, as the fine build does. If those participants should count, give
  sex an explicit unknown level before building the fine matrix.
- `agrees_on(survey, f)` checks an independently built coarse partition on a survey
  and returns a `Bool`. `validate_assignment(survey, f)` throws an error naming the
  first participant or contact row that disagrees. Both check the survey as it is
  now.

Building a mapped partition in two steps gives a partition `==` to building it in one.
A mapped partition is never `==` to an ordinary partition, even one with the same
groups, so a matrix built at `mapped_partition(f)` is not at `f.codomain`'s partition.
To coarsen a matrix built at the fine partition onto it, and so compare or `⊕` the two
routes' results, use `mapped_partition_map(f)`, which is `f` aimed at the mapped
partition.

## Formal Proofs (Lean 4)

The `proofs/` directory contains machine-checked proofs of:

| Property | File | Status |
|----------|------|--------|
| Contact structures (populations with total contacts) form the category of elements of the total-contact pushforward functor, built with Mathlib's construction; its morphisms are exactly the partition maps that push them forward, with no surjectivity, positivity or sign condition | `ContactCat.lean` | ✅ |
| Symmetrisation of total contacts is a natural transformation of the pushforward functor, and induces a functor on contact structures that leaves every map unchanged | `ContactCat.lean` | ✅ |
| Shipped `coarsen` computes the target of the morphism along a map (nonnegative populations; empty groups and non-surjective maps included) | `ContactCat.lean` | ✅ |
| Coarsening along the identity is exact on matrices whose empty groups have zero participant columns, and zeroes those columns otherwise (counterexample) | `ContactCat.lean` | ✅ |
| Symmetrisation commutes with coarsening, for any map and including empty groups, wherever `symmetrise` accepts the input; symmetrising after coarsening accepts strictly more inputs | `ContactCat.lean` | ✅ |
| Coarsening is additive for `⊕` at a fixed population | `ContactCat.lean` | ✅ |
| Refinement constructs a finer structure with a morphism back to the input matrix at the prior's aggregated population, which is the input itself when the prior aggregates exactly | `ContactCat.lean` | ✅ |
| Block lifts with kernels summing to one, the construction `generalize` uses (`⊠` with a `GeneralizedLift`), have a morphism back to their symmetrised base; in `MeanContacts`, coarsening one returns the symmetrised base | `ContactCat.lean` | ✅ |
| Survey totals (weighted contacts and participant mass) built at a coarse partition that agrees with the partition map (each record's coarse group is the image of its fine group, and the same records are dropped) are the pushforward of those built at the fine one, for any weights | `Survey.lean` | ✅ |
| On such a coarse partition, `compute_matrix` then `coarsen` equals `compute_matrix` at the coarse partition when the population is the participant mass (`population=nothing`), for any nonnegative weights | `Survey.lean` | ✅ |
| The same with an external population calibrated within each coarse participant fibre; counterexamples show neither the calibration nor a nonzero calibration constant can be dropped (on one survey, each can give a different matrix) | `Survey.lean` | ✅ |
| Building survey totals (not the matrix) is a functor from the record assignments of a fixed survey, with fixed weights, and the partition maps compatible with them, to contact structures: each compatible map gives a morphism of the totals, and composites go to composites | `Survey.lean` | ✅ |
| The agreement `agrees_on` checks (every participant, and the contacts of participants with a group) suffices for both results above | `Survey.lean` | ✅ |
| Coarsening functoriality (unweighted count model) | `Coarsening.lean` | ✅ |
| Coarsening preserves total contacts (unweighted count model) | `Coarsening.lean` | ✅ |
| **Population-weighted** coarsening composition law (matches `coarsen`); the identity law holds only when no participant group is empty | `Coarsening.lean` | ✅ |
| **Population-weighted** coarsening preserves total contacts | `Coarsening.lean` | ✅ |
| Refinement is a section of coarsening (empty coarse groups must carry no contacts) | `Refinement.lean` | ✅ |
| That section law with no side condition, where no coarse population is zero | `Refinement.lean` | ✅ |
| Refinement preserves total contacts | `Refinement.lean` | ✅ |
| Refinement inherits reciprocity from the coarse matrix | `Refinement.lean` | ✅ |
| Refinement is **not** a left inverse of coarsening (counterexample) | `Refinement.lean` | ✅ |
| Symmetrisation idempotence (positive populations) | `Symmetrisation.lean` | ✅ |
| Symmetrisation reciprocity (positive populations) | `Symmetrisation.lean` | ✅ |
| Symmetrisation idempotence & reciprocity with empty groups (matches `symmetrise`) | `Symmetrisation.lean` | ✅ |
| Additive composition associativity | `Composition.lean` | ✅ |
| Additive composition commutativity | `Composition.lean` | ✅ |
| Stratification = Kronecker product, with Julia linear-index layout | `Stratification.lean` | ✅ |
| Stratification distributes over composition | `Stratification.lean` | ✅ |
| Symmetrisation–composition commutativity (positive populations) | `Commutativity.lean` | ✅ |
| Symmetrisation–stratification commutativity (iff coupling symmetric), when every stratum's population is `c·N` for one constant `c`, as with `stratify`'s default | `Stratification.lean` | ✅ |
| Coarsening a block matrix returns its block totals (`coarsen_block_assembly`, a restatement of coarsening used by the block-lift theorem above and the constrained-lift theorem below, not itself a result about the constrained lift) | `ConstrainedLift.lean` | ✅ |
| Constrained lift (deterministic solver, after alignment, in total contacts) is symmetric, keeps zero source columns zero, and is nonnegative on nonnegative counts; with symmetric source-coarsened totals it returns every aligned marginal and coarsens to those totals (`constrainedLift_spec`) | `ConstrainedLift.lean` | ✅ |
| Eliminating groups from a next-generation matrix in two steps equals eliminating them at once, where both steps are defined (quotient formula, over a field) | `Elimination.lean` | ✅ |
| Given that the first elimination is defined, the second is defined exactly when the joint one is (over a field) | `Elimination.lean` | ✅ |
| Relabelling the groups commutes with elimination, so the order in which groups are listed does not matter | `Elimination.lean` | ✅ |
| Reprojection reciprocity at the target population (incl. empty groups) | `Reprojection.lean` | ✅ |
| Reprojection preserves the grand total of contacts at the target population, summed over all pairs (incl. empty groups) | `Reprojection.lean` | ✅ |
| Reprojection is the identity on matrices already reciprocal at the target | `Reprojection.lean` | ✅ |
| Reprojection is not functorial in the population (counterexample) | `Reprojection.lean` | ✅ |
| Population transport identity & composition, for every matrix (positive populations) | `PopulationTransport.lean` | ✅ |
| Population transport preserves total contacts entrywise (positive target) | `PopulationTransport.lean` | ✅ |
| Population transport preserves reciprocity when the source already has it | `PopulationTransport.lean` | ✅ |
| Population transport is invertible (round trip), for every matrix (positive populations) | `PopulationTransport.lean` | ✅ |
| Population transport commutes with population-weighted coarsening, for any fibre map (nonnegative populations) | `PopulationTransport.lean` | ✅ |
| That commutation genuinely needs a nonzero target population (counterexample) | `PopulationTransport.lean` | ✅ |
| Row/column population rescalings form a groupoid — identity, composition, and inverses where the scalings are nonzero — with the three representations among its objects | `UnitSemantics.lean` | ✅ |
| Conjugating an operation by the representation isomorphisms makes it natural by construction, with no hypothesis on the operation | `UnitSemantics.lean` | ✅ |
| Symmetrisation is natural with respect to the representation isomorphisms | `UnitSemantics.lean` | ✅ |
| Symmetrisation that ignores the input tag is **not** natural (counterexample) | `UnitSemantics.lean` | ✅ |
| Symmetrisation in `ContactCounts` and `PerCapitaRate` is plain averaging | `UnitSemantics.lean` | ✅ |
| Where the effective population is 1 — `ContactCounts` and `PerCapitaRate` — reciprocity is plain matrix symmetry | `UnitSemantics.lean` | ✅ |
| Reciprocal *proportionate* activity lift: build/coarsen equivariance, for any fibre map (nonnegative populations) | `Coarsening.lean` | ✅ |

The equivariance row above is specific to the reciprocal proportionate lift. ContACT's
other two activity kernels, assortative and disassortative, allocate contacts by walking
activity strata in order, and commute with coarsening only when each coarse group is a
contiguous run of fine strata. Merging non-adjacent strata changes the result by O(1) in
mean-contacts units — a documented limitation pinned by regression test rather than a
proof. Ordinary use, merging adjacent strata of an ordered activity partition, satisfies
the condition automatically.

The elimination rows hold over any field, where elimination is defined when `1 - K_ee`
is invertible. `eliminate_groups` defines it on a narrower domain, where the spectral
radius of the eliminated block `K_ee` is below 1, so the two routes agree wherever both
are computed. That they are defined on the same matrices there rests on M-matrix
theory, and is pinned by a regression test rather than a proof.

The weighted-coarsening and empty-group theorems model the exact arithmetic the
Julia code runs (population-weighted averaging and the zero-population branch),
not only the simplified count-space model; the count-space theorems are retained
because the weighted results are built on top of them.

The population-transport theorems are equalities in ℝ. In floating point,
`transport_population`'s identity law is bitwise exact — a column whose population
is unchanged is copied rather than rescaled, since `M·N/N` is not the identity in
Float64 — while composition, invertibility and total-contact preservation agree to
roundoff, about one ulp. Its Julia domain is also narrower than the theorems':
a zero source population is admitted only when that group's **participant column** is
zero. Its row may be nonzero, and which axis is guarded matters — the corresponding
guards elsewhere in the package check different axes.

The `ContactCat.lean` rows are stated in total contacts, where a contact structure is a
set of groups, their populations, and the total contacts `M[i,j]·N_j` between them. A
mean-contacts matrix represents its structure faithfully when every participant group
with no population has a zero column. This holds whenever all populations are positive,
and for every output of `coarsen`. On other matrices, coarsening along the identity
zeroes those columns.

Build proofs with:
```bash
cd proofs && lake build
```

## Automatic Differentiation

The epidemic quantities computed from a contact matrix can be differentiated with
[ForwardDiff](https://github.com/JuliaDiff/ForwardDiff.jl),
[ReverseDiff](https://github.com/JuliaDiff/ReverseDiff.jl) (with or without a compiled tape), 
[Mooncake](https://github.com/chalk-lab/Mooncake.jl) and
[Enzyme](https://github.com/EnzymeAD/Enzyme.jl) (forward and reverse mode). 
The derivative rules are package extensions: they load when the AD package is loaded, and ContACT itself depends on none of them.

```julia
using ContACT, ForwardDiff

cm = ↔(ContactMatrix([2.0 1.0 0.5; 1.0 3.0 1.0; 0.5 1.0 1.5], AgePartition([0, 18, 65]),
                     [1000.0, 3000.0, 500.0]))

# R₀ is linear in transmissibility, so this derivative is R₀ at transmissibility 1.
ForwardDiff.derivative(β -> basic_reproduction_number(cm; transmissibility=β), 0.3)
```

These derivatives are tested on every backend listed above:

| Quantity | Differentiated with respect to |
|----------|--------------------------------|
| `basic_reproduction_number` (R₀) | `transmissibility` |
| `type_reproduction_number` | `transmissibility` |
| `control_effort` | `transmissibility` |
| `eliminate_groups`, `reduce_onto` | the entries of the next-generation matrix |
| `solve_final_size_vector` | the next-generation matrix and the population fractions |
| `final_size_bounds` | the next-generation matrix |
| `total_final_size_bounds` | the next-generation matrix and the population fractions |
| `epidemic_uncertainty` | `transmissibility` |
| `basic_reproduction_number` of `↔(cm)` | the entries of the contact matrix `cm` |
| `coarsen` (`↓`), in `MeanContacts` and `ContactCounts` | the entries of the contact matrix, and its population, including a population that reaches zero from above while its group's contact column stays zero |
| `refine` (`↑`), in `MeanContacts` and `ContactCounts` | the entries of the coarse matrix, and the split of the fine population |
| `transport_population`, in all three representations | the target population, including at the source population itself |
| `proportionate_mixing` | the activity vector and the population |

The last five rows differentiate through building the `ContactMatrix`. With Enzyme
this needs runtime activity when the partition holds floating-point data, such as an
`AgePartition`'s age limits or a `CategoricalPartition` with numeric levels, because the
`ContactMatrix` keeps that fixed data next to the values being differentiated.
Coarsening over a `CategoricalPartition` with string levels needs no setting. Use
`Enzyme.set_runtime_activity(Enzyme.Reverse)` (or `Enzyme.Forward`) as the mode, for
example `AutoEnzyme(mode=Enzyme.set_runtime_activity(Enzyme.Reverse))` with
DifferentiationInterface. The other rows need no setting.

A compiled ReverseDiff tape through these operations is valid only while the same groups
have zero population as when the tape was recorded. The tape replays the branch it
recorded. Through `coarsen`, the fine groups of a coarse group that was empty then get a
zero derivative. A matrix not in `MeanContacts` is converted first, so the same applies
to a fine group that was empty then, even when its coarse group was not.

At a population of exactly zero, `coarsen` takes its empty-group branch, which gives the
group a weight of zero. That is the one-sided derivative only when the group's contact
column is held at zero as its population reaches zero. If the column vanishes together
with the population, as in a one-group matrix `M = [t;;]` with population `[t]`, the
coarsened value is `t` for `t > 0` with right derivative 1, but AD returns 0 at `t = 0`.

Open composition, from `OpenContactMatrix` through `oapply` to reading the composite
back with `ContactMatrix`, can be differentiated with ForwardDiff and ReverseDiff
(with or without a compiled tape), with respect to the entries and populations of its
parts. Parts holding different number types, such as a differentiated one and a
constant one, can be glued. A population glued across two parts must be differentiated
in both or in neither. If it is differentiated in only one, ForwardDiff rejects the
composite, because the two populations differ in their derivatives. ReverseDiff
compares values only, so it accepts the composite, and the derivative then depends on
which part the glued population is read from. Mooncake and Enzyme cannot differentiate
open composition, because the gluing runs through Catlab's colimit code.

R₀ and the type-reproduction number are spectral radii of a next-generation matrix `K`, not of the contact matrix. The spectral radius `ρ` of the contact matrix in the operator table is proportional to R₀, with `R₀ = transmissibility / recovery_rate · ρ`.

These derivatives exist only where the dominant eigenvalue of `K` is real, positive and not repeated. Elsewhere ContACT throws an `ArgumentError` rather than return a wrong derivative.

The final sizes have no derivative at the epidemic threshold, where R₀ is exactly 1. Only first derivatives are supported.

## Installation

ContACT is not yet on the General registry, so install it from the repository:

```julia
using Pkg
Pkg.add(url="https://github.com/epirecipes/ContACT.jl")
```

## Dependencies

- [Catlab.jl](https://github.com/AlgebraicJulia/Catlab.jl) — categorical algebra (FinFunctions for partition maps)
- [DataFrames.jl](https://github.com/JuliaData/DataFrames.jl) — survey data handling
- [LinearAlgebra](https://docs.julialang.org/en/v1/stdlib/LinearAlgebra/) — matrix operations
- [Random](https://docs.julialang.org/en/v1/stdlib/Random/) — sampling and MCMC over constrained lifts

## Related Packages

- [socialmixr](https://github.com/epiforecasts/socialmixr) (R) — the original contact matrix toolkit
- [CategoricalPopulationDynamics.jl](https://github.com/ecorecipes/CategoricalPopulationDynamics.jl) — categorical population models (shares coarsening/stratification machinery)
