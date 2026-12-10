# Matrix Operations

## Unicode Operators

ContACT.jl provides a concise algebraic syntax via Unicode operators.
Type the LaTeX name followed by TAB in the Julia REPL:

| Operator | Input | Operation |
|----------|-------|-----------|
| `⊕` | `\oplus<TAB>` | Additive composition |
| `⊗` | `\otimes<TAB>` | Stratification (Kronecker) |
| `↓` | `\downarrow<TAB>` | Coarsening (population-weighted pushforward) |
| `↑` | `\uparrow<TAB>` | Population-based refinement |
| `⤊` | `\Uuparrow<TAB>` | Activity refinement / hidden-stratum lift |
| `⊠` | `\boxtimes<TAB>` | Generalized product lift |
| `▷` | `\triangleright<TAB>` | Survey-to-matrix construction |
| `∘` | `\circ<TAB>` | Partition map composition |
| `↔` | `\leftrightarrow<TAB>` | Symmetrisation / reciprocity |
| `ρ` | `\rho<TAB>` | Spectral radius |

```@docs
⊕
⊗
↓
↑
⤊
⊠
▷
↔
ρ
RefinementPrior
```

## Map Composition

```@docs
Base.:∘(::PartitionMap, ::PartitionMap)
```

## Coarsening & Refinement

```@docs
PartitionMap
AgeMap
coarsen
refine
```

## Coarse Partitions for Survey Construction

```@docs
MappedPartition
mapped_partition
mapped_partition_map
partition_map
agrees_on
validate_assignment
same_assignment
```

## Activity Refinement

```@docs
ActivityRefinement
ActivityMixingKernel
AssortativeMixing
DisassortativeMixing
ProportionateMixing
activity_partition
activity_mixing_plan
activity_refine
proportionate_mixing
```

## Generalized Contact Matrices

```@docs
GeneralizedLift
GeneralizedMixingKernel
RandomMixing
BlockMixing
AssortativeDimensionMixing
product_population
generalize
generalized_lift
```

## Partial-Data Reconstruction

```@docs
SourceStratifiedContactMatrix
target_partition
source_partition
n_target_groups
n_source_groups
target_group_labels
source_group_labels
compute_source_stratified_matrix
source_total_contacts
coarsen_sources
align_source_stratified_matrix
ConstrainedGeneralizedLift
full_partition
intermediate_matrix
source_map
structural_zeros
constrained_generalize
BlockAssortativityParams
ParameterizedConstrainedLift
is_feasible
sample_constrained_lifts
QParameterSpace
sample_perblock_lifts
mcmc_constrained_lifts
MCMCResult
```

## Composition

```@docs
compose_matrices
```

## Stratification

```@docs
stratify
stratify_coarsen
stratified_partition
```

## Symmetrisation

```@docs
symmetrise
```

## Reprojection

```@docs
reproject
```

## Population transport

```@docs
transport_population
```

## Unit semantics

`ContactCounts`, `MeanContacts` and `PerCapitaRate` are three representations of one
underlying object — total contacts `T[i,j] = M[i,j]·N_j`, rescaled by populations
along the contactee (row) and participant (column) indices. Conversions dispatch on
the semantics the matrix actually carries, and `symmetrise` is natural with respect
to them.

The naturality and functoriality laws on this page are exact in real arithmetic, and
most are machine-checked in Lean — the README's proofs table lists which. In floating
point the two routes reach the same quantity through different orders of
multiplication and division, so their entries agree to about the input's floating-point precision (15 significant
digits in `Float64`)
rather than bit for bit. Julia's `≈` is much looser than that, accepting a relative
difference of roughly 8 significant digits, which is why these laws are written with
`≈` and why a discrepancy anywhere near that tolerance indicates a bug rather than
rounding.

`ContactMatrix` also defines no `==` of its own, so Julia compares the wrapped arrays
by identity: two matrices with identical contents are `!=` regardless of arithmetic.
Assert these laws on `matrix(...)` and `population(...)`, not on the matrices
themselves.

```@docs
population_exponents
reinterpret_units
to_mean_contacts
to_per_capita
to_counts
```

## Utilities

```@docs
spectral_radius
next_generation_matrix
basic_reproduction_number
calibrate_transmissibility
R0
R₀
marginal_matrix
assortativity_index
eliminate_groups
kept_inclusion
reduce_onto
type_reproduction_number
control_threshold
control_effort
```

## Epidemic Bounds

Functions implementing R₀ and final-size bounds from partial NGM information
(Britton, Poletti, Scarpa & Pellis, 2025).

```@docs
EpidemicBounds
r0_bounds
r0_bounds_detailed_balance
final_size_bounds
total_final_size_bounds
solve_final_size_scalar
solve_final_size_ext
solve_final_size_vector
epidemic_uncertainty
```
