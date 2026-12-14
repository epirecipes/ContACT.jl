# ContACT.jl

*Applied category theory for structured contact matrices.*

## Overview

ContACT.jl provides a category-theoretic framework for constructing,
manipulating, and composing contact matrices over arbitrary finite survey
partitions: age bands, sex, region, occupation, risk groups, or products such as
age × sex. Built on [Catlab.jl](https://github.com/AlgebraicJulia/Catlab.jl), it
provides formal guarantees (functoriality, idempotence, associativity) verified
both in tests and companion Lean 4 proofs.

## Algebraic Operators

All core operations have Unicode operators (type LaTeX name + TAB in the REPL):

| Operator | Input | Category-theoretic role |
|----------|-------|------------------------|
| `⊕` | `\oplus` | Commutative monoid at fixed partition, population, and semantics |
| `⊗` | `\otimes` | Kronecker stratification (bilinear) |
| `↓` | `\downarrow` | Population-weighted pushforward (coarsening) |
| `↑` | `\uparrow` | Population-based refinement (section of coarsening) |
| `⤊` | `\Uuparrow` | Activity refinement / hidden-stratum lift |
| `⊠` | `\boxtimes` | Generalized product lift (section of product coarsening for `GeneralizedLift`) |
| `▷` | `\triangleright` | Survey-to-matrix construction |
| `∘` | `\circ` | Partition-map composition |
| `↔` | `\leftrightarrow` | Reciprocity projection (symmetrisation) |
| `ρ` | `\rho` | Spectral radius (R₀ proxy) |

## Quick Example

```@example quickstart
using ContACT
using LinearAlgebra

# Define age groups and a contact matrix
partition = AgePartition([0, 18, 65])
pop = [1000.0, 3000.0, 500.0]
M = [2.0 1.0 0.5;
     1.0 3.0 1.0;
     0.5 1.0 1.5]
cm = ContactMatrix(M, partition, pop)
```

```@example quickstart
# Categorical partitions use symbols already present in survey tables
sex = CategoricalPartition(:sex;
    participant_col=:part_sex,
    contact_col=:cnt_sex,
    levels=["F", "M"],
    labels=["female", "male"],
)
group_labels(sex)
```

```@example quickstart
# Coarsen via ↓ (population-weighted pushforward)
cm_coarse = cm ↓ AgePartition([0, 18])
matrix(cm_coarse)
```

```@example quickstart
# Compose maps with ∘, verify functoriality
fine = AgePartition([0, 18, 45, 65])
M4 = [2.0 1.0 0.5 0.2; 1.0 3.0 1.0 0.3; 0.5 1.0 2.5 0.8; 0.2 0.3 0.8 1.5]
pop4 = [1000.0, 2000.0, 1500.0, 500.0]
cm4 = ContactMatrix(M4, fine, pop4)

f = AgeMap(fine, partition)       # fine → 3 groups
g = AgeMap(partition, AgePartition([0, 18]))  # 3 → 2 groups
h = g ∘ f                        # composed: fine → 2 groups

# Functoriality: matrix(cm ↓ (g ∘ f)) ≈ matrix((cm ↓ f) ↓ g)
println("Functorial: $(matrix(cm4 ↓ h) ≈ matrix((cm4 ↓ f) ↓ g))")
```

```@example quickstart
# Symmetrise via ↔ (reciprocity projection)
cm_reciprocal = ↔(cm)
matrix(cm_reciprocal)
```

```@example quickstart
# Activity refinement uses respondent activity to lift a reciprocal matrix
# to partition × activity. Here `survey` would be a ContactSurvey over `partition`.
println("Activity lift operator: \\Uuparrow<TAB> gives ⤊")
```

```@example quickstart
# Generalized lifts construct age × SES/contact matrices from assumptions.
println("Generalized lift operator: \\boxtimes<TAB> gives ⊠")
```

```@example quickstart
# Spectral radius ρ — proportional to R₀
println("ρ(M) = $(round(ρ(cm); digits=2))")
```

## Automatic Differentiation

The epidemic quantities computed from a contact matrix can be differentiated with
[ForwardDiff](https://github.com/JuliaDiff/ForwardDiff.jl),
[ReverseDiff](https://github.com/JuliaDiff/ReverseDiff.jl) (with or without a compiled
tape), [Mooncake](https://github.com/chalk-lab/Mooncake.jl) and
[Enzyme](https://github.com/EnzymeAD/Enzyme.jl) (forward and reverse mode). The
derivative rules are package extensions: they load when the AD package is loaded, and
ContACT itself depends on none of them.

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

The last four rows differentiate through building the `ContactMatrix`. With Enzyme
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

R₀ and the type-reproduction number are spectral radii of a next-generation matrix
`K`, not of the contact matrix. The spectral radius `ρ` of the contact matrix in the
operator table is proportional to R₀, with `R₀ = transmissibility / recovery_rate · ρ`.

Both derivatives come from one rule for the spectral radius of `K`, which
differentiates its dominant eigenvalue `λ`: the derivative is `vᵀ dK u`, where `u` and
`v` are the right and left eigenvectors of `λ` scaled so that `vᵀu = 1`. This
derivative exists only when `λ` is real, positive and not repeated. Elsewhere the rule throws
an `ArgumentError` rather than return a wrong derivative.

The final sizes are found by iteration, and their derivatives come from one Newton step
taken from the solution, which gives the derivative of the implicit function theorem.
They have no derivative at the epidemic threshold, where R₀ is exactly 1. Only first
derivatives are supported.

## Installation

```julia
using Pkg
Pkg.add(url="https://github.com/epirecipes/ContACT.jl")
```

## Contents

```@contents
Pages = [
    "tutorials/getting_started.md",
    "tutorials/composition.md",
    "tutorials/categorical.md",
    "vignettes/04-generalized-contact-matrices/index.md",
    "api/types.md",
    "api/survey.md",
    "api/operations.md",
    "api/schemas.md",
]
```
