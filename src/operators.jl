"""
Unicode operators for ContACT.jl.

These provide a concise algebraic syntax for contact matrix operations.
Type the LaTeX name followed by TAB in the Julia REPL to enter these:

| Operator | LaTeX | Operation | Example |
|----------|-------|-----------|---------|
| `⊕` | `\\oplus` | Additive composition | `cm_home ⊕ cm_work` |
| `⊗` | `\\otimes` | Stratification (Kronecker) | `cm ⊗ coupling` |
| `↓` | `\\downarrow` | Coarsening | `cm ↓ coarse` |
| `↑` | `\\uparrow` | Refinement | `cm ↑ prior` |
| `⤊` | `\\Uuparrow` | Activity refinement | `cm ⤊ ActivityRefinement(survey)` |
| `⊠` | `\\boxtimes` | Generalized product lift | `cm ⊠ GeneralizedLift(ses; distribution=p)` |
| `▷` | `\\triangleright` | Survey-to-matrix construction | `survey ▷ partition` |
| `∘` | `\\circ` | Map composition | `g ∘ f` |
| `↔` | `\\leftrightarrow` | Symmetrisation/reciprocity | `↔(cm)` |
| `ρ` | `\\rho` | Spectral radius | `ρ(cm)` |
"""

# ═══════════════════════════════════════════════════════════════════════════════
# Additive composition: ⊕
# ═══════════════════════════════════════════════════════════════════════════════

"""
    a ⊕ b

Additive composition of contact matrices (commutative monoid). Type `\\oplus<TAB>`.

Entrywise addition at a fixed partition, population and unit semantics, with the zero
matrix as identity: `(ContactMat, ⊕, 𝟎)` is a commutative monoid. It is not a
coproduct — there are no injections and no universal property.

# Properties (proven in Lean)
- Associativity: `matrix((A ⊕ B) ⊕ C) ≈ matrix(A ⊕ (B ⊕ C))`
- Commutativity: `matrix(A ⊕ B) == matrix(B ⊕ A)`
- Identity: `matrix(A ⊕ 𝟎) == matrix(A)`

All three are exact in real arithmetic. In floating point, commutativity and identity
also hold bit for bit, but associativity does not: regrouping a sum of floats changes
where it rounds, so that one is asserted with `≈`.

# Example
```julia
cm_total = cm_home ⊕ cm_work ⊕ cm_school ⊕ cm_other
```
"""
⊕(a::ContactMatrix, b::ContactMatrix) = compose_matrices(a, b)

# ═══════════════════════════════════════════════════════════════════════════════
# Stratification (Kronecker product): ⊗
# ═══════════════════════════════════════════════════════════════════════════════

"""
    cm ⊗ coupling

Stratify a contact matrix by a coupling matrix (Kronecker product). Type `\\otimes<TAB>`.

Creates a block-structured matrix where local age contacts are modulated by
inter-stratum coupling: `M_spatial = coupling ⊗ M_local`.

# Example
```julia
coupling = [0.8 0.2; 0.2 0.8]
cm_spatial = cm ⊗ coupling   # 2 regions × n ages
```
"""
⊗(cm::ContactMatrix, coupling::AbstractMatrix) = stratify(cm, coupling)

# ═══════════════════════════════════════════════════════════════════════════════
# Coarsening (population-weighted pushforward): ↓
# ═══════════════════════════════════════════════════════════════════════════════

"""
    cm ↓ coarse_partition
    cm ↓ f::PartitionMap

Coarsen a contact matrix along a partition map. Type `\\downarrow<TAB>`.

Total contacts are pushed forward along the fibres of the map and the result is
divided by the coarse population, so total contacts are preserved. The map need not
be surjective; a coarse group hit by no fine group is empty and carries no contacts.
Satisfies functoriality (proven in Lean):

    `matrix(cm ↓ (g ∘ f)) ≈ matrix((cm ↓ f) ↓ g)`

Exact in real arithmetic; in floating point the one-step and two-step routes group
the population weights differently and so agree to about the input's floating-point precision (15 significant
digits in `Float64`).

# Example
```julia
cm_coarse = cm ↓ AgePartition([0, 18, 65])
cm_coarse = cm ↓ PartitionMap(fine, coarse)
```
"""
↓(cm::ContactMatrix, coarse::AbstractPartition) = coarsen(cm, coarse)
↓(cm::ContactMatrix, f::PartitionMap) = coarsen(cm, f)

# ═══════════════════════════════════════════════════════════════════════════════
# Refinement (parameterised disaggregation): ↑
# ═══════════════════════════════════════════════════════════════════════════════

"""
    RefinementPrior(partition, population)

Packages a target fine partition with the distributional prior (population per group)
needed for proportional refinement. Use with the `↑` operator.

# Example
```julia
prior = RefinementPrior(AgePartition([0, 5, 18, 65]), [800, 1200, 3000, 500])
cm_fine = cm ↑ prior
```
"""
struct RefinementPrior
    partition::AbstractPartition
    population::Vector{Float64}

    function RefinementPrior(partition::AbstractPartition, population::AbstractVector{<:Real})
        n_groups(partition) == length(population) || throw(DimensionMismatch(
            "partition has $(n_groups(partition)) groups but population has $(length(population)) entries"))
        all(x -> isfinite(x) && x >= 0, population) ||
            throw(ArgumentError("population entries must be finite and non-negative"))
        new(partition, Float64.(population))
    end
end

"""
    cm ↑ prior::RefinementPrior
    cm ↑ spec::ActivityRefinement
    cm ↑ spec::GeneralizedLift
    cm ↑ spec::ConstrainedGeneralizedLift

Refine a coarse contact matrix to a finer partition. Type `\\uparrow<TAB>`.

Unlike coarsening (which is canonical), refinement requires auxiliary assumptions
encoded in a `RefinementPrior`. It is a section of `↓` rather than an inverse:
`(cm ↑ prior) ↓ f` recovers `cm`'s matrix, while `(cm ↓ f) ↑ prior` does not.

When the right-hand side is an `ActivityRefinement`, this performs the
Britton-Ball style activity lift. Use `⤊` for a visually distinct alias.
When the right-hand side is a `GeneralizedLift` or `ConstrainedGeneralizedLift`,
this performs a product lift. Use `⊠` for a visually distinct alias.

# Example
```julia
prior = RefinementPrior(AgePartition([0, 5, 18, 65]), fine_pop)
cm_fine = cm ↑ prior
```
"""
↑(cm::ContactMatrix, prior::RefinementPrior) = refine(cm, prior.partition, prior.population)
↑(cm::ContactMatrix, spec::ActivityRefinement) = activity_refine(cm, spec)
↑(cm::ContactMatrix, spec::GeneralizedLift) = generalize(cm, spec)
↑(cm::ContactMatrix, spec::ConstrainedGeneralizedLift) = constrained_generalize(cm, spec)
↑(cm::ContactMatrix, pspec::ParameterizedConstrainedLift) = constrained_generalize(cm, pspec)

"""
    cm ⤊ spec::ActivityRefinement

Refine a reciprocal contact matrix by respondent activity strata. Type
`\\Uuparrow<TAB>`.

The double upward arrow denotes a lift to the product partition
`cm.partition × activity`, with the activity coupling specified by `spec`.

# Example
```julia
spec = ActivityRefinement(survey; n=2, mixing=:proportionate)
cm_activity = ↔(cm) ⤊ spec
```
"""
⤊(cm::ContactMatrix, spec::ActivityRefinement) = activity_refine(cm, spec)

"""
    cm ⊠ spec::Union{GeneralizedLift,ConstrainedGeneralizedLift,ParameterizedConstrainedLift}

Lift a contact matrix to a generalized product partition. Type
`\\boxtimes<TAB>`.

The boxed product arrow denotes a lift from `P` to `P × Q`, chosen by a mixing
assumption. A `GeneralizedLift` splits each block of base total contacts by a mixing
kernel; the constrained lifts split it to match a source-stratified intermediate matrix.

Coarsening the result along the projection `P × Q → P` returns the symmetrised base
matrix, which is `cm` itself when `cm` is exactly reciprocal, together with `cm`'s
population. So on a reciprocal base a `GeneralizedLift` is a section of product
coarsening. This holds to roundoff in floating point. The constrained lifts reject a
positive base total that the intermediate matrix never observes (see
[`align_source_stratified_matrix`](@ref)). See [`generalize`](@ref) and [`constrained_generalize`](@ref) for the inputs each lift
accepts.

# Example
```julia
ses = CategoricalPartition(:ses; levels=["low", "middle", "high"])
spec = GeneralizedLift(ses; distribution=[0.35, 0.45, 0.20])
G = cm ⊠ spec
```
"""
⊠(cm::ContactMatrix, spec::GeneralizedLift) = generalize(cm, spec)
⊠(cm::ContactMatrix, spec::ConstrainedGeneralizedLift) = constrained_generalize(cm, spec)
⊠(cm::ContactMatrix, pspec::ParameterizedConstrainedLift) = constrained_generalize(cm, pspec)

# ═══════════════════════════════════════════════════════════════════════════════
# Survey-to-matrix construction: ▷
# ═══════════════════════════════════════════════════════════════════════════════

"""
    survey ▷ partition

Build a contact matrix from a survey. Type `\\triangleright<TAB>`.

Shorthand for `compute_matrix(survey, partition)`, which normalises the survey's
weighted contact counts by weighted participant mass. Use `compute_matrix` directly
for the full API with population and weights, and see its docstring for when building
at a fine partition and then coarsening agrees with building at the coarse one.

# Example
```julia
cm = survey ▷ partition
```
"""
▷(survey::ContactSurvey, partition::AbstractPartition) = compute_matrix(survey, partition)

# ═══════════════════════════════════════════════════════════════════════════════
# PartitionMap composition: ∘
# ═══════════════════════════════════════════════════════════════════════════════

"""
    g ∘ f

Compose partition maps (right-to-left, standard mathematical convention).
Type `\\circ<TAB>`.

Given `f: A → B` and `g: B → C`, yields `g ∘ f: A → C`.
Satisfies functoriality (proven in Lean):

    `coarsen(cm, g ∘ f) ≈ coarsen(coarsen(cm, f), g)`

Exact in real arithmetic; in floating point the one-step and two-step routes group
the population weights differently and so agree to about the input's floating-point precision (15 significant
digits in `Float64`).

# Example
```julia
f = AgeMap(fine, medium)      # fine → medium
g = AgeMap(medium, coarse)    # medium → coarse
h = g ∘ f                     # fine → coarse (composed)
```
"""
function Base.:∘(g::PartitionMap, f::PartitionMap)
    same_partition(f.codomain, g.domain) || throw(ArgumentError(
        "Cannot compose: f codomain does not match g domain"))
    # Compose the underlying FinFunctions
    f_assignments = _assignments(f)
    g_assignments = _assignments(g)
    composed = [g_assignments[f_assignments[i]] for i in eachindex(f_assignments)]
    PartitionMap(f.domain, g.codomain, composed)
end

# ═══════════════════════════════════════════════════════════════════════════════
# Symmetrisation / reciprocity: ↔
# ═══════════════════════════════════════════════════════════════════════════════

"""
    ↔(cm)

Symmetrise a contact matrix by enforcing reciprocal total contacts.
Type `\\leftrightarrow<TAB>`.

The arrow denotes bidirectional balance:

    `matrix(↔(cm))[i,j] * N[j] ≈ matrix(↔(cm))[j,i] * N[i]`

Exact in real arithmetic; in floating point the two sides divide by different
populations and so agree to about the input's floating-point precision (15 significant
digits in `Float64`).

This is a prefix operator alias for `symmetrise(cm)`.

# Example
```julia
cm_reciprocal = ↔(cm)
```
"""
↔(cm::ContactMatrix) = symmetrise(cm)

# ═══════════════════════════════════════════════════════════════════════════════
# Spectral radius: ρ
# ═══════════════════════════════════════════════════════════════════════════════

"""
    ρ(cm)

Spectral radius (dominant eigenvalue) of a contact matrix. Type `\\rho<TAB>`.

In epidemiology, `ρ(M)` is proportional to R₀ for frequency-dependent
transmission: R₀ = β/γ · ρ(M).

# Example
```julia
ρ(cm_total)           # basic reproductive ratio proxy
ρ(cm_lockdown) / ρ(cm_total)  # relative reduction
```
"""
ρ(cm::ContactMatrix) = spectral_radius(cm)
