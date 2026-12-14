"""
Coarsening: pushforward of contact matrices along finite partition maps.

Coarsening aggregates fine groups along a partition map f: Fine → Coarse while
preserving contact totals. In MeanContacts it converts each source column to total
contacts using the fine-group population, sums those totals over the corresponding
target and source fibres, and divides by the aggregated source population to recover
mean contacts at the coarse resolution. The map need not be surjective.

Equivalently, writing C[i,j] = M[i,j]·N_j for total contacts:

    C'[I,J] = Σ_{f(i)=I, f(j)=J} C[i,j]
    N'[J]   = Σ_{f(j)=J} N_j
    M'[I,J] = C'[I,J] / N'[J]

The categorical core is therefore the pushforward of populations and total contacts
along the partition map, and the population-weighted averaging formula is its
representation in MeanContacts. That differs from an ordinary left Kan extension of
the MeanContacts matrix itself, which would first form fibrewise coproducts rather
than the normalised scalar matrix returned here.

The key property (proven in Lean): coarsen(g ∘ f) = coarsen(g) ∘ coarsen(f)
"""

"""
    PartitionMap

A morphism between partitions of the same semantic dimension. It maps each group
in the domain partition to a group in the codomain partition and wraps a Catlab
`FinFunction`.

`AgeMap` is a compatibility alias for `PartitionMap{:age}`.

# Example
```julia
fine = AgePartition([0, 5, 10, 15, 20, 65])
coarse = AgePartition([0, 15, 65])
f = PartitionMap(fine, coarse, [1, 1, 1, 2, 2, 3])
```
"""
struct PartitionMap{D,E,P<:AbstractPartition{D},Q<:AbstractPartition{E}}
    domain::P
    codomain::Q
    mapping::FinFunction
end

# Assignments of a partition map as a `Vector{Int}`, for use in loops. This helper fixes
# the type so those loops run faster.
# `f.mapping` is a `FinFunction`, whose data is untyped, so loops indexing `collect(f.mapping)`
# give the same results but run more slowly and allocate more memory.
_assignments(f::PartitionMap) = convert(Vector{Int}, collect(f.mapping))::Vector{Int}

function _partition_map(domain::P, codomain::Q,
                        assignments::AbstractVector{Int}) where {D,E,P<:AbstractPartition{D},Q<:AbstractPartition{E}}
    n_domain = n_groups(domain)
    n_codomain = n_groups(codomain)
    length(assignments) == n_domain || throw(ArgumentError(
        "assignments length $(length(assignments)) ≠ domain groups $n_domain"))
    all(1 .<= assignments .<= n_codomain) || throw(ArgumentError(
        "all assignments must be in 1:$n_codomain"))
    # `collect` copies, so a caller who later changes `assignments` cannot change the map.
    PartitionMap{D,E,P,Q}(domain, codomain, FinFunction(collect(Int, assignments), n_codomain))
end

# Two maps are equal when they have equal domains and codomains and send every group to
# the same group. Without this, `==` would compare the stored `FinFunction`s by identity.
Base.:(==)(f::PartitionMap, g::PartitionMap) =
    f.domain == g.domain && f.codomain == g.codomain && _assignments(f) == _assignments(g)
Base.hash(f::PartitionMap, h::UInt) =
    hash((f.domain, f.codomain, _assignments(f)), hash(:PartitionMap, h))

function PartitionMap{D,E}(domain::P, codomain::Q,
                           assignments::AbstractVector{Int}) where {D,E,P<:AbstractPartition{D},Q<:AbstractPartition{E}}
    _partition_map(domain, codomain, assignments)
end

PartitionMap(domain::AbstractPartition{D}, codomain::AbstractPartition{E},
             assignments::AbstractVector{Int}) where {D,E} =
    _partition_map(domain, codomain, assignments)

"""
    AgeMap

Compatibility alias for `PartitionMap{:age}`.
"""
const AgeMap = PartitionMap{:age,:age}

AgeMap(domain::AgePartition, codomain::AgePartition) = PartitionMap(domain, codomain)
AgeMap(domain::AgePartition, codomain::AgePartition, assignments::AbstractVector{Int}) =
    _partition_map(domain, codomain, assignments)

"""
    PartitionMap(fine::IntervalPartition, coarse::IntervalPartition)

Construct the partition map between two interval partitions that cover the same
range, so that each fine interval lies inside exactly one coarse interval. The
coarse limits must be a subset of the fine limits, and both partitions must start at
the same limit. The last interval of each partition has no upper end.

A coarse partition that starts above the fine one is rejected: the fine intervals
below its first limit lie in no coarse interval. To merge them into the first coarse
group anyway, pass the assignments explicitly, for example
`PartitionMap(AgePartition([0, 5, 18]), AgePartition([5, 18]), [1, 1, 2])`. The
coarse labels then no longer describe the ages in each group; see
[`mapped_partition`](@ref).
"""
function PartitionMap{D}(fine::IntervalPartition{D}, coarse::IntervalPartition{D}) where {D}
    fine_lims = age_limits(fine)
    coarse_lims = age_limits(coarse)
    all(l ∈ fine_lims for l in coarse_lims) || throw(ArgumentError(
        "coarse interval limits must be a subset of fine interval limits"))
    first(coarse_lims) == first(fine_lims) || throw(ArgumentError(
        "coarse partition starts at $(first(coarse_lims)) but the fine partition starts at " *
        "$(first(fine_lims)): the fine intervals below $(first(coarse_lims)) lie in no " *
        "coarse interval. Pass the assignments explicitly to merge them into a coarse group"))

    assignments = Int[]
    coarse_idx = 1
    for (i, l) in enumerate(fine_lims)
        if coarse_idx < length(coarse_lims) && i > 1 && l >= coarse_lims[coarse_idx + 1]
            coarse_idx += 1
        end
        push!(assignments, coarse_idx)
    end
    PartitionMap{D,D}(fine, coarse, assignments)
end

PartitionMap(fine::IntervalPartition{D}, coarse::IntervalPartition{D}) where {D} =
    PartitionMap{D}(fine, coarse)

"""
    PartitionMap(domain::CategoricalPartition, codomain::CategoricalPartition, map)

Construct a categorical coarsening map from a dictionary mapping domain levels to
codomain levels.
"""
function PartitionMap{D}(domain::CategoricalPartition{D}, codomain::CategoricalPartition{D},
                         level_map::AbstractDict) where {D}
    assignments = Int[]
    for level in domain.levels
        haskey(level_map, level) ||
            throw(ArgumentError("missing mapping for level $(repr(level))"))
        target = level_map[level]
        idx = assign_group(codomain, target)
        idx === nothing &&
            throw(ArgumentError("mapped level $(repr(target)) is not in codomain"))
        push!(assignments, idx)
    end
    PartitionMap{D,D}(domain, codomain, assignments)
end

PartitionMap(domain::CategoricalPartition{D}, codomain::CategoricalPartition{D},
             level_map::AbstractDict) where {D} =
    PartitionMap{D}(domain, codomain, level_map)

function PartitionMap{D}(domain::CategoricalPartition{D}, codomain::CategoricalPartition{D}) where {D}
    assignments = Int[]
    for level in domain.levels
        idx = assign_group(codomain, level)
        idx === nothing &&
            throw(ArgumentError("cannot infer categorical map: level $(repr(level)) is not in codomain"))
        push!(assignments, idx)
    end
    PartitionMap{D,D}(domain, codomain, assignments)
end

PartitionMap(domain::CategoricalPartition{D}, codomain::CategoricalPartition{D}) where {D} =
    PartitionMap{D}(domain, codomain)

"""
    PartitionMap(product::ProductPartition, factor::AbstractPartition)

Construct the projection from a product partition to one of its factors.
"""
function PartitionMap(domain::ProductPartition, codomain::AbstractPartition)
    matches = findall(f -> same_partition(f, codomain), collect(domain.factors))
    length(matches) == 1 || throw(ArgumentError(
        "cannot infer product projection: codomain must match exactly one product factor"))

    factor_idx = only(matches)
    sizes = Tuple(n_groups(f) for f in domain.factors)
    assignments = [_cartesian_indices(i, sizes)[factor_idx] for i in 1:n_groups(domain)]
    PartitionMap(domain, codomain, assignments)
end

"""
    PartitionMap(domain::ProductPartition, codomain::ProductPartition)

Construct the projection from a product partition to a product of a subset of
its factors.
"""
function PartitionMap(domain::ProductPartition, codomain::ProductPartition)
    domain_factors = collect(domain.factors)
    codomain_factors = collect(codomain.factors)
    factor_indices = Int[]
    used = Set{Int}()

    for factor in codomain_factors
        matches = [i for i in eachindex(domain_factors)
                   if !(i in used) && same_partition(domain_factors[i], factor)]
        length(matches) == 1 || throw(ArgumentError(
            "cannot infer product projection: each codomain factor must match exactly one unused domain factor"))
        idx = only(matches)
        push!(factor_indices, idx)
        push!(used, idx)
    end

    domain_sizes = Tuple(n_groups(f) for f in domain_factors)
    codomain_sizes = Tuple(n_groups(f) for f in codomain_factors)
    assignments = Int[]
    for i in 1:n_groups(domain)
        domain_indices = _cartesian_indices(i, domain_sizes)
        codomain_indices = Tuple(domain_indices[j] for j in factor_indices)
        push!(assignments, _cartesian_index(codomain_indices, codomain_sizes))
    end
    PartitionMap(domain, codomain, assignments)
end

"""
    coarsen(cm::ContactMatrix, f::PartitionMap)

Coarsen a contact matrix along a finite partition map.

The coarsened matrix preserves total contacts: for each coarse pair (I, J),
the entry is the population-weighted average of fine entries mapping to (I, J).

Specifically:
    M_coarse[I, J] = Σ_{j∈f⁻¹(J)} (N_j / N_J) * Σ_{i∈f⁻¹(I)} M_fine[i, j]

where N_j is the population of fine group j and N_J = Σ_{j∈f⁻¹(J)} N_j.

Written in `MeanContacts` and carried to the other representations by the
representation isomorphisms, so that
`reinterpret_units(coarsen(cm, f), s) ≈ coarsen(reinterpret_units(cm, s), f)` — exact
in real arithmetic, agreeing to about the input's floating-point precision (15 significant
digits in `Float64`).
The population-weighted average above is the `MeanContacts` form of a plain sum of
total contacts over the fibres; those weights are not valid in the other
representations, so the formula is not applied to them directly.
"""
coarsen(cm::ContactMatrix, f::PartitionMap) =
    _via(MeanContacts(), c -> _coarsen_mean(c, f), cm)

function _coarsen_mean(cm::ContactMatrix, f::PartitionMap)
    same_partition(cm.partition, f.domain) || throw(ArgumentError(
        "ContactMatrix partition does not match PartitionMap domain"))

    M = matrix(cm)
    pop = population(cm)
    n_fine = n_groups(cm)
    n_coarse = n_groups(f.codomain)
    fmap = _assignments(f)

    # Arrays take their element types from the inputs, so that AD number types such as
    # ForwardDiff's `Dual` and ReverseDiff's `TrackedReal` can be stored in them.
    Tp = _accumulation_type(eltype(pop))
    Tw = typeof(one(Tp) / one(Tp))
    pop_coarse = _fibre_totals(Tp, pop, fmap, n_coarse)

    M_coarse = zeros(promote_type(eltype(M), Tw), n_coarse, n_coarse)
    for j in 1:n_fine
        J = fmap[j]
        weight_j = _ispositive_value(pop_coarse[J]) ? pop[j] / pop_coarse[J] : zero(Tw)
        for i in 1:n_fine
            I = fmap[i]
            M_coarse[I, J] += weight_j * M[i, j]
        end
    end

    ContactMatrix(M_coarse, f.codomain, pop_coarse, cm.semantics)
end

"""
    coarsen(cm::ContactMatrix, coarse::AbstractPartition)

Coarsen a contact matrix to a coarser partition by auto-constructing a
`PartitionMap` when possible.
"""
function coarsen(cm::ContactMatrix, coarse::AbstractPartition)
    f = PartitionMap(cm.partition, coarse)
    coarsen(cm, f)
end
