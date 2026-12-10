"""
Utility functions for ContACT.jl.
"""

"""
    spectral_radius(cm::ContactMatrix)

Dominant eigenvalue of the contact matrix, the growth factor of the mixing
pattern per generation. Under `MeanContacts` it is the epidemic threshold, and
`R₀` is a scalar multiple of it.

Computed on the matrix as it stands, so the value depends on the representation
`cm` carries. For the threshold use [`basic_reproduction_number`](@ref).
"""
function spectral_radius(cm::ContactMatrix)
    _spectral_radius(matrix(cm))
end

# `f(args...)` evaluated on the values of `args`, as a result that carries no derivative.
# Used for a root found by iteration or bisection, whose derivative is then supplied by
# one Newton step from that root. Each AD extension treats this call as a constant.
# ReverseDiff instead records it as an instruction that recomputes `f` whenever a
# compiled tape is run, so the root is the one at the point the tape is run at.
function _without_derivative(f, args...)
    any(_is_reversediff_tracked, args) && return _record_without_derivative(f, args...)
    f(map(_primal_values, args)...)
end

# The values of an argument whose entries may be AD numbers. AD extensions add methods.
_primal_values(x) = x

# Zero and positivity tests on the value of a possibly AD number, ignoring its
# derivative. ForwardDiff's `Dual` compares its partials as well as its value, so
# `Dual(0, 1) == 0` is false and `Dual(0, 1) > 0` is true; a zero-population guard
# written with `==` or `>` would be skipped for a population being differentiated.
_iszero_value(x) = iszero(_primal_values(x))
_ispositive_value(x) = _primal_values(x) > 0
_isvalid_entry(x) = (v = _primal_values(x); isfinite(v) && v >= 0)

# The element type to sum populations in. Integers are summed as floats, so that a small
# integer type such as `UInt8` cannot overflow; floats, rationals and AD number types
# keep their own type.
_accumulation_type(::Type{T}) where {T} = T <: Integer ? float(T) : T

# The total of `values` over each fibre of `fmap`, in `T`. Float16 and Float32 values are
# summed in Float64 and rounded once at the end: summed in their own type, 1 added to
# 16_777_216 in Float32 is lost, so a split that sums exactly to a representable total
# would come out short. Every other type, AD number types included, is summed in itself.
function _fibre_totals(::Type{T}, values, fmap, n) where {T}
    S = T <: Union{Float16,Float32} ? Float64 : T
    totals = zeros(S, n)
    for i in eachindex(fmap)
        totals[fmap[i]] += values[i]
    end
    T === S ? totals : T.(totals)
end
_is_reversediff_tracked(x) = false
function _record_without_derivative end

_spectral_radius(X::AbstractMatrix) = maximum(abs.(eigvals(X)))

# Value and eigenvectors used by the derivative rules for `_spectral_radius`, which
# live in the package extensions under `ext/`. Returns `(ρ, u, v)` with `u` the right
# and `v` the left eigenvector of the dominant eigenvalue, scaled so that `vᵀu = 1`.
# Then `dρ = vᵀ dX u` and the reverse-mode gradient is `ρ̄ · v uᵀ`.
#
# The rules differentiate the dominant eigenvalue `λ`, which must be real, positive
# and simple. On nonnegative matrices `λ` is the spectral radius. A nonnegative
# matrix can have other eigenvalues of the same modulus, such as `-λ` in
# `[0 a; b 0]`; `λ` is still simple there, so simplicity is tested against the
# value `λ`, not its modulus. At such a matrix the rules give the derivative along
# perturbations that keep the matrix nonnegative; perturbations that make an entry
# negative can let `-λ` overtake `λ` in modulus.
#
# `eigen` returns real or complex values depending on the data, so the results are
# converted to the float type of `X`; Enzyme needs the return type to be inferable.
function _dominant_eigentriple(X::AbstractMatrix{<:Real}; rtol::Real=1e-10)
    T = float(eltype(X))
    F = eigen(X)
    i = argmax(abs.(F.values))
    λ_dominant = F.values[i]
    isreal(λ_dominant) && real(λ_dominant) > 0 || throw(ArgumentError(
        "the dominant eigenvalue is not real and positive, so the spectral radius has no derivative here"))
    λ = T(real(λ_dominant))
    count(μ -> abs(μ - λ) <= rtol * λ, F.values) == 1 || throw(ArgumentError(
        "the dominant eigenvalue is not simple, so the spectral radius has no derivative here"))
    G = eigen(permutedims(X))
    j = argmin(abs.(G.values .- λ))
    u = T[real(z) for z in view(F.vectors, :, i)]
    v = T[real(z) for z in view(G.vectors, :, j)]
    s = dot(v, u)
    abs(s) > sqrt(eps(T)) * norm(u) * norm(v) || throw(ArgumentError(
        "the left and right dominant eigenvectors are orthogonal, so the spectral radius has no derivative here"))
    λ, u, v ./ s
end

"""
    next_generation_matrix(cm; transmissibility=1, recovery_rate=1)

Return the next-generation matrix associated with a contact matrix under
frequency-dependent transmission.

For a `MeanContacts` matrix `M`, entry `(i, j)` is
`transmissibility / recovery_rate * M[i, j]`, the expected new infections in
target group `i` caused by one infectious individual in source group `j` in an
otherwise susceptible population. With ContACT's column-contactor convention
`M[i, j]` is already the mean number of group-`i` contacts a group-`j`
individual makes, so no population rescaling is needed: each such contact
transmits over an infectious period of `1 / recovery_rate`.

The spectral radius of this matrix is the basic reproduction number, and equals
`transmissibility / recovery_rate * ρ(M)`. Earlier releases multiplied entries
by `N[i] / N[j]`; that diagonal similarity transform left `R₀` and the
type-reproduction number unchanged but broke the row/column-sum and
detailed-balance quantities used by the epidemic-bounds module, so it has been
removed.
"""
function next_generation_matrix(cm::ContactMatrix;
                                transmissibility::Real=1,
                                recovery_rate::Real=1)
    cm.semantics isa MeanContacts || throw(ArgumentError(
        "next_generation_matrix requires MeanContacts semantics"))
    isfinite(transmissibility) && transmissibility >= 0 ||
        throw(ArgumentError("transmissibility must be finite and non-negative"))
    isfinite(recovery_rate) && recovery_rate > 0 ||
        throw(ArgumentError("recovery_rate must be finite and positive"))

    M = matrix(cm)
    pop = population(cm)
    n = n_groups(cm)
    scale = transmissibility / recovery_rate
    K = zeros(float(promote_type(eltype(M), typeof(scale))), n, n)
    for source in 1:n
        if pop[source] == 0
            all(iszero, M[:, source]) || throw(ArgumentError(
                "cannot build next-generation matrix: source group $source has zero population with nonzero contacts"))
            continue
        end
        for target in 1:n
            K[target, source] = scale * M[target, source]
        end
    end
    K
end

"""
    basic_reproduction_number(cm; transmissibility=1, recovery_rate=1)
    R0(cm; transmissibility=1, recovery_rate=1)
    R₀(cm; transmissibility=1, recovery_rate=1)

Compute the spectral radius of the next-generation matrix.
"""
function basic_reproduction_number(cm::ContactMatrix; kwargs...)
    _spectral_radius(next_generation_matrix(cm; kwargs...))
end

"""
    R0(cm; transmissibility=1, recovery_rate=1)

ASCII alias for `basic_reproduction_number`.
"""
R0(cm::ContactMatrix; kwargs...) = basic_reproduction_number(cm; kwargs...)

"""
    R₀(cm; transmissibility=1, recovery_rate=1)

Unicode alias for `basic_reproduction_number`.
"""
R₀(cm::ContactMatrix; kwargs...) = basic_reproduction_number(cm; kwargs...)

"""
    calibrate_transmissibility(cm, target_R0; recovery_rate=1)

Return the transmissibility parameter that gives `target_R0` for `cm` under the
next-generation matrix convention used by `R0`.
"""
function calibrate_transmissibility(cm::ContactMatrix, target_R0::Real;
                                    recovery_rate::Real=1)
    isfinite(target_R0) && target_R0 >= 0 ||
        throw(ArgumentError("target_R0 must be finite and non-negative"))
    isfinite(recovery_rate) && recovery_rate > 0 ||
        throw(ArgumentError("recovery_rate must be finite and positive"))

    baseline = basic_reproduction_number(cm; transmissibility=1, recovery_rate=1)
    baseline > 0 || throw(ArgumentError(
        "cannot calibrate transmissibility for a matrix with zero epidemic threshold"))
    target_R0 * recovery_rate / baseline
end

"""
    marginal_matrix(cm, partition_or_dimension)

Return the contact matrix marginalized to a product factor or subset of factors.

`partition_or_dimension` can be an explicit `AbstractPartition`, a dimension
symbol such as `:sep`, or a tuple of symbols such as `(:sep, :edu)`.
"""
marginal_matrix(cm::ContactMatrix, partition::AbstractPartition) = coarsen(cm, partition)

function marginal_matrix(cm::ContactMatrix, dim::Symbol)
    marginal_matrix(cm, _partition_for_dimension(cm.partition, dim))
end

function marginal_matrix(cm::ContactMatrix, dims::Tuple)
    all(d -> d isa Symbol, dims) ||
        throw(ArgumentError("marginal dimensions must be symbols"))
    factors = Tuple(_partition_for_dimension(cm.partition, d) for d in dims)
    marginal_matrix(cm, ProductPartition(factors))
end

"""
    assortativity_index(cm, partition_or_dimension)
    assortativity_index(cm)

Compute the trace of the row-normalized marginal matrix.

For a two-group SEP or education marginal this matches the CoMix/SEP summary:
the fraction of contacts made within each group, summed across groups.

Requires `MeanContacts`. Row normalisation cancels a row rescaling but not a
column one, so the index is unchanged by `to_per_capita` and changed by
`to_counts`; it is defined here in one representation rather than being
transported into all three.
"""
assortativity_index(cm::ContactMatrix, partition_or_dimension) =
    assortativity_index(marginal_matrix(cm, partition_or_dimension))

function assortativity_index(cm::ContactMatrix)
    cm.semantics isa MeanContacts || throw(ArgumentError(
        "assortativity_index requires MeanContacts semantics"))
    M = matrix(cm)
    total = 0.0
    for i in 1:n_groups(cm)
        row_total = sum(M[i, :])
        row_total > 0 || throw(ArgumentError(
            "cannot compute assortativity index: row $i has zero total contacts"))
        total += M[i, i] / row_total
    end
    total
end

"""
    eliminate_groups(K, groups)

Remove `groups` from the next-generation matrix `K`, counting every chain of
infection that passes through them. Returns

    H = K_kk + K_ke (I - K_ee)⁻¹ K_ek

where `k` are the groups kept and `e` the groups eliminated. Since
`(I - K_ee)⁻¹ = Σₙ K_eeⁿ`, `H[i, j]` counts the infections in kept group `i`
caused by an infection in kept group `j`, directly or through any number of
generations in the eliminated groups.

The rows and columns of `H` are the kept groups in increasing order of their index
in `K`, so group indices change: kept group `j` of `K` is group
`count(<=(j), kept)` of `H`. [`kept_inclusion`](@ref) gives this correspondence as a
`FinFunction`, and [`reduce_onto`](@ref) reduces along any injection of groups.

`K` must be square, finite and nonnegative. The series `Σₙ K_eeⁿ` converges exactly
when the spectral radius of `K_ee` is below 1, that is when the eliminated groups
cannot sustain transmission on their own, and the result is defined only then;
otherwise an `ArgumentError` is thrown. The order in which `groups` are listed does
not affect the result.

Eliminating no groups returns a copy of `K`. Elimination is functorial along
inclusions of the kept groups, as a partial operation: eliminating a set `A` and then
a set `B` (given in the indices of the intermediate matrix) is defined exactly when
eliminating `A ∪ B` at once is, and gives the same matrix.
"""
function eliminate_groups(K::AbstractMatrix{<:Real}, groups::AbstractVector{<:Integer})
    n = _check_next_generation_matrix(K)
    eliminated = sort!(_checked_groups(groups, n))
    _eliminate(K, setdiff(1:n, eliminated), eliminated)
end

"""
    kept_inclusion(n, groups)

The inclusion of the groups that [`eliminate_groups`](@ref) keeps, as a Catlab
`FinFunction` from the kept groups into the `n` groups of the next-generation
matrix. Its values are the kept groups in increasing order, so
`reduce_onto(K, kept_inclusion(n, groups))` equals `eliminate_groups(K, groups)`, and
`kept_inclusion(n, groups)(a)` is the group of `K` that group `a` of the result counts.
"""
function kept_inclusion(n::Integer, groups::AbstractVector{<:Integer})
    n >= 0 || throw(ArgumentError("number of groups must be non-negative"))
    FinFunction(setdiff(1:n, _checked_groups(groups, n)), n)
end

"""
    reduce_onto(K, ι::FinFunction)

Reduce the next-generation matrix `K` onto the groups in the image of the injection
`ι`, counting every chain of infection that passes through the other groups. The
result `H` is indexed by the domain of `ι`: `H[a, b]` counts the infections in group
`ι(a)` of `K` caused by an infection in group `ι(b)`, directly or through any number
of generations in the groups outside the image of `ι`. The order of `H`'s groups is
therefore set by `ι`, and `ι` records which group of `K` each of them is.

The codomain of `ι` must have one element per group of `K`, and `ι` must be
injective. As for [`eliminate_groups`](@ref), the result is defined only when the
spectral radius of the block of `K` outside the image of `ι` is below 1; otherwise an
`ArgumentError` is thrown.

Reducing along the identity returns a copy of `K`, and reducing along a bijection
`σ` returns `K[σ, σ]`. Reducing along `ι` and then along `κ` is defined exactly when
reducing along their composite is, and gives the same matrix:

    reduce_onto(reduce_onto(K, ι), κ) ≈ reduce_onto(K, compose[SkelFinSet()](κ, ι))

In Catlab 0.17, compose `FinFunction`s with `compose[SkelFinSet()](κ, ι)`, which is
`ι ∘ κ`: Julia's own `ι ∘ κ` returns a `ComposedFunction`, not a `FinFunction`.
"""
function reduce_onto(K::AbstractMatrix{<:Real}, ι::FinFunction)
    n = _check_next_generation_matrix(K)
    kept = _injection_values(ι, n)
    _eliminate(K, kept, setdiff(1:n, kept))
end

# The values of the injection `ι` into `1:n`, checked. This is index bookkeeping with
# no derivative, and the Enzyme extension declares it inactive.
function _injection_values(ι::FinFunction, n::Int)
    length(codom(ι)) == n || throw(ArgumentError(
        "the codomain of ι has $(length(codom(ι))) elements but K has $n groups"))
    kept = convert(Vector{Int}, collect(ι))::Vector{Int}
    # Catlab does not check that a FinFunction's values lie in its codomain.
    all(in(1:n), kept) || throw(ArgumentError("ι takes values outside 1:$n"))
    allunique(kept) || throw(ArgumentError("ι must be injective"))
    kept
end

function _check_next_generation_matrix(K::AbstractMatrix{<:Real})
    n = LinearAlgebra.checksquare(K)
    all(x -> isfinite(x) && x >= 0, K) ||
        throw(ArgumentError("next-generation matrix must be finite and non-negative"))
    n
end

function _checked_groups(groups::AbstractVector{<:Integer}, n::Integer)
    checked = collect(Int, groups)
    allunique(checked) || throw(ArgumentError("groups to eliminate must be distinct"))
    all(in(1:n), checked) ||
        throw(ArgumentError("groups to eliminate must be indices between 1 and $n"))
    checked
end

# `K[kept, kept] + K[kept, eliminated] (I - K[eliminated, eliminated])⁻¹ K[eliminated, kept]`,
# with the rows and columns of the result in the order of `kept`.
function _eliminate(K::AbstractMatrix{<:Real}, kept::Vector{Int}, eliminated::Vector{Int})
    isempty(eliminated) && return K[kept, kept]

    # `K_ee` is nonnegative, so its spectral radius is below 1 exactly when
    # elimination without row exchanges on `I - K_ee` has only positive pivots. The
    # same factorisation then solves for the chains through the eliminated groups.
    F = lu(I - K[eliminated, eliminated], NoPivot(); check=false)
    issuccess(F) && all(>(0), diag(F.U)) || throw(ArgumentError(
        "the eliminated groups sustain transmission on their own (the spectral radius of " *
        "their block of the next-generation matrix is at least 1), so the chains of " *
        "infection through them do not converge"))
    K[kept, kept] + K[kept, eliminated] * _nopivot_lu_solve(F, K[eliminated, kept])
end

"""
    type_reproduction_number(cm, target_groups; transmissibility=1, recovery_rate=1)

Compute the type-reproduction number for a targeted set of groups using the
next-generation matrix.

The target groups can be group indices, a Boolean mask, or group labels. The
returned value is the spectral radius of the target-to-target next-generation
operator after accounting for infections that pass through non-target groups,
which is [`eliminate_groups`](@ref) applied to the non-target groups.

The type-reproduction number is defined only when the non-target groups cannot
sustain transmission on their own, that is when the spectral radius of their
block `K_oo` of the next-generation matrix is below 1. Otherwise no control
applied to the target groups alone can stop the epidemic, and an
`ArgumentError` is thrown. When it is defined, the epidemic is below threshold (the
spectral radius of the whole next-generation matrix is below 1) exactly when the
type-reproduction number is below 1, which is what makes it a threshold for
targeted control.
"""
function type_reproduction_number(cm::ContactMatrix, target_groups;
                                  transmissibility::Real=1,
                                  recovery_rate::Real=1)
    K = next_generation_matrix(cm;
        transmissibility=transmissibility,
        recovery_rate=recovery_rate,
    )
    target = _group_indices(cm, target_groups)
    _spectral_radius(eliminate_groups(K, setdiff(1:n_groups(cm), target)))
end

# Solves `A X = B` from `F = lu(A, NoPivot())` by forward and back substitution,
# written in plain Julia so that AD packages differentiate it directly.
function _nopivot_lu_solve(F::LU, B::AbstractMatrix)
    A = F.factors
    n = size(A, 1)
    X = similar(B, promote_type(eltype(A), eltype(B)))
    X .= B
    for c in axes(X, 2)
        for i in 1:n, k in 1:i-1
            X[i, c] -= A[i, k] * X[k, c]
        end
        for i in n:-1:1
            for k in i+1:n
                X[i, c] -= A[i, k] * X[k, c]
            end
            X[i, c] /= A[i, i]
        end
    end
    X
end

"""
    control_threshold(Tg)

Return the targeted-control threshold `max(0, 1 - 1/Tg)` for a type
reproduction number.
"""
function control_threshold(Tg::Real)
    isfinite(Tg) && Tg >= 0 ||
        throw(ArgumentError("type reproduction number must be finite and non-negative"))
    z = zero(float(Tg))
    Tg == 0 && return z
    max(z, 1 - inv(Tg))
end

"""
    control_effort(cm, target_groups, threshold)
    control_effort(cm, target_groups; transmissibility=1, recovery_rate=1)

Compute the population-weighted fraction of the whole population controlled by a
targeted strategy. If `threshold` is omitted, it is derived from
`type_reproduction_number`.
"""
function control_effort(cm::ContactMatrix, target_groups, threshold::Real)
    isfinite(threshold) && threshold >= 0 ||
        throw(ArgumentError("control threshold must be finite and non-negative"))
    total_population = sum(population(cm))
    total_population > 0 ||
        throw(ArgumentError("cannot compute control effort for zero total population"))
    target = _group_indices(cm, target_groups)
    threshold * sum(population(cm)[target]) / total_population
end

function control_effort(cm::ContactMatrix, target_groups;
                        transmissibility::Real=1,
                        recovery_rate::Real=1)
    Tg = type_reproduction_number(cm, target_groups;
        transmissibility=transmissibility,
        recovery_rate=recovery_rate,
    )
    control_effort(cm, target_groups, control_threshold(Tg))
end

function _partition_for_dimension(partition::AbstractPartition, dim::Symbol)
    dimension(partition) == dim || throw(ArgumentError(
        "partition dimension $(dimension(partition)) does not match :$dim"))
    partition
end

function _partition_for_dimension(partition::ProductPartition, dim::Symbol)
    matches = [factor for factor in partition.factors if dimension(factor) == dim]
    length(matches) == 1 || throw(ArgumentError(
        "dimension :$dim must match exactly one product factor"))
    only(matches)
end

function _group_indices(cm::ContactMatrix, groups)
    if groups isa Integer
        idx = [Int(groups)]
    elseif groups isa AbstractVector{Bool}
        length(groups) == n_groups(cm) || throw(DimensionMismatch(
            "Boolean target mask length $(length(groups)) does not match groups $(n_groups(cm))"))
        idx = findall(groups)
    elseif groups isa AbstractVector{<:Integer}
        idx = Int.(groups)
    elseif groups isa AbstractString
        idx = [_group_index_from_label(cm, groups)]
    elseif groups isa AbstractVector{<:AbstractString}
        idx = [_group_index_from_label(cm, group) for group in groups]
    else
        throw(ArgumentError("target groups must be indices, labels, or a Boolean mask"))
    end

    isempty(idx) && throw(ArgumentError("target groups must not be empty"))
    allunique(idx) || throw(ArgumentError("target groups must be unique"))
    all(i -> 1 <= i <= n_groups(cm), idx) ||
        throw(ArgumentError("target group indices must be in 1:$(n_groups(cm))"))
    idx
end

function _group_index_from_label(cm::ContactMatrix, label::AbstractString)
    matches = findall(==(String(label)), group_labels(cm))
    length(matches) == 1 || throw(ArgumentError(
        "target label $(repr(label)) must match exactly one group label"))
    only(matches)
end

# `x^e` for the population exponents, which are -1, 0 or 1. Written as a branch rather
# than `x^e`: on CPUs without a hardware fused multiply-add, Julia evaluates a float
# raised to an integer power through `Base.fma_emulated`, which reinterprets bits and
# which Mooncake refuses to differentiate.
_unit_power(x, e::Integer) = e == 0 ? one(x) : e == 1 ? x : e == -1 ? inv(x) : x^e
