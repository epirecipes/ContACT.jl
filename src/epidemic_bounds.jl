"""
Epidemic bounds from partial next-generation matrix information.

Implements results from Britton, Poletti, Scarpa & Pellis (2025):
"Bounds on R₀ and final epidemic size when the next-generation matrix M
is only partially known" (arXiv:2602.23885v2).

Convention: The NGM here follows the paper's convention where M[i,j] is the
expected number of infectious contacts that an i-individual has with
j-individuals. Row sums rᵢ = Σⱼ M[i,j] = total infectious output of type i.
This is the TRANSPOSE of ContACT's internal next_generation_matrix (which is
K[target, source]).
"""

# ---------------------------------------------------------------------------
# Scalar final-size solvers
# ---------------------------------------------------------------------------

"""
    solve_final_size_scalar(α)

Compute tₐ, the largest solution to `1 - t = exp(-α·t)` in [0,1].

Returns 0 when α ≤ 1 (subcritical). For α > 1, finds the unique positive root by
bisection and refines it with one Newton step.

Differentiable with respect to `α` by automatic differentiation, except at `α = 1`,
where the final size has a kink.
"""
function solve_final_size_scalar(α::Real)
    isfinite(α) && α >= 0 || throw(ArgumentError("α must be finite and non-negative"))
    α <= 1 && return zero(float(α))
    _final_size_newton_step(_final_size_bisection(α, zero(α), 1e-10, 1.0 - 1e-15), α, zero(α))
end

"""
    solve_final_size_ext(α, γ)

Compute t_{α,γ}, the largest solution to `t = 1 - exp(-α·t - γ)` in [0,1].

This extends the basic final-size equation with an external force of infection γ.
For γ = 0, this reduces to `solve_final_size_scalar(α)`.

Differentiable with respect to `α` and `γ` by automatic differentiation, except at
`α = 1, γ = 0`. At `γ = 0` the derivative with respect to `γ` is the one-sided
derivative from `γ > 0`.
"""
function solve_final_size_ext(α::Real, γ::Real)
    isfinite(α) && α >= 0 || throw(ArgumentError("α must be finite and non-negative"))
    isfinite(γ) && γ >= 0 || throw(ArgumentError("γ must be finite and non-negative"))

    # g(t) = 1 - exp(-αt - γ) - t; find largest root in [0,1]
    # g(0) = 1 - exp(-γ) ≥ 0 (with equality iff γ=0)
    # g(1) = 1 - exp(-α - γ) - 1 = -exp(-α - γ) < 0
    # When γ > 0, there is always a positive root.
    # When γ = 0 and α ≤ 1, only root is 0.
    if γ == 0
        α == 1 && return zero(float(α + γ))
        t = α < 1 ? 0.0 : _final_size_bisection(α, γ, 1e-10, 1.0 - 1e-15)
    else
        # With γ > 0, g(0) > 0 and g(1) < 0, so root in (0,1)
        t = _final_size_bisection(α, γ, 0.0, 1.0)
    end
    _final_size_newton_step(t, α, γ)
end

# Bisection for the root of `g(t) = 1 - exp(-α·t - γ) - t` in `[lo, hi]`, where
# `g(lo) > 0 > g(hi)`. The midpoints are plain floats, so automatic differentiation
# sees the result as a constant; `_final_size_newton_step` supplies the derivative.
function _final_size_bisection(α::Real, γ::Real, lo::Float64, hi::Float64)
    for _ in 1:100
        mid = (lo + hi) / 2
        if 1 - exp(-α * mid - γ) - mid > 0
            lo = mid
        else
            hi = mid
        end
        (hi - lo) < 1e-14 && break
    end
    (lo + hi) / 2
end

# One Newton step on `g(t) = 1 - exp(-α·t - γ) - t` from a root `t` found numerically.
# Since `g(t) ≈ 0`, the derivative of the result with respect to `α` and `γ` is the one
# the implicit function theorem gives, `-g_α / g_t`, whatever derivative automatic
# differentiation assigns to `t` itself. This holds for first derivatives only.
function _final_size_newton_step(t, α::Real, γ::Real)
    e = exp(-α * t - γ)
    t - (1 - e - t) / (α * e - 1)
end

"""
    solve_final_size_vector(K, π; maxiter=10000, tol=1e-12)

Solve the multitype final-size equation `1 - τⱼ = exp(-(1/πⱼ) Σᵢ πᵢ τᵢ Kᵢⱼ)`
for the vector τ (paper convention: K[i,j] = infections from i to j-individuals).

Returns the largest non-trivial solution via fixed-point iteration, and zeros if the
spectral radius of `K` restricted to the groups with `πⱼ > 0` is at most 1. A group
with `πⱼ = 0` has `τⱼ = 0`. Warns if the iteration does not converge within `maxiter`
steps.

The result can be differentiated with respect to `K` and `π`. It has no derivative
where that spectral radius is exactly 1, nor where a group's final size is exactly
zero because no chain of infection reaches it from a group that sustains transmission.
"""
function solve_final_size_vector(K::AbstractMatrix{<:Real}, π::AbstractVector{<:Real};
                                 maxiter::Int=10000, tol::Real=1e-12)
    k = length(π)
    size(K) == (k, k) || throw(DimensionMismatch("K must be $k × $k"))
    all(x -> isfinite(x) && x >= 0, K) || throw(ArgumentError("K must be non-negative"))
    _validate_population_fractions(π)

    S = findall(>(0), π)
    τ_root = _without_derivative(_final_size_vector_root, K, π, S, maxiter, tol)
    τ_S = _final_size_vector_newton_step(τ_root, K[S, S], π[S])
    length(S) == k && return τ_S
    position = zeros(Int, k)
    position[S] = 1:length(S)
    [position[j] > 0 ? τ_S[position[j]] : zero(τ_S[1]) for j in 1:k]
end

# The final-size equation on the groups `S` with πⱼ > 0, written as τ = 1 - exp(-B τ)
# with `B[j, i] = πᵢ Kᵢⱼ / πⱼ`.
_final_size_operator(K_S, π_S) = permutedims(K_S) .* transpose(π_S) ./ π_S

# The solution on the groups `S`, found by fixed-point iteration. It is called through
# `_without_derivative`: the derivative comes from `_final_size_vector_newton_step`.
function _final_size_vector_root(K::AbstractMatrix{<:Real}, π::AbstractVector{<:Real},
                                 S::Vector{Int}, maxiter::Int, tol::Real)
    B = _final_size_operator(Float64.(K[S, S]), Float64.(π[S]))
    R0 = _spectral_radius(B)
    R0 > 1.0 || return zeros(length(S))
    # Fixed-point iteration τ ← 1 - exp(-B τ), started near the scalar solution.
    τ = fill(solve_final_size_scalar(R0), length(S))
    for _ in 1:maxiter
        τ_new = 1 .- exp.(-(B * τ))
        maximum(abs.(τ_new .- τ)) < tol && return τ_new
        τ = τ_new
    end
    @warn "solve_final_size_vector did not converge in $maxiter iterations (residual=$(maximum(abs.(τ))))"
    τ
end

# One Newton step for G(τ) = τ - 1 + exp(-B τ), whose Jacobian is I - diag(exp(-B τ)) B.
# At the solution this is the implicit-function-theorem derivative of τ with respect to
# `K` and `π`. Elimination without row exchanges has positive pivots exactly when the
# Jacobian is invertible here; otherwise the solution is returned as it is.
function _final_size_vector_newton_step(τ, K_S, π_S)
    T = float(promote_type(eltype(K_S), eltype(π_S)))
    B = _final_size_operator(K_S, π_S)
    e = exp.(-(B * τ))
    F = lu(I - e .* B, NoPivot(); check=false)
    issuccess(F) && all(>(0), diag(F.U)) || return τ .+ zero(T)
    G = τ .- 1 .+ e
    τ .- vec(_nopivot_lu_solve(F, reshape(G, :, 1)))
end

# Validate that π is a valid population fraction vector
function _validate_population_fractions(π::AbstractVector{<:Real})
    all(x -> isfinite(x) && x >= 0, π) || throw(ArgumentError("π must be finite and non-negative"))
    s = sum(π)
    s > 0 || throw(ArgumentError("π must have positive sum"))
    isapprox(s, 1.0; atol=1e-6) || throw(ArgumentError(
        "π must sum to approximately 1.0, got $s"))
    nothing
end

# ---------------------------------------------------------------------------
# R₀ bounds
# ---------------------------------------------------------------------------

"""
    EpidemicBounds

Result type for epidemic bounds, holding lower and upper values.
"""
struct EpidemicBounds{T}
    lower::T
    upper::T
end

# Bounds whose two ends have different number types, as automatic differentiation can
# produce, are converted to a common type.
EpidemicBounds(lower::Real, upper::Real) =
    EpidemicBounds{promote_type(typeof(lower), typeof(upper))}(lower, upper)
function EpidemicBounds(lower::AbstractVector{<:Real}, upper::AbstractVector{<:Real})
    T = promote_type(eltype(lower), eltype(upper))
    EpidemicBounds{Vector{T}}(collect(T, lower), collect(T, upper))
end

Base.show(io::IO, b::EpidemicBounds) = print(io, "[$(b.lower), $(b.upper)]")

"""
    r0_bounds(K; info=:row)

Compute sharp R₀ bounds for a general next-generation matrix when only row
or column sums are known.

# Arguments
- `K`: Next-generation matrix (paper convention: K[i,j] = infections from i to j)
- `info`: `:row` (row sums known), `:col` (column sums known), or `:both`

# Returns
`EpidemicBounds` with lower and upper R₀ bounds.

Based on Theorem 3.1 of Britton et al. (2025).
"""
function r0_bounds(K::AbstractMatrix{<:Real}; info::Symbol=:row)
    info in (:row, :col, :both) || throw(ArgumentError("info must be :row, :col, or :both"))
    k = size(K, 1)
    size(K, 2) == k || throw(DimensionMismatch("K must be square"))
    all(x -> isfinite(x) && x >= 0, K) || throw(ArgumentError("K must be non-negative"))

    row_sums = vec(sum(K; dims=2))  # rᵢ = Σⱼ K[i,j]
    col_sums = vec(sum(K; dims=1))  # cⱼ = Σᵢ K[i,j]

    if info == :row
        return EpidemicBounds(minimum(row_sums), maximum(row_sums))
    elseif info == :col
        return EpidemicBounds(minimum(col_sums), maximum(col_sums))
    else  # :both
        lo = max(minimum(row_sums), minimum(col_sums))
        hi = min(maximum(row_sums), maximum(col_sums))
        return EpidemicBounds(lo, hi)
    end
end

"""
    r0_bounds(cm::ContactMatrix; info=:row, transmissibility=1, recovery_rate=1)

Convenience wrapper that computes the NGM from a `ContactMatrix` and returns
R₀ bounds. The NGM is transposed to paper convention internally.
"""
function r0_bounds(cm::ContactMatrix; info::Symbol=:row,
                   transmissibility::Real=1, recovery_rate::Real=1)
    K_contact = next_generation_matrix(cm;
        transmissibility=transmissibility, recovery_rate=recovery_rate)
    K_paper = transpose(K_contact)
    r0_bounds(Matrix(K_paper); info=info)
end

"""
    r0_bounds_detailed_balance(K, π; info=:row)

Compute R₀ bounds when the NGM satisfies detailed balance (πᵢKᵢⱼ = πⱼKⱼᵢ).

# Arguments
- `K`: Next-generation matrix (paper convention)
- `π`: Population fractions (must sum to ~1)
- `info`: `:row` or `:col`

# Returns
`EpidemicBounds` with tighter lower bounds than the general case.

Based on Theorem 3.2 of Britton et al. (2025).
"""
function r0_bounds_detailed_balance(K::AbstractMatrix{<:Real}, π::AbstractVector{<:Real};
                                    info::Symbol=:row)
    info in (:row, :col, :both) || throw(ArgumentError("info must be :row, :col, or :both"))
    k = length(π)
    size(K) == (k, k) || throw(DimensionMismatch("K must be $k × $k"))
    all(x -> isfinite(x) && x >= 0, K) || throw(ArgumentError("K must be non-negative"))
    _validate_population_fractions(π)

    # Filter out zero-population groups
    active = findall(x -> x > 0, π)
    isempty(active) && return EpidemicBounds(0.0, 0.0)

    row_sums = vec(sum(K; dims=2))
    col_sums = vec(sum(K; dims=1))
    π_active = π[active]

    if info == :row || info == :both
        r_active = row_sums[active]
        # r̄ = √(Σ πᵢ rᵢ²)
        r_bar = sqrt(sum(π_active[i] * r_active[i]^2 for i in eachindex(active)))
        r_upper = maximum(r_active)
        row_bounds = EpidemicBounds(r_bar, r_upper)
    end

    if info == :col || info == :both
        c_active = col_sums[active]
        π_inv_sum = sum(1.0 / π_active[i] for i in eachindex(active))
        # c̃ = √(Σ cⱼ²/πⱼ / Σ 1/πᵢ)
        c_tilde = sqrt(sum(c_active[i]^2 / π_active[i] for i in eachindex(active)) / π_inv_sum)
        c_upper = maximum(c_active)
        col_bounds = EpidemicBounds(c_tilde, c_upper)
    end

    if info == :row
        return row_bounds
    elseif info == :col
        return col_bounds
    else  # :both
        lo = max(row_bounds.lower, col_bounds.lower)
        hi = min(row_bounds.upper, col_bounds.upper)
        return EpidemicBounds(lo, hi)
    end
end

"""
    r0_bounds_detailed_balance(cm::ContactMatrix; info=:row, transmissibility=1, recovery_rate=1)

Convenience wrapper for `ContactMatrix` inputs.
"""
function r0_bounds_detailed_balance(cm::ContactMatrix; info::Symbol=:row,
                                    transmissibility::Real=1, recovery_rate::Real=1)
    K_contact = next_generation_matrix(cm;
        transmissibility=transmissibility, recovery_rate=recovery_rate)
    K_paper = Matrix(transpose(K_contact))
    pop = population(cm)
    π = pop ./ sum(pop)
    r0_bounds_detailed_balance(K_paper, π; info=info)
end

# ---------------------------------------------------------------------------
# Final size bounds
# ---------------------------------------------------------------------------

# κ(x) = max(0, x - 1 - log(x)), auxiliary for final-size bounds
function κ(x::Real)
    x <= 1 && return zero(float(x))
    x - 1 - log(x)
end

"""
    final_size_bounds(K, π; info=:col)

Compute per-type final size bounds τᵢ given partial NGM information.

# Arguments
- `K`: Next-generation matrix (paper convention)
- `π`: Population fractions
- `info`: `:col` (Theorem 3.3) or `:row` (Theorem 3.4)

# Returns
`EpidemicBounds` where `lower` and `upper` are vectors of per-type bounds.
"""
function final_size_bounds(K::AbstractMatrix{<:Real}, π::AbstractVector{<:Real};
                           info::Symbol=:col)
    info in (:row, :col) || throw(ArgumentError("info must be :row or :col"))
    k = length(π)
    size(K) == (k, k) || throw(DimensionMismatch("K must be $k × $k"))
    _validate_population_fractions(π)

    active = findall(x -> x > 0, π)
    T = float(promote_type(eltype(K), eltype(π)))

    if info == :col
        # Theorem 3.3: known column sums
        col_sums = vec(sum(K; dims=1))

        # y* = min_j(πⱼ · t_{cⱼ}), y* = max_j(πⱼ · t_{cⱼ})
        yt_vals = π[active] .* solve_final_size_scalar.(col_sums[active])
        y_lower = minimum(yt_vals)
        y_upper = maximum(yt_vals)

        lower = _final_size_from_force.(col_sums, π, y_lower)
        upper = _final_size_from_force.(col_sums, π, y_upper)
    else
        # Theorem 3.4: known row sums. The lower bound 0 is always valid.
        row_sums = vec(sum(K; dims=2))
        lower = zeros(T, k)

        # Kᵢ = (1/πᵢ) Σ_{j≠i} πⱼ κ(rⱼ). Groups with πⱼ = 0 contribute nothing.
        others = (ones(k, k) - I) * (π .* κ.(row_sums))
        upper = _final_size_with_external.(row_sums, others, π)
    end

    EpidemicBounds(lower, upper)
end

# `t_{r, e/p}`, the final-size upper bound of a group with population fraction `p`, row
# sum `r` and external force `e/p`, and 0 for an empty group.
_final_size_with_external(r, e, p) = p == 0 ? zero(float(r * e / one(p))) : solve_final_size_ext(r, e / p)

# `1 - exp(-(c/p)·y)`, the final size of a group with population fraction `p` and column
# sum `c` under a force of infection `y`, and 0 for an empty group.
_final_size_from_force(c, p, y) = p == 0 ? zero(float(c * y / one(p))) : 1 - exp(-c / p * y)

"""
    final_size_bounds(cm::ContactMatrix; info=:col, transmissibility=1, recovery_rate=1)

Convenience wrapper for `ContactMatrix` inputs.
"""
function final_size_bounds(cm::ContactMatrix; info::Symbol=:col,
                           transmissibility::Real=1, recovery_rate::Real=1)
    K_contact = next_generation_matrix(cm;
        transmissibility=transmissibility, recovery_rate=recovery_rate)
    K_paper = Matrix(transpose(K_contact))
    pop = population(cm)
    π = pop ./ sum(pop)
    final_size_bounds(K_paper, π; info=info)
end

"""
    total_final_size_bounds(K, π; info=:row)

Compute bounds on the total final epidemic fraction τ̄ = Σᵢ πᵢτᵢ.

# Arguments
- `K`: Next-generation matrix (paper convention)
- `π`: Population fractions
- `info`: `:row` (Theorem 3.5) or `:col` (from Theorem 3.3)

# Returns
`EpidemicBounds` with scalar lower and upper bounds on τ̄.
"""
function total_final_size_bounds(K::AbstractMatrix{<:Real}, π::AbstractVector{<:Real};
                                 info::Symbol=:row)
    info in (:row, :col) || throw(ArgumentError("info must be :row or :col"))
    k = length(π)
    size(K) == (k, k) || throw(DimensionMismatch("K must be $k × $k"))
    _validate_population_fractions(π)

    active = findall(x -> x > 0, π)

    if info == :col
        # From Theorem 3.3: weighted sum of per-type bounds
        bounds = final_size_bounds(K, π; info=:col)
        # Both bounds are 0 for groups with πᵢ = 0.
        lo = sum(π .* bounds.lower)
        hi = sum(π .* bounds.upper)
        return EpidemicBounds(lo, hi)
    end

    # Theorem 3.5: known row sums
    row_sums = vec(sum(K; dims=2))

    # Lower bound: min_i(πᵢ · t_{rᵢ})
    lo_vals = π[active] .* solve_final_size_scalar.(row_sums[active])
    lo = minimum(lo_vals)

    # Upper bound τ*: solve for λ* via Eq. (11)
    # Check if all rᵢ ≤ 1 → τ* = 0
    if all(row_sums[i] <= 1.0 for i in active)
        return EpidemicBounds(lo, zero(lo))
    end

    hi = _solve_total_final_size_upper(row_sums, π, active)
    return EpidemicBounds(lo, hi)
end

# Solve for the upper bound τ* on total final size (Theorem 3.5). λ* is found by
# bisection through `_without_derivative` and refined by one Newton step on `h`, which
# carries the derivative with respect to the row sums and `π`.
function _solve_total_final_size_upper(row_sums::AbstractVector{<:Real},
                                       π::AbstractVector{<:Real},
                                       active::Vector{Int})
    λ_root = _without_derivative(_total_final_size_multiplier, row_sums, π, active)
    if isnan(λ_root)
        # h has no root: fall back to the sum of the per-type final sizes.
        return sum(π[active] .* solve_final_size_scalar.(row_sums[active]))
    end
    h, dh = _total_final_size_equation(λ_root, row_sums, π, active)
    λ_star = λ_root - h / dh
    r = row_sums[active]
    sum(π[active] .* max.(zero(λ_star), 1 .- λ_star ./ (1 .+ λ_star .* r)))
end

# h(λ) = LHS(λ) - RHS(λ), with LHS(λ) = Σᵢ πᵢ [log((1 + λrᵢ)/λ)]₊ and
# RHS(λ) = Σᵢ rᵢπᵢ [1 - λ/(1 + λrᵢ)]₊, and its derivative with respect to λ.
function _total_final_size_equation(λ, row_sums, π, active)
    T = typeof(float(λ * first(row_sums) * first(π)))
    h = zero(T)
    dh = zero(T)
    for i in active
        ri, πi = row_sums[i], π[i]
        if log((1 + λ * ri) / λ) > 0
            h += πi * log((1 + λ * ri) / λ)
            dh -= πi / (λ * (1 + λ * ri))
        end
        if 1 - λ / (1 + λ * ri) > 0
            h -= ri * πi * (1 - λ / (1 + λ * ri))
            dh += ri * πi / (1 + λ * ri)^2
        end
    end
    h, dh
end

# The root λ* of `h`, by bisection on λ ∈ (0, large), or NaN if `h` stays positive.
# As λ → 0⁺, LHS → ∞ and RHS stays bounded, so h → +∞. As λ → ∞, LHS → Σᵢ πᵢ [log rᵢ]₊
# and RHS → 0.
function _total_final_size_multiplier(row_sums::AbstractVector{<:Real},
                                      π::AbstractVector{<:Real}, active::Vector{Int})
    h(λ) = first(_total_final_size_equation(λ, row_sums, π, active))
    λ_lo = 1e-10
    λ_hi = 100.0
    while h(λ_hi) > 0 && λ_hi < 1e10
        λ_hi *= 10.0
    end
    h(λ_hi) > 0 && return NaN
    for _ in 1:200
        λ_mid = (λ_lo + λ_hi) / 2
        if h(λ_mid) > 0
            λ_lo = λ_mid
        else
            λ_hi = λ_mid
        end
        (λ_hi - λ_lo) < 1e-12 * λ_lo && break
    end
    (λ_lo + λ_hi) / 2
end

"""
    total_final_size_bounds(cm::ContactMatrix; info=:row, transmissibility=1, recovery_rate=1)

Convenience wrapper for `ContactMatrix` inputs.
"""
function total_final_size_bounds(cm::ContactMatrix; info::Symbol=:row,
                                 transmissibility::Real=1, recovery_rate::Real=1)
    K_contact = next_generation_matrix(cm;
        transmissibility=transmissibility, recovery_rate=recovery_rate)
    K_paper = Matrix(transpose(K_contact))
    pop = population(cm)
    π = pop ./ sum(pop)
    total_final_size_bounds(K_paper, π; info=info)
end

# ---------------------------------------------------------------------------
# Fiber uncertainty: R₀ and final-size ranges over the q-parameter family
# ---------------------------------------------------------------------------

"""
    epidemic_uncertainty(matrices; transmissibility=1, recovery_rate=1)

Compute the range of R₀ and total final size across a collection of contact
matrices (e.g., from sampling or MCMC over the q-parameter fiber).

# Returns
Named tuple with fields `r0::EpidemicBounds` and `final_size::EpidemicBounds`.
"""
function epidemic_uncertainty(matrices::AbstractVector{<:ContactMatrix};
                              transmissibility::Real=1, recovery_rate::Real=1)
    isempty(matrices) && throw(ArgumentError("matrices must be non-empty"))

    # R₀ and the final size are ranged in separate loops, each over a function that
    # returns one number.
    r0_lo = r0_hi = _r0_of(matrices[begin], transmissibility, recovery_rate)
    for k in firstindex(matrices)+1:lastindex(matrices)
        r0 = _r0_of(matrices[k], transmissibility, recovery_rate)
        r0_lo, r0_hi = min(r0_lo, r0), max(r0_hi, r0)
    end
    fs_lo = fs_hi = _total_final_size_of(matrices[begin], transmissibility, recovery_rate)
    for k in firstindex(matrices)+1:lastindex(matrices)
        fs = _total_final_size_of(matrices[k], transmissibility, recovery_rate)
        fs_lo, fs_hi = min(fs_lo, fs), max(fs_hi, fs)
    end

    (r0=EpidemicBounds(r0_lo, r0_hi), final_size=EpidemicBounds(fs_lo, fs_hi))
end

# R₀ of one contact matrix.
function _r0_of(cm::ContactMatrix, transmissibility::Real, recovery_rate::Real)
    K_contact = next_generation_matrix(cm;
        transmissibility=transmissibility, recovery_rate=recovery_rate)
    _spectral_radius(Matrix(transpose(K_contact)))
end

# The total final size Σᵢ πᵢτᵢ of one contact matrix.
function _total_final_size_of(cm::ContactMatrix, transmissibility::Real, recovery_rate::Real)
    K_contact = next_generation_matrix(cm;
        transmissibility=transmissibility, recovery_rate=recovery_rate)
    K_paper = Matrix(transpose(K_contact))
    pop = population(cm)
    π = pop ./ sum(pop)
    sum(π .* solve_final_size_vector(K_paper, π))
end
