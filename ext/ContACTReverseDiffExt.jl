module ContACTReverseDiffExt

using ContACT
using ChainRulesCore
using ReverseDiff

# A tracked array uses the reverse rule in ContACTChainRulesCoreExt.
ReverseDiff.@grad_from_chainrules ContACT._spectral_radius(X::ReverseDiff.TrackedArray)

# A plain array of tracked numbers, as built by `next_generation_matrix` from a tracked
# transmissibility, cannot use that rule. Its derivative is `v uᵀ` (see
# `ContACT._dominant_eigentriple`), recorded by adding `Σ v_i u_j (X_ij - X⁰_ij)` to `ρ`:
# that sum has value exactly zero and gradient `v uᵀ`. `X0` is built with a
# comprehension because broadcasting over tracked numbers produces a tracked array.
function ContACT._spectral_radius(X::AbstractMatrix{<:ReverseDiff.TrackedReal})
    X0 = [ReverseDiff.value(x) for x in X]
    ρ, u, v = ContACT._dominant_eigentriple(X0)
    ρ + sum(v[i] * u[j] * (X[i, j] - X0[i, j]) for i in axes(X, 1), j in axes(X, 2))
end

end
