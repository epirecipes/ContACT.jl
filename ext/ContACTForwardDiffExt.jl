module ContACTForwardDiffExt

using ContACT
using ForwardDiff

# First-order derivative of the spectral radius through the dominant eigenpair
# (see `ContACT._dominant_eigentriple`): `dρ = vᵀ dX u`, applied to each partial.
# Nested `Dual`s (second derivatives) are not handled.
function ContACT._spectral_radius(X::AbstractMatrix{<:ForwardDiff.Dual{T,V,N}}) where {T,V,N}
    ρ, u, v = ContACT._dominant_eigentriple(ForwardDiff.value.(X))
    ∂ = zero(ForwardDiff.Partials{N,typeof(ρ)})
    for j in axes(X, 2), i in axes(X, 1)
        ∂ += (v[i] * u[j]) * ForwardDiff.partials(X[i, j])
    end
    ForwardDiff.Dual{T}(ρ, ∂)
end

# The values of `Dual`s, for `ContACT._without_derivative`.
ContACT._primal_values(x::ForwardDiff.Dual) = ContACT._primal_values(ForwardDiff.value(x))
ContACT._primal_values(x::AbstractArray{<:ForwardDiff.Dual}) =
    ContACT._primal_values(ForwardDiff.value.(x))

end
