module ContACTChainRulesCoreExt

using ContACT
using ChainRulesCore
using LinearAlgebra: dot

# Forward and reverse rules for the spectral radius through the dominant eigenpair
# (see `ContACT._dominant_eigentriple`): `dρ = vᵀ dX u` and `X̄ = ρ̄ · v uᵀ`.

function ChainRulesCore.frule((_, Ẋ), ::typeof(ContACT._spectral_radius),
                              X::AbstractMatrix{<:Real})
    ρ, u, v = ContACT._dominant_eigentriple(X)
    ρ, dot(v, unthunk(Ẋ) * u)
end

function ChainRulesCore.rrule(::typeof(ContACT._spectral_radius), X::AbstractMatrix{<:Real})
    ρ, u, v = ContACT._dominant_eigentriple(X)
    project_X = ProjectTo(X)
    spectral_radius_pullback(ρ̄) = (NoTangent(), project_X(unthunk(ρ̄) * v * transpose(u)))
    ρ, spectral_radius_pullback
end

# A root found by iteration, whose derivative a Newton step supplies.
ChainRulesCore.@non_differentiable ContACT._without_derivative(::Any...)
ChainRulesCore.@non_differentiable ContACT._refinement_map(::Any...)

end
