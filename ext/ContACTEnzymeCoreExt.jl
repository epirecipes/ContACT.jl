module ContACTEnzymeCoreExt

using ContACT
using EnzymeCore
using EnzymeCore.EnzymeRules
using LinearAlgebra: dot

# Forward and reverse rules for the spectral radius through the dominant eigenpair
# (see `ContACT._dominant_eigentriple`): `dρ = vᵀ dX u` and `X̄ = ρ̄ · v uᵀ`.

const SpectralRadius = Const{typeof(ContACT._spectral_radius)}

# Reading the groups out of a Catlab `FinFunction` is index bookkeeping with no
# derivative. Enzyme cannot see this through Catlab's internals on its own.
EnzymeRules.inactive(::typeof(ContACT._injection_values), args...) = nothing
EnzymeRules.inactive(::typeof(ContACT._refinement_map), args...) = nothing

# A root found by iteration, whose derivative a Newton step supplies.
EnzymeRules.inactive(::typeof(ContACT._without_derivative), args...) = nothing

function EnzymeRules.forward(config::EnzymeRules.FwdConfig, ::SpectralRadius,
                             ::Type{RT}, X::Annotation{<:AbstractMatrix{<:Real}}) where {RT}
    ρ, u, v = ContACT._dominant_eigentriple(X.val)
    N = EnzymeRules.width(config)
    dρ = if X isa Const
        N == 1 ? zero(ρ) : ntuple(_ -> zero(ρ), Val(N))
    elseif N == 1
        dot(v, X.dval * u)
    else
        ntuple(k -> dot(v, X.dval[k] * u), Val(N))
    end
    if EnzymeRules.needs_primal(config) && EnzymeRules.needs_shadow(config)
        N == 1 ? Duplicated(ρ, dρ) : BatchDuplicated(ρ, dρ)
    elseif EnzymeRules.needs_shadow(config)
        dρ
    elseif EnzymeRules.needs_primal(config)
        ρ
    else
        nothing
    end
end

function EnzymeRules.augmented_primal(config::EnzymeRules.RevConfig, ::SpectralRadius,
                                      ::Type{RT}, X::Annotation{<:AbstractMatrix{<:Real}}) where {RT}
    ρ, u, v = ContACT._dominant_eigentriple(X.val)
    primal = EnzymeRules.needs_primal(config) ? ρ : nothing
    EnzymeRules.AugmentedReturn(primal, nothing, (u, v))
end

function EnzymeRules.reverse(config::EnzymeRules.RevConfig, ::SpectralRadius,
                             dret::Active, tape, X::Annotation{<:AbstractMatrix{<:Real}})
    if !(X isa Const)
        u, v = tape
        N = EnzymeRules.width(config)
        if N == 1
            X.dval .+= dret.val .* v .* transpose(u)
        else
            for k in 1:N
                X.dval[k] .+= dret.val[k] .* v .* transpose(u)
            end
        end
    end
    (nothing,)
end

EnzymeRules.reverse(::EnzymeRules.RevConfig, ::SpectralRadius, ::Type{<:Const}, tape,
                    ::Annotation{<:AbstractMatrix{<:Real}}) = (nothing,)

end
