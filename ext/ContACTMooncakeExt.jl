module ContACTMooncakeExt

using ContACT
using ChainRulesCore
using Mooncake

# Uses the reverse rule in ContACTChainRulesCoreExt.
Mooncake.@from_rrule(
    Mooncake.DefaultCtx,
    Tuple{typeof(ContACT._spectral_radius), Matrix{P}} where {P<:Base.IEEEFloat},
)

# A root found by iteration, whose derivative a Newton step supplies.
Mooncake.@zero_adjoint Mooncake.DefaultCtx Tuple{typeof(ContACT._without_derivative), Vararg}
Mooncake.@zero_adjoint Mooncake.DefaultCtx Tuple{typeof(ContACT._refinement_map), Vararg}

end
