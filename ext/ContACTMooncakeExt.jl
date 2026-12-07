module ContACTMooncakeExt

using ContACT
using ChainRulesCore
using Mooncake

# Uses the reverse rule in ContACTChainRulesCoreExt.
Mooncake.@from_rrule(
    Mooncake.DefaultCtx,
    Tuple{typeof(ContACT._spectral_radius), Matrix{P}} where {P<:Base.IEEEFloat},
)

end
