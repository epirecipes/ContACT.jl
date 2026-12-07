module ContACTReverseDiffExt

using ContACT
using ReverseDiff

# The spectral radius is recorded as one instruction. Its derivative is `v uᵀ`, from the
# dominant eigenvectors (see `ContACT._dominant_eigentriple`), which the instruction keeps
# in its cache. Running the tape forward recomputes the value and the eigenvectors at the
# current input, so a compiled tape gives the gradient at the point it is run at, not at
# the point it was recorded at. One method covers both a tracked array and a plain array
# of tracked numbers, as built by `next_generation_matrix` from a tracked transmissibility.
const _SR = typeof(ContACT._spectral_radius)

function ContACT._spectral_radius(X::AbstractMatrix{<:ReverseDiff.TrackedReal})
    tp = ReverseDiff.tape(X)
    ρ, u, v = ContACT._dominant_eigentriple(ReverseDiff.value(X))
    out = ReverseDiff.track(ρ, tp)
    ReverseDiff.record!(tp, ReverseDiff.SpecialInstruction, ContACT._spectral_radius,
                        X, out, Ref((u, v)))
    out
end

@noinline function ReverseDiff.special_forward_exec!(
        instruction::ReverseDiff.SpecialInstruction{_SR})
    X = instruction.input
    ReverseDiff.pull_value!(X)
    ρ, u, v = ContACT._dominant_eigentriple(ReverseDiff.value(X))
    ReverseDiff.value!(instruction.output, ρ)
    instruction.cache[] = (u, v)
    nothing
end

@noinline function ReverseDiff.special_reverse_exec!(
        instruction::ReverseDiff.SpecialInstruction{_SR})
    output = instruction.output
    u, v = instruction.cache[]
    ReverseDiff.increment_deriv!(instruction.input, ReverseDiff.deriv(output) .* v .* transpose(u))
    ReverseDiff.unseed!(output)
    nothing
end

# The final-size solvers find a root by bisection. Recorded operation by operation, the
# bisection's result would be stored on the tape as a constant, and a compiled tape
# replayed at another point would reuse it. `ForwardOptimize` records each solver as one
# instruction, recomputed with ForwardDiff whenever the tape is run.
const _TR = ReverseDiff.TrackedReal
ContACT.solve_final_size_scalar(α::_TR) =
    ReverseDiff.ForwardOptimize(ContACT.solve_final_size_scalar)(α)
ContACT.solve_final_size_ext(α::_TR, γ::Real) =
    ReverseDiff.ForwardOptimize(ContACT.solve_final_size_ext)(α, γ)
ContACT.solve_final_size_ext(α::Real, γ::_TR) =
    ReverseDiff.ForwardOptimize(ContACT.solve_final_size_ext)(α, γ)
ContACT.solve_final_size_ext(α::_TR, γ::_TR) =
    ReverseDiff.ForwardOptimize(ContACT.solve_final_size_ext)(α, γ)

end
