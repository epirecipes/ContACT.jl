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

# `ContACT._without_derivative` is recorded as one instruction that recomputes `f` on
# the current values of its arguments whenever the tape is run, and passes no
# derivative back to them.
ContACT._is_reversediff_tracked(::_TR) = true
ContACT._is_reversediff_tracked(::AbstractArray{<:_TR}) = true

function ContACT._record_without_derivative(f, args...)
    tp = ReverseDiff.tape(args...)
    out = ReverseDiff.track(f(map(ReverseDiff.value, args)...), tp)
    ReverseDiff.record!(tp, ReverseDiff.SpecialInstruction, ContACT._without_derivative,
                        args, out, f)
    out
end

@noinline function ReverseDiff.special_forward_exec!(
        instruction::ReverseDiff.SpecialInstruction{typeof(ContACT._without_derivative)})
    args = instruction.input
    foreach(ReverseDiff.pull_value!, args)
    ReverseDiff.value!(instruction.output, instruction.cache(map(ReverseDiff.value, args)...))
    nothing
end

@noinline function ReverseDiff.special_reverse_exec!(
        instruction::ReverseDiff.SpecialInstruction{typeof(ContACT._without_derivative)})
    ReverseDiff.unseed!(instruction.output)
    nothing
end

end
