#=
Split a constant operator into the entries stored in its matrices, and a function which rebuilds the operator from them.

The adjoint methods of SciMLSensitivity.jl differentiate with respect to the parameters of the ODE, so this allows to use
the entries as parameters.
=#

_destructure(A::DenseMatrix) = (vec(A), Base.Fix2(reshape, size(A)))
function _destructure(A::SparseMatrixCSC)
    (; m, n, colptr, rowval) = A
    return nonzeros(A), x -> SparseMatrixCSC{eltype(x), eltype(colptr)}(m, n, colptr, rowval, x)
end
_destructure(A::Adjoint) = _destructure(adjoint, parent(A))

_destructure(L::MatrixOperator) = _destructure(MatrixOperator, L.A)
_destructure(L::ScaledOperator) = _destructure(MatrixOperator, convert(AbstractMatrix, L))
_destructure(L::AddedOperator) = _destructure((ops...) -> AddedOperator(ops), L.ops...)
_destructure(L::SpostSuperOperator) = _destructure(SpostSuperOperator, L.R)
function _destructure(L::SprePostSuperOperator)
    cache = L.cache
    return _destructure((A, B) -> SprePostSuperOperator(A, B, cache), L.L, L.R)
end

# The operator is `f(A)` or `f(As...)`
function _destructure(f, A)
    entries, restore = _destructure(A)
    return entries, f ∘ restore
end
function _destructure(f, As...)
    parts = map(_destructure, As)
    entries, restores = map(first, parts), map(last, parts)
    stops = cumsum(map(length, entries))
    ranges = map((x, stop) -> (stop - length(x) + 1):stop, entries, stops)
    return vcat(entries...), x -> f(map((restore, r) -> restore(x[r]), restores, ranges)...)
end
