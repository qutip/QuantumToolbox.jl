#=
Custom AbstractSciMLOperator types for non-vectorized (matrix-form) superoperator actions.
These operate on density matrices in matrix form (N×N) rather than vectorized (N²) form.
=#

export SpostSuperOperator, SprePostSuperOperator

@doc raw"""
    SpostSuperOperator{T, OpType <: Union{AbstractMatrix, AbstractSciMLOperator}} <: AbstractSciMLOperator{T}

Represents the superoperator ``\mathcal{O}(\hat{B})[\hat{\rho}] = \hat{\rho}\hat{B}`` acting on the **non-vectorized** density matrix ``\hat{\rho}``.

The action is defined as:
```math
\mathcal{O}(\hat{B})[\hat{\rho}] = \hat{\rho} \hat{B}
```

# Fields
- `R`: The operator ``\hat{B}`` (right-multiplier) as an `AbstractSciMLOperator`

See also [`SprePostSuperOperator`](@ref), [`spost`](@ref).
"""
struct SpostSuperOperator{T, OpType <: Union{AbstractMatrix, AbstractSciMLOperator}} <: AbstractSciMLOperator{T}
    R::OpType
    function SpostSuperOperator(R::OpType) where {OpType <: Union{AbstractMatrix, AbstractSciMLOperator}}
        m, n = size(R)
        (m == n) || throw(ArgumentError("The right-multiplier should be a square matrix."))

        T = eltype(R)
        return new{T, OpType}(R)
    end
end

function Base.show(io::IO, L::SpostSuperOperator)
    a, b = size(L)
    return print(io, "SpostSuperOperator($a × $b)")
end

Base.size(op::SpostSuperOperator) = size(op.R)

function LinearAlgebra.mul!(v::AbstractMatrix, op::SpostSuperOperator, u::AbstractMatrix)
    mul!(v, u, op.R)
    return v
end

function LinearAlgebra.mul!(v::AbstractMatrix, op::SpostSuperOperator, u::AbstractMatrix, α::Number, β::Number)
    mul!(v, u, op.R, α, β)
    return v
end

function Base.:*(A::SpostSuperOperator, B::AbstractMatrix)
    C = similar(B, size(A, 1), size(B, 2))
    mul!(C, A, B)
    return C
end

SciMLOperators.isconstant(op::SpostSuperOperator) = isconstant(op.R)
SciMLOperators.iscached(op::SpostSuperOperator) = true  # no cache needed

SciMLOperators.cache_internals(op::SpostSuperOperator, u::AbstractMatrix) = SpostSuperOperator(cache_operator(op.R, u))

function SciMLOperators.update_coefficients!(op::SpostSuperOperator, u, p, t)
    update_coefficients!(op.R, u, p, t)
    return op
end

@doc raw"""
    SprePostSuperOperator{T, LOp <: Union{AbstractMatrix, AbstractSciMLOperator}, ROp <: Union{AbstractMatrix, AbstractSciMLOperator}, CT} <: AbstractSciMLOperator{T}

Represents the superoperator ``\mathcal{O}(\hat{A}, \hat{B})[\hat{\rho}] = \hat{A}\hat{\rho}\hat{B}`` acting on the **non-vectorized** density matrix ``\hat{\rho}``.

The action is defined as:
```math
\mathcal{O}(\hat{A}, \hat{B})[\hat{\rho}] = \hat{A} \hat{\rho} \hat{B}
```

# Fields
- `L`: The operator ``\hat{A}`` (left-multiplier) as an `AbstractSciMLOperator`
- `R`: The operator ``\hat{B}`` (right-multiplier) as an `AbstractSciMLOperator`
- `cache`: A cache matrix for intermediate computation (allocated via [`cache_operator`](@ref))

See also [`SpostSuperOperator`](@ref), [`sprepost`](@ref).
"""
struct SprePostSuperOperator{T, LOp <: Union{AbstractMatrix, AbstractSciMLOperator}, ROp <: Union{AbstractMatrix, AbstractSciMLOperator}, CT} <: AbstractSciMLOperator{T}
    L::LOp
    R::ROp
    cache::CT
    function SprePostSuperOperator(L::LOp, R::ROp, cache::CT = nothing) where {LOp <: Union{AbstractMatrix, AbstractSciMLOperator}, ROp <: Union{AbstractMatrix, AbstractSciMLOperator}, CT}
        m_L, n_L = size(L)
        m_R, n_R = size(R)
        (m_L == n_L == m_R == n_R) ||
            throw(ArgumentError("Both left- and right-multiplier should be square matrices and share the same size."))

        T = promote_type(eltype(L), eltype(R))
        return new{T, LOp, ROp, CT}(L, R, cache)
    end
end

function Base.show(io::IO, L::SprePostSuperOperator)
    a, b = size(L)
    return print(io, "SprePostSuperOperator($a × $b)")
end

Base.size(op::SprePostSuperOperator) = size(op.L)

function LinearAlgebra.mul!(v::AbstractMatrix, op::SprePostSuperOperator, u::AbstractMatrix)
    iscached(op) || throw(ArgumentError("The cache for the SprePostSuperOperator must be initialized before multiplication. Use `cache_operator` to initialize the cache."))
    mul!(op.cache, op.L, u)     # cache = L * u
    mul!(v, op.cache, op.R)     # v = cache * R = L * u * R
    return v
end

function LinearAlgebra.mul!(v::AbstractMatrix, op::SprePostSuperOperator, u::AbstractMatrix, α::Number, β::Number)
    iscached(op) || throw(ArgumentError("The cache for the SprePostSuperOperator must be initialized before multiplication. Use `cache_operator` to initialize the cache."))
    mul!(op.cache, op.L, u)            # cache = L * u
    mul!(v, op.cache, op.R, α, β)     # v = α * (L * u * R) + β * v
    return v
end

function Base.:*(A::SprePostSuperOperator, B::AbstractMatrix)
    iscached(A) || throw(ArgumentError("The cache for the SprePostSuperOperator must be initialized before multiplication. Use `cache_operator` to initialize the cache."))
    C = similar(B, size(A, 1), size(B, 2))
    mul!(C, A, B)
    return C
end

SciMLOperators.isconstant(op::SprePostSuperOperator) = isconstant(op.L) && isconstant(op.R)
SciMLOperators.iscached(op::SprePostSuperOperator) = op.cache !== nothing

function SciMLOperators.update_coefficients!(op::SprePostSuperOperator, u, p, t)
    update_coefficients!(op.L, u, p, t)
    update_coefficients!(op.R, u, p, t)
    return op
end

SciMLOperators.cache_self(op::SprePostSuperOperator, u::AbstractMatrix) = SprePostSuperOperator(op.L, op.R, similar(u))

SciMLOperators.cache_internals(op::SprePostSuperOperator, u::AbstractMatrix) =
    SprePostSuperOperator(cache_operator(op.L, u), cache_operator(op.R, u), op.cache)

SciMLOperators.getcache(op::SprePostSuperOperator) = op.cache

SciMLOperators.adopt_cache(op::SprePostSuperOperator, cache, u::AbstractMatrix) =
    SciMLOperators.cache_internals(SciMLOperators.update_cache(op, cache), u)

# Constant operator with the current values of the coefficients of `op`
_freeze_coefficients(op::AbstractMatrix) = op
_freeze_coefficients(op::AbstractSciMLOperator) = isconstant(op) ? op : MatrixOperator(copy(concretize(op)))
_freeze_coefficients(op::ScaledOperator) = ScaledOperator(convert(Number, op.λ), _freeze_coefficients(op.L))
_freeze_coefficients(op::AddedOperator) = AddedOperator(map(_freeze_coefficients, op.ops))
_freeze_coefficients(op::ComposedOperator) = ComposedOperator(map(_freeze_coefficients, op.ops), op.cache)
_freeze_coefficients(op::SpostSuperOperator) = SpostSuperOperator(_freeze_coefficients(op.R))
_freeze_coefficients(op::SprePostSuperOperator) = SprePostSuperOperator(_freeze_coefficients(op.L), _freeze_coefficients(op.R), op.cache)

#=
Merge an operator into the single matrix A(p, t) = ∑ᵢ λᵢ(p, t) Aᵢ.

In the matrix form, each term of an operator multiplies the N × N density matrix, which is much more expensive than summing the terms first.
=#
struct MatrixSum{CT <: Tuple, MT <: Tuple}
    coefficients::CT
    matrices::MT # with the same sparsity pattern as the output matrix
end

function (S::MatrixSum)(A, u, p, t)
    foreach(λ -> update_coefficients!(λ, u, p, t), S.coefficients)
    return _matrix_sum!(A, S)
end

function _matrix_sum!(A, S::MatrixSum)
    λs = map(λ -> convert(Number, λ), S.coefficients)
    terms = map((λ, Aᵢ) -> Broadcast.broadcasted(*, λ, _stored_values(Aᵢ)), λs, S.matrices)
    Broadcast.materialize!(_stored_values(A), reduce((x, y) -> Broadcast.broadcasted(+, x, y), terms))
    return A
end

_stored_values(A::AbstractMatrix) = A
_stored_values(A::AbstractSparseMatrix) = nonzeros(A)

_merge_terms(A::AbstractMatrix) = A
function _merge_terms(L::AbstractSciMLOperator)
    _is_mergeable(L) || return L

    terms = _get_terms(L)
    terms_td = filter(term -> !_is_constant_term(term), terms)
    terms_const = filter(_is_constant_term, terms)

    isempty(terms_td) && return MatrixOperator(sum(last, terms_const))
    (length(terms_td) == 1 && isempty(terms_const)) && return ScaledOperator(first(terms_td[1]), MatrixOperator(last(terms_td[1])))

    terms_merged = isempty(terms_const) ? terms_td : ((true, sum(last, terms_const)), terms_td...)
    S = MatrixSum(map(first, terms_merged), _align_patterns(map(last, terms_merged)))
    A = similar(first(S.matrices), eltype(L))
    return MatrixOperator(_matrix_sum!(A, S); update_func! = S)
end

_is_mergeable(::AbstractSciMLOperator) = false
_is_mergeable(L::MatrixOperator) = isconstant(L)
_is_mergeable(L::ScaledOperator) = _is_mergeable(L.L)
_is_mergeable(L::Union{AddedOperator, ComposedOperator}) = all(_is_mergeable, L.ops)

# The terms (λᵢ, Aᵢ) of an operator, where λᵢ = true if the term is constant
_get_terms(L::MatrixOperator) = ((true, _materialize(L.A)),)
_get_terms(L::AddedOperator) = _join_tuples(map(_get_terms, L.ops))
_get_terms(L::ComposedOperator) = _mul_terms(map(_get_terms, L.ops)...)
function _get_terms(L::ScaledOperator)
    return map(_get_terms(L.L)) do (λ, A)
        isconstant(L.λ) ? (λ, convert(Number, L.λ) * A) : (_mul_coefficients(L.λ, λ), A)
    end
end

_mul_terms(xs::Tuple) = xs
_mul_terms(xs::Tuple, ys::Tuple, zs::Tuple...) = _mul_terms(_mul_terms(xs, ys), zs...)
_mul_terms(xs::Tuple, ys::Tuple) = _join_tuples(map(((λ, A),) -> map(((μ, B),) -> (_mul_coefficients(λ, μ), A * B), ys), xs))

_mul_coefficients(λ, μ) = λ isa Bool ? μ : (μ isa Bool ? λ : λ * μ)

_is_constant_term((λ, A)::Tuple) = λ isa Bool

_materialize(A::AbstractMatrix) = A
_materialize(A::Union{Adjoint, Transpose}) = copy(A)

_join_tuples(xs::Tuple) = reduce((x, y) -> (x..., y...), xs)

# Store the matrices with the union of their sparsity patterns, so that they can be summed by using only their stored values
_align_patterns(As::Tuple) = _align_patterns(reduce(+, As), As)
_align_patterns(A_sum::AbstractMatrix, As::Tuple) = map(A -> convert(typeof(A_sum), A), As)
_align_patterns(A_sum::AbstractSparseMatrix, As::Tuple) = map(A -> A + zero(eltype(A_sum)) * A_sum, As)
function _align_patterns(A_sum::SparseMatrixCSC, As::Tuple) # the sum of `SparseMatrixCSC` drops the zeros
    As_sparse = map(SparseMatrixCSC, As)
    pattern = mapreduce(A -> _fill_stored_values(A, 1), +, As_sparse)
    return map(As_sparse) do A
        B = _fill_stored_values(pattern, zero(eltype(A)))
        for (i, j, v) in zip(findnz(A)...)
            B[i, j] = v
        end
        return B
    end
end

_fill_stored_values(A::SparseMatrixCSC, x) = SparseMatrixCSC(size(A)..., copy(A.colptr), copy(A.rowval), fill(x, nnz(A)))
