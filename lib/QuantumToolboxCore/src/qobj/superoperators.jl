#=
Functions for generating (common) quantum super-operators.
=#

export spre, spost, sprepost, liouvillian, lindblad_dissipator

# intrinsic functions for super-operators
## keep these because they take AbstractMatrix as input and ensure the output is sparse matrix
_spre(A::AbstractMatrix{T}) where {T} = kron(Eye{T}(size(A, 1)), A)
_spost(B::AbstractMatrix{T}) where {T} = kron(transpose(B), Eye{T}(size(B, 1)))
_spost(B::Adjoint{T, <:AbstractMatrix}) where {T} = kron(conj(parent(B)), Eye{T}(size(parent(B), 1))) # avoiding nested Transpose{Adjoint} wrapper
_sprepost(A::AbstractMatrix, B::AbstractMatrix) = kron(transpose(B), A)
_sprepost(A::AbstractMatrix, B::Adjoint) = kron(conj(parent(B)), A) # avoiding nested Transpose{Adjoint} wrapper
_sprepost(A, B) = _spre(A) * _spost(B) # for any other input types

## if input is AbstractSciMLOperator
## some of them are optimized to speed things up
## the rest of the SciMLOperators will just use lazy tensor (and prompt a warning)
_spre(A::MatrixOperator) = MatrixOperator(_spre(A.A))
_spre(A::ScaledOperator) = ScaledOperator(A.λ, _spre(A.L))
_spre(A::AddedOperator) = AddedOperator(map(op -> _spre(op), A.ops))
_spre(A::ComposedOperator) = ComposedOperator(map(_spre, A.ops), nothing)
function _spre(A::AbstractSciMLOperator{T}) where {T}
    Id = Eye{T}(size(A, 1))
    _lazy_tensor_warning(Id, A)
    return kron(Id, A)
end

_spost(B::MatrixOperator) = MatrixOperator(_spost(B.A))
_spost(B::ScaledOperator) = ScaledOperator(B.λ, _spost(B.L))
_spost(B::AddedOperator) = AddedOperator(map(op -> _spost(op), B.ops))
_spost(B::ComposedOperator) = ComposedOperator(map(_spost, reverse(B.ops)), nothing)
function _spost(B::AbstractSciMLOperator{T}) where {T}
    B_T = transpose(B)
    Id = Eye{T}(size(B, 1))
    _lazy_tensor_warning(B_T, Id)
    return kron(B_T, Id)
end

## intrinsic liouvillian
function _liouvillian(
        H::MT,
        ::Val{assume_hermitian},
    ) where {MT <: Union{AbstractMatrix, AbstractSciMLOperator}, assume_hermitian}
    H_spre = _spre(H)
    H_spost = assume_hermitian ? _spost(H) : _spost(H')
    return -1im * (H_spre - H_spost)
end
function _liouvillian(H::MatrixOperator, assume_hermitian::Val)
    isconstant(H) ||
        throw(ArgumentError("The given Hamiltonian for constructing Liouvillian must be constant MatrixOperator."))
    return MatrixOperator(_liouvillian(H.A, assume_hermitian))
end
_liouvillian(H::ScaledOperator, assume_hermitian::Val{true}) = ScaledOperator(H.λ, _liouvillian(H.L, assume_hermitian))
_liouvillian(H::AddedOperator, assume_hermitian::Val) =
    AddedOperator(map(op -> _liouvillian(op, assume_hermitian), H.ops))

# Product of two operators, where the constant matrices are multiplied only once and only the coefficients stay lazy
_nonlazy_mul(A, B) = A * B
_nonlazy_mul(A::MatrixOperator, B::MatrixOperator) = isconstant(A) && isconstant(B) ? MatrixOperator(A.A * B.A) : A * B
_nonlazy_mul(A::ScaledOperator, B::ScaledOperator) = ScaledOperator(A.λ * B.λ, _nonlazy_mul(A.L, B.L))

# intrinsic lindblad_dissipator
function _lindblad_dissipator(O::MT) where {MT <: Union{AbstractMatrix, AbstractSciMLOperator}}
    Od_O = O' * O
    return _sprepost(O, O') - (_spre(Od_O) + _spost(Od_O)) / 2
end
_lindblad_dissipator(O::MatrixOperator) = MatrixOperator(_lindblad_dissipator(O.A))
_lindblad_dissipator(O::ScaledOperator) = ScaledOperator(conj(O.λ) * O.λ, _lindblad_dissipator(O.L))

@doc raw"""
    spre(A::AbstractQuantumObject; matrix_form::Union{Bool, Val} = Val(false))

Returns the [`SuperOperator`](@ref) form of `A` acting on the left of the density matrix operator: ``\mathcal{O} \left(\hat{A}\right) \left[ \hat{\rho} \right] = \hat{A} \hat{\rho}``. The `matrix_form` keyword argument controls the output format of the superoperator:
- If `matrix_form = Val(false)` (default), the output is a [`SuperOperator`](@ref), acting on **vectorized** density matrices.
- If `matrix_form = Val(true)`, the output is a [`SuperOperatorMatrixForm`](@ref), acting on **non-vectorized** density matrices.

In the default vectorized form, the density matrix is an [`OperatorKet`](@ref), ``|\hat{\rho}\rangle\!\rangle``, and left multiplication is represented by the matrix ``\hat{\mathbb{1}} \otimes \hat{A}``:

```math
\mathcal{O} \left(\hat{A}\right) \left[ \hat{\rho} \right] = \hat{\mathbb{1}} \otimes \hat{A} ~ |\hat{\rho}\rangle\!\rangle
```
(see the section in documentation: [Superoperators and Vectorized Operators](@ref doc:Superoperators-and-Vectorized-Operators) for more details)

See also [`spost`](@ref) and [`sprepost`](@ref).
"""
function spre(A::AbstractQuantumObject{Operator}; matrix_form::Union{Bool, Val} = Val(false))
    if getVal(matrix_form)
        return QuantumObjectEvolution(A.data, SuperOperatorMatrixForm(), A.dimensions)
    else
        Lspace = LiouvilleSpace(A.dimensions)
        return get_typename_wrapper(A)(_spre(A.data), SuperOperator(), Dimensions(Lspace, Lspace))
    end
end

@doc raw"""
    spost(B::AbstractQuantumObject{Operator}; matrix_form::Union{Bool, Val} = Val(false))

Returns the [`SuperOperator`](@ref) form of `B` acting on the right of the density matrix operator: ``\mathcal{O} \left(\hat{B}\right) \left[ \hat{\rho} \right] = \hat{\rho} \hat{B}``. The `matrix_form` keyword argument controls the output format of the superoperator:
- If `matrix_form = Val(false)` (default), the output is a [`SuperOperator`](@ref), acting on **vectorized** density matrices.
- If `matrix_form = Val(true)`, the output is a [`SuperOperatorMatrixForm`](@ref), acting on **non-vectorized** density matrices.

In the default vectorized form, the density matrix is an [`OperatorKet`](@ref), ``|\hat{\rho}\rangle\!\rangle``, and right multiplication is represented by the matrix ``\hat{B}^T \otimes \hat{\mathbb{1}}``:

```math
\mathcal{O} \left(\hat{B}\right) \left[ \hat{\rho} \right] = \hat{B}^T \otimes \hat{\mathbb{1}} ~ |\hat{\rho}\rangle\!\rangle
```
(see the section in documentation: [Superoperators and Vectorized Operators](@ref doc:Superoperators-and-Vectorized-Operators) for more details)

See also [`spre`](@ref) and [`sprepost`](@ref).
"""
function spost(B::AbstractQuantumObject{Operator}; matrix_form::Union{Bool, Val} = Val(false))
    if getVal(matrix_form)
        return QuantumObjectEvolution(SpostSuperOperator(B.data), SuperOperatorMatrixForm(), B.dimensions)
    else
        Lspace = LiouvilleSpace(B.dimensions)
        return get_typename_wrapper(B)(_spost(B.data), SuperOperator(), Dimensions(Lspace, Lspace))
    end
end

@doc raw"""
    sprepost(A::AbstractQuantumObject{Operator}, B::AbstractQuantumObject{Operator}; matrix_form::Union{Bool, Val} = Val(false))

Returns the [`SuperOperator`](@ref) form of `A` and `B` acting on the left and right of the density matrix operator, respectively: ``\mathcal{O} \left( \hat{A}, \hat{B} \right) \left[ \hat{\rho} \right] = \hat{A} \hat{\rho} \hat{B}``. The `matrix_form` keyword argument controls the output format of the superoperator:
- If `matrix_form = Val(false)` (default), the output is a [`SuperOperator`](@ref), acting on **vectorized** density matrices.
- If `matrix_form = Val(true)`, the output is a [`SuperOperatorMatrixForm`](@ref), acting on **non-vectorized** density matrices.

In the default vectorized form, the density matrix is an [`OperatorKet`](@ref), ``|\hat{\rho}\rangle\!\rangle``, and the combined action is represented by the matrix ``\hat{B}^T \otimes \hat{A}``:

```math
\mathcal{O} \left(\hat{A}, \hat{B}\right) \left[ \hat{\rho} \right] = \hat{B}^T \otimes \hat{A} ~ |\hat{\rho}\rangle\!\rangle = \textrm{spre}(\hat{A}) * \textrm{spost}(\hat{B}) ~ |\hat{\rho}\rangle\!\rangle
```
(see the section in documentation: [Superoperators and Vectorized Operators](@ref doc:Superoperators-and-Vectorized-Operators) for more details)

See also [`spre`](@ref) and [`spost`](@ref).
"""
function sprepost(A::AbstractQuantumObject{Operator}, B::AbstractQuantumObject{Operator}; matrix_form::Union{Bool, Val} = Val(false))
    check_dimensions(A, B)
    if getVal(matrix_form)
        return QuantumObjectEvolution(SprePostSuperOperator(A.data, B.data), SuperOperatorMatrixForm(), A.dimensions)
    else
        Lspace = LiouvilleSpace(A.dimensions)
        return promote_op_type(A, B)(_sprepost(A.data, B.data), SuperOperator(), Dimensions(Lspace, Lspace))
    end
end

@doc raw"""
    lindblad_dissipator(O::AbstractQuantumObject; matrix_form::Union{Bool, Val} = Val(false))

Returns the Lindblad [`SuperOperator`](@ref) defined as

```math
\mathcal{D} \left( \hat{O} \right) \left[ \hat{\rho} \right] = \frac{1}{2} \left( 2 \hat{O} \hat{\rho} \hat{O}^\dagger - 
\hat{O}^\dagger \hat{O} \hat{\rho} - \hat{\rho} \hat{O}^\dagger \hat{O} \right)
```

The `matrix_form` keyword argument controls the output format of the superoperator:
- If `matrix_form = Val(false)` (default), the output is a [`SuperOperator`](@ref), acting on **vectorized** density matrices.
- If `matrix_form = Val(true)`, the output is a [`SuperOperatorMatrixForm`](@ref), acting on **non-vectorized** density matrices.

See also [`spre`](@ref), [`spost`](@ref), and [`sprepost`](@ref).
"""
function lindblad_dissipator(O::AbstractQuantumObject{Operator}; matrix_form::Union{Bool, Val} = Val(false))
    if getVal(matrix_form)
        Od_O = _nonlazy_mul(O.data', O.data) / 2
        O_spre = Od_O
        O_spost = SpostSuperOperator(Od_O)
        O_sprepost = SprePostSuperOperator(O.data, O.data')
        return QuantumObjectEvolution(O_sprepost - O_spre - O_spost, SuperOperatorMatrixForm(), O.dimensions)
    else
        Lspace = LiouvilleSpace(O.dimensions)
        return get_typename_wrapper(O)(_lindblad_dissipator(O.data), SuperOperator(), Dimensions(Lspace, Lspace))
    end
end

# It is already a SuperOperator
lindblad_dissipator(O::AbstractQuantumObject{SuperOperator}; kwargs...) = O

@doc raw"""
    liouvillian(
        H::Union{AbstractQuantumObject,Nothing},
        c_ops::Union{Nothing,AbstractVector,Tuple}=nothing;
        assume_hermitian::Union{Bool,Val} = Val(true),
        matrix_form::Union{Bool, Val} = Val(false)
    )

Construct the Liouvillian [`SuperOperator`](@ref) for a system Hamiltonian ``\hat{H}`` and a set of collapse operators ``\{\hat{C}_n\}_n``.
Pass `H = nothing` to construct a purely dissipative Liouvillian from `c_ops`.

By default, when the Hamiltonian `H` is assumed to be Hermitian [`assume_hermitian = Val(true)` or `true`], the Liouvillian [`SuperOperator`](@ref) is defined as :

```math
\mathcal{L} [\cdot] = -i\left(\hat{H}[\cdot] - [\cdot]\hat{H}\right) + \sum_n \mathcal{D}(\hat{C}_n) [\cdot],
```

otherwise [`assume_hermitian = Val(false)` or `false`],

```math
\mathcal{L} [\cdot] = -i\left(\hat{H}[\cdot] - [\cdot]\hat{H}^\dagger\right) + \sum_n \mathcal{D}(\hat{C}_n) [\cdot],
```

where 

```math
\mathcal{D}(\hat{C}_n) [\cdot] = \hat{C}_n [\cdot] \hat{C}_n^\dagger - \frac{1}{2} \hat{C}_n^\dagger \hat{C}_n [\cdot] - \frac{1}{2} [\cdot] \hat{C}_n^\dagger \hat{C}_n
```

The `matrix_form` keyword argument controls the output format of the superoperator:
- If `matrix_form = Val(false)` (default), the output is a [`SuperOperator`](@ref), acting on **vectorized** density matrices.
- If `matrix_form = Val(true)`, the output is a [`SuperOperatorMatrixForm`](@ref), acting on **non-vectorized** density matrices.

Matrix form keeps an ``N \times N`` density matrix and represents left/right actions lazily instead of materializing the full ``N^2 \times N^2`` Liouville-space matrix. It is most useful for large Hilbert spaces, sparse operators, GPU calculations, and poorly sparse Liouvillians. For small or dense systems, the default vectorized form can be faster because it has less operator-composition overhead.

See [Matrix-form evolution](@ref doc-TE:Matrix-form-evolution) for a complete solver example.

See also [`spre`](@ref), [`spost`](@ref), and [`lindblad_dissipator`](@ref).

!!! warning "Beware of type-stability!"
    If you want to keep type stability, use `Val` values for `assume_hermitian` and `matrix_form`, for example `assume_hermitian = Val(true)` and `matrix_form = Val(false)`. See [this link](https://docs.julialang.org/en/v1/manual/performance-tips/#man-performance-value-type) and the [related Section](@ref doc:Type-Stability) for more details.
"""
function liouvillian(
        H::AbstractQuantumObject{OpType},
        c_ops::Union{Nothing, AbstractVector, Tuple} = nothing;
        assume_hermitian::Union{Bool, Val} = Val(true),
        matrix_form::Union{Bool, Val} = Val(false)
    ) where {OpType <: Union{Operator, <:SuperOperatorType}}
    if getVal(matrix_form)
        (issupermatform(H) && isnothing(c_ops)) && return H
        isoper(H) || throw(ArgumentError("The Hamiltonian must be an Operator for constructing Liouvillian in matrix form."))

        H_eff_spre_data = issupermatform(H) ? H.data : -im * H.data
        H_eff_spost_data = if getVal(assume_hermitian)
            issupermatform(H) ? H.data : im * H.data
        else
            issupermatform(H) ? H.data : im * H.data'
        end

        if isnothing(c_ops)
            H_eff_spre = QuantumObjectEvolution(H_eff_spre_data, SuperOperatorMatrixForm(), H.dimensions)
            H_eff_spost = QuantumObjectEvolution(SpostSuperOperator(H_eff_spost_data), SuperOperatorMatrixForm(), H.dimensions)
            return H_eff_spre + H_eff_spost
        else
            c_ops_sum_data = sum(op -> _nonlazy_mul(op.data', op.data), c_ops)

            H_eff_spre = QuantumObjectEvolution(H_eff_spre_data - c_ops_sum_data / 2, SuperOperatorMatrixForm(), H.dimensions)
            H_eff_spost = QuantumObjectEvolution(SpostSuperOperator(H_eff_spost_data - c_ops_sum_data / 2), SuperOperatorMatrixForm(), H.dimensions)
            H_eff_sprepost = _sum_lindblad_sprepost_terms(c_ops)

            return H_eff_spre + H_eff_spost + H_eff_sprepost
        end
    else
        Lspace = LiouvilleSpace(H.dimensions)
        L = if isoper(H)
            get_typename_wrapper(H)(_liouvillian(H.data, makeVal(assume_hermitian)), SuperOperator(), Dimensions(Lspace, Lspace))
        elseif issuper(H)
            H
        else
            throw(ArgumentError("A matrix-form SuperOperator cannot be converted to vector form."))
        end

        !isnothing(c_ops) && return L + _sum_lindblad_dissipators(c_ops)

        return L
    end
end

liouvillian(
    H::Nothing,
    c_ops::AbstractVecOrTuple;
    matrix_form::Union{Bool, Val} = Val(false),
    kwargs...,
) = _sum_lindblad_dissipators(c_ops, makeVal(matrix_form))
liouvillian(H::Nothing, c_ops::Nothing; kwargs...) = 0
liouvillian(H::AbstractQuantumObject{<:SuperOperatorType}; kwargs...) = H

_sum_lindblad_dissipators(c_ops) = _sum_lindblad_dissipators(c_ops, Val(false))
_sum_lindblad_dissipators(c_ops::Nothing, matrix_form::Val) = 0
function _sum_lindblad_dissipators(c_ops::AbstractVector, matrix_form::Val)
    isempty(c_ops) && return 0
    return mapreduce(op -> lindblad_dissipator(op; matrix_form = matrix_form), +, c_ops)
end

# Help the compiler to unroll the sum at compile time
@generated function _sum_lindblad_dissipators(c_ops::Tuple, matrix_form::Val)
    N = length(c_ops.parameters)
    if N == 0
        return :(0)
    end
    ex = :(lindblad_dissipator(c_ops[1]; matrix_form = matrix_form))
    for i in 2:N
        ex = :($ex + lindblad_dissipator(c_ops[$i]; matrix_form = matrix_form))
    end
    return ex
end

function _sum_lindblad_sprepost_terms(c_ops::AbstractVector)
    Op_data = sum(c_ops; init = 0) do op
        O = op.data
        SprePostSuperOperator(O, O')
    end

    return QuantumObjectEvolution(Op_data, SuperOperatorMatrixForm(), first(c_ops).dimensions)
end

function _sum_lindblad_sprepost_terms(c_ops::Tuple)
    N = length(c_ops)
    N == 0 && return 0
    Op_data = ntuple(Val(N)) do i
        O = c_ops[i].data
        SprePostSuperOperator(O, O')
    end
    return QuantumObjectEvolution(AddedOperator(Op_data), SuperOperatorMatrixForm(), first(c_ops).dimensions)
end
