module QuantumToolboxCoreCUDAExt

using QuantumToolboxCore
import QuantumToolboxCore: getVal, makeVal

import Adapt: Adapt, adapt
import CUDACore: CUDACore, CuArray, CuArrayKernelAdaptor
import cuSPARSE: cuSPARSE, CuSparseVector, CuSparseMatrixCSC, CuSparseMatrixCSR, CuSparseVecOrMat
import SparseArrays: nonzeros, sparse

# `cu(A)` uses `CuArrayKernelAdaptor`, which converts `Float64` to `Float32`.
# For quantum objects, we keep the element type, so `cu` only moves the data to the GPU.
struct CuArrayEltypePreservingAdaptor{M} end

Adapt.adapt_storage(::CuArrayEltypePreservingAdaptor{M}, xs::AbstractArray{T, N}) where {T, N, M} =
    adapt(CuArray{T, N, M}, xs)
Adapt.adapt_storage(::CuArrayEltypePreservingAdaptor, xs::CuSparseVecOrMat) = xs # already on the GPU

Adapt.adapt_structure(::CuArrayKernelAdaptor{M}, A::AbstractQuantumObject) where {M} =
    adapt(CuArrayEltypePreservingAdaptor{M}(), A)

# Conversion to a specific (dense or sparse) GPU array type, similar to `SparseMatrixCSC(A)` for CPU arrays
for AType in (:CuArray, :CuSparseVector, :CuSparseMatrixCSC, :CuSparseMatrixCSR)
    docstring = """
        $AType(A::QuantumObject)
        $AType{T}(A::QuantumObject)

    Return a new [`QuantumObject`](@ref) where `A.data` is converted to `$AType` (with element type `T`, if specified).
    """
    @eval begin
        @doc $docstring $AType(A::QuantumObject) = QuantumObject($AType(A.data), A.type, A.dimensions)
        $AType{T}(A::QuantumObject) where {T} = QuantumObject($AType{T}(A.data), A.type, A.dimensions)
    end
end

QuantumToolboxCore._sparse_similar(::CuSparseMatrixCSC, args...) = sparse(args..., fmt = :csc)
QuantumToolboxCore._sparse_similar(::CuSparseMatrixCSR, args...) = sparse(args..., fmt = :csr)

function QuantumToolboxCore._destructure(A::CuSparseMatrixCSC)
    (; colPtr, rowVal, dims) = A
    return nonzeros(A), x -> CuSparseMatrixCSC(colPtr, rowVal, x, dims)
end
function QuantumToolboxCore._destructure(A::CuSparseMatrixCSR)
    (; rowPtr, colVal, dims) = A
    return nonzeros(A), x -> CuSparseMatrixCSR(rowPtr, colVal, x, dims)
end

## deprecated

# Only needed for the deprecated keyword argument `word_size`
function CUDACore.cu(A::QuantumObject; word_size::Union{Nothing, Int, Val} = nothing, kwargs...)
    isnothing(word_size) && return invoke(CUDACore.cu, Tuple{Any}, A; kwargs...)

    Base.depwarn(
        "The keyword argument `word_size` of `cu` is deprecated and will be removed in next major release. Now, `cu(A)` keeps the element type of `A`. To convert to another element type `T`, use `adapt(CuArray{T}, A)` from Adapt.jl instead, e.g., `using Adapt; adapt(CuArray{ComplexF32}, A)`.",
        :cu,
        force = true,
    )
    _word_size = getVal(makeVal(word_size))
    ((_word_size == 64) || (_word_size == 32)) || throw(DomainError(_word_size, "The word size should be 32 or 64."))

    R = (real(eltype(A)) <: Integer) ? (_word_size == 64 ? Int64 : Int32) : (_word_size == 64 ? Float64 : Float32)
    T = (eltype(A) <: Complex) ? Complex{R} : R
    return adapt(CuArray{T}, A)
end

function __init__()
    # register to QuantumToolboxCore.EXT_PKGS
    (CUDACore ∉ QuantumToolboxCore.EXT_PKGS) && push!(QuantumToolboxCore.EXT_PKGS, CUDACore)
    (cuSPARSE ∉ QuantumToolboxCore.EXT_PKGS) && push!(QuantumToolboxCore.EXT_PKGS, cuSPARSE)

    return nothing
end

end
