module QuantumToolboxCoreCUDAExt

using QuantumToolboxCore
import QuantumToolboxCore: getVal, makeVal

import Adapt: Adapt, adapt
import CUDACore: CUDACore, CuArray, CuArrayKernelAdaptor
import cuSPARSE: cuSPARSE, CuSparseVector, CuSparseMatrixCSC, CuSparseMatrixCSR
import GPUArrays: AbstractGPUSparseArray
import SparseArrays: sparse

#=
The conversion of quantum objects to GPU arrays is handled by `Adapt.jl` in QuantumToolboxCore, e.g., `adapt(CuArray, A)` (`adapt` is not exported, users need `using Adapt`).

`cu(A)` is also based on `Adapt.jl`, but CUDA adapts with `CuArrayKernelAdaptor`, which converts `Float64` to `Float32`.
For quantum objects, we keep the element type instead, so that `cu` only moves the data to the GPU. The precision should be
chosen when creating the quantum objects (e.g., with `QuantumToolbox.settings.default_eltype`). This also prevents mixing
precisions in a `QuantumObjectEvolution`, as its time-dependent coefficients are scalars, which are never converted.
=#
struct CuArrayEltypePreservingAdaptor{M} end

Adapt.adapt_storage(::CuArrayEltypePreservingAdaptor{M}, xs::AbstractArray{T, N}) where {T, N, M} =
    adapt(CuArray{T, N, M}, xs)
Adapt.adapt_storage(::CuArrayEltypePreservingAdaptor, xs::AbstractGPUSparseArray) = xs # already on the GPU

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

## deprecated

# This method only exists to support the deprecated keyword argument `word_size`, otherwise we call the generic `CUDACore.cu`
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
