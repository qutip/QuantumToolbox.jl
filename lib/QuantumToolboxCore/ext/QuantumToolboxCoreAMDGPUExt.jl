module QuantumToolboxCoreAMDGPUExt

using QuantumToolboxCore

import Adapt: Adapt, adapt
import AMDGPU: AMDGPU, ROCArray, Float32Adaptor
import AMDGPU.rocSPARSE: rocSPARSE, ROCSparseVector, ROCSparseMatrixCSC, ROCSparseMatrixCSR, ROCSparseVecOrMat
import SparseArrays: sparse

# `roc(A)` uses `Float32Adaptor`, which converts `Float64` to `Float32`.
# For quantum objects, we keep the element type, so `roc` only moves the data to the GPU.
struct ROCArrayEltypePreservingAdaptor end

# don't specify `xs::AbstractArray{T, N}`, it bypasses AMDGPU's sparse-preserving overloads
Adapt.adapt_storage(::ROCArrayEltypePreservingAdaptor, xs::AbstractArray{T}) where {T} = adapt(ROCArray{T}, xs)
Adapt.adapt_storage(::ROCArrayEltypePreservingAdaptor, xs::ROCSparseVecOrMat) = xs # already on the GPU

Adapt.adapt_structure(::Float32Adaptor, A::AbstractQuantumObject) = adapt(ROCArrayEltypePreservingAdaptor(), A)

# Conversion to a specific (dense or sparse) GPU array type
for AType in (:ROCArray, :ROCSparseVector, :ROCSparseMatrixCSC, :ROCSparseMatrixCSR)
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

QuantumToolboxCore._sparse_similar(::ROCSparseMatrixCSC, args...) = sparse(args..., fmt = :csc)
QuantumToolboxCore._sparse_similar(::ROCSparseMatrixCSR, args...) = sparse(args..., fmt = :csr)

function __init__()
    # register to QuantumToolboxCore.EXT_PKGS
    (AMDGPU ∉ QuantumToolboxCore.EXT_PKGS) && push!(QuantumToolboxCore.EXT_PKGS, AMDGPU)

    return nothing
end

end
