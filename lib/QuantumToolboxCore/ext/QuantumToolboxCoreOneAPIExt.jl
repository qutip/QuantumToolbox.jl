module QuantumToolboxCoreOneAPIExt

using QuantumToolboxCore

import Adapt: Adapt, adapt
import oneAPI: oneAPI, oneArray
# oneAPI has no cu/roc/mtl-style convenience function and its own `Adapt.adapt_storage`

@doc """
    oneArray(A::QuantumObject)
    oneArray{T}(A::QuantumObject)

Return a new [`QuantumObject`](@ref) where `A.data` is converted to `oneArray` (with element type `T`, if specified).
"""
oneArray(A::QuantumObject) = QuantumObject(oneArray(A.data), A.type, A.dimensions)
oneArray{T}(A::QuantumObject) where {T} = QuantumObject(oneArray{T}(A.data), A.type, A.dimensions)

# oneAPI only loads its sparse-array support (oneMKL) on Linux
# Thus, we implement our sparse-specific code in the same way
# so that loading oneAPI on other platforms still works (with dense support only)
if isdefined(oneAPI, :oneMKL)
    import oneAPI.oneMKL: oneSparseMatrixCSC, oneSparseMatrixCSR, oneSparseMatrixCOO

    # Conversion to a specific sparse GPU array type
    # note that oneAPI has no sparse vector type.
    for AType in (:oneSparseMatrixCSC, :oneSparseMatrixCSR)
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

    # `oneMKL` has no generic `sparse(I, J, V, m, n; fmt=...)` triplet constructor
    # so build the equivalent via `oneSparseMatrixCOO`.
    QuantumToolboxCore._sparse_similar(::oneSparseMatrixCSC, I, J, V, m, n) =
        oneSparseMatrixCSC(oneSparseMatrixCOO(I, J, V, (m, n)))
    QuantumToolboxCore._sparse_similar(::oneSparseMatrixCSR, I, J, V, m, n) =
        oneSparseMatrixCSR(oneSparseMatrixCOO(I, J, V, (m, n)))
end

function __init__()
    # register to QuantumToolboxCore.EXT_PKGS
    (oneAPI ∉ QuantumToolboxCore.EXT_PKGS) && push!(QuantumToolboxCore.EXT_PKGS, oneAPI)

    return nothing
end

end
