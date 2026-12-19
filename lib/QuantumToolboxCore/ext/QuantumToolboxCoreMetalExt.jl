module QuantumToolboxCoreMetalExt

using QuantumToolboxCore

import Metal: Metal, MtlArray

# Conversion to the (dense) GPU array type.
# note that Metal has no sparse GPU array type.
@doc """
    MtlArray(A::QuantumObject)
    MtlArray{T}(A::QuantumObject)

Return a new [`QuantumObject`](@ref) where `A.data` is converted to `MtlArray` (with element type `T`, if specified).
"""
MtlArray(A::QuantumObject) = QuantumObject(MtlArray(A.data), A.type, A.dimensions)
MtlArray{T}(A::QuantumObject) where {T} = QuantumObject(MtlArray{T}(A.data), A.type, A.dimensions)

function __init__()
    # register to QuantumToolboxCore.EXT_PKGS
    (Metal ∉ QuantumToolboxCore.EXT_PKGS) && push!(QuantumToolboxCore.EXT_PKGS, Metal)

    return nothing
end

end
