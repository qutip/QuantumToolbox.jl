using Test
using QuantumToolbox
using AMDGPU
using AMDGPU.rocSPARSE
using Adapt

@testset "AMDGPU (type conversion)" verbose = true begin
    # Test that scalar indexing is disallowed
    @test_throws ErrorException AMDGPU.rand(1)[1]

    ψdi = Qobj(Int64[1, 0])
    ψdf = Qobj(Float64[1, 0])
    ψdc = Qobj(ComplexF64[1, 0])
    ψsi = to_sparse(ψdi)
    ψsf = to_sparse(ψdf)
    ψsc = to_sparse(ψdc)

    Xdi = Qobj(Int64[0 1; 1 0])
    Xdf = Qobj(Float64[0 1; 1 0])
    Xdc = Qobj(ComplexF64[0 1; 1 0])
    Xsi = to_sparse(Xdi)
    Xsf = to_sparse(Xdf)
    Xsc = to_sparse(Xdc)

    # type conversion of AMDGPU dense arrays
    @test typeof(roc(ψdi).data) == typeof(ROCArray(ψdi).data) <: ROCArray{Int64, 1}
    @test typeof(adapt(ROCArray{Int32}, ψdi).data) == typeof(ROCArray{Int32}(ψdi).data) <: ROCArray{Int32, 1}
    @test typeof(roc(ψdf).data) == typeof(ROCArray(ψdf).data) <: ROCArray{Float64, 1}
    @test typeof(adapt(ROCArray{Float32}, ψdf).data) == typeof(ROCArray{Float32}(ψdf).data) <: ROCArray{Float32, 1}
    @test typeof(roc(ψdc).data) == typeof(ROCArray(ψdc).data) <: ROCArray{ComplexF64, 1}
    @test typeof(adapt(ROCArray{ComplexF32}, ψdc).data) ==
        typeof(ROCArray{ComplexF32}(ψdc).data) <:
        ROCArray{ComplexF32, 1}
    @test typeof(roc(Xdi).data) == typeof(ROCArray(Xdi).data) <: ROCArray{Int64, 2}
    @test typeof(adapt(ROCArray{Int32}, Xdi).data) == typeof(ROCArray{Int32}(Xdi).data) <: ROCArray{Int32, 2}
    @test typeof(roc(Xdf).data) == typeof(ROCArray(Xdf).data) <: ROCArray{Float64, 2}
    @test typeof(adapt(ROCArray{Float32}, Xdf).data) == typeof(ROCArray{Float32}(Xdf).data) <: ROCArray{Float32, 2}
    @test typeof(roc(Xdc).data) == typeof(ROCArray(Xdc).data) <: ROCArray{ComplexF64, 2}
    @test typeof(adapt(ROCArray{ComplexF32}, Xdc).data) ==
        typeof(ROCArray{ComplexF32}(Xdc).data) <:
        ROCArray{ComplexF32, 2}

    # type conversion of AMDGPU sparse arrays
    @test typeof(roc(ψsi).data) == typeof(ROCSparseVector(ψsi).data) == ROCSparseVector{Int64, Int32}
    @test typeof(adapt(ROCArray{Int32}, ψsi).data) ==
        typeof(ROCSparseVector{Int32}(ψsi).data) ==
        ROCSparseVector{Int32, Int32}
    @test typeof(roc(ψsf).data) == typeof(ROCSparseVector(ψsf).data) == ROCSparseVector{Float64, Int32}
    @test typeof(adapt(ROCArray{Float32}, ψsf).data) ==
        typeof(ROCSparseVector{Float32}(ψsf).data) ==
        ROCSparseVector{Float32, Int32}
    @test typeof(roc(ψsc).data) == typeof(ROCSparseVector(ψsc).data) == ROCSparseVector{ComplexF64, Int32}
    @test typeof(adapt(ROCArray{ComplexF32}, ψsc).data) ==
        typeof(ROCSparseVector{ComplexF32}(ψsc).data) ==
        ROCSparseVector{ComplexF32, Int32}
    @test typeof(roc(Xsi).data) == typeof(ROCSparseMatrixCSC(Xsi).data) == ROCSparseMatrixCSC{Int64, Int32}
    @test typeof(adapt(ROCArray{Int32}, Xsi).data) ==
        typeof(ROCSparseMatrixCSC{Int32}(Xsi).data) ==
        ROCSparseMatrixCSC{Int32, Int32}
    @test typeof(roc(Xsf).data) ==
        typeof(ROCSparseMatrixCSC(Xsf).data) ==
        ROCSparseMatrixCSC{Float64, Int32}
    @test typeof(adapt(ROCArray{Float32}, Xsf).data) ==
        typeof(ROCSparseMatrixCSC{Float32}(Xsf).data) ==
        ROCSparseMatrixCSC{Float32, Int32}
    @test typeof(roc(Xsc).data) ==
        typeof(ROCSparseMatrixCSC(Xsc).data) ==
        ROCSparseMatrixCSC{ComplexF64, Int32}
    @test typeof(adapt(ROCArray{ComplexF32}, Xsc).data) ==
        typeof(ROCSparseMatrixCSC{ComplexF32}(Xsc).data) ==
        ROCSparseMatrixCSC{ComplexF32, Int32}
    @test typeof(ROCSparseMatrixCSR(Xsi).data) == ROCSparseMatrixCSR{Int64, Int32}
    @test typeof(ROCSparseMatrixCSR{Int32}(Xsi).data) == ROCSparseMatrixCSR{Int32, Int32}
    @test typeof(ROCSparseMatrixCSR(Xsf).data) == ROCSparseMatrixCSR{Float64, Int32}
    @test typeof(ROCSparseMatrixCSR{Float32}(Xsf).data) == ROCSparseMatrixCSR{Float32, Int32}
    @test typeof(ROCSparseMatrixCSR(Xsc).data) == ROCSparseMatrixCSR{ComplexF64, Int32}
    @test typeof(ROCSparseMatrixCSR{ComplexF32}(Xsc).data) == ROCSparseMatrixCSR{ComplexF32, Int32}

    # re-applying `roc` to an already-GPU sparse array should return the same array, instead of copying it.
    Xsc_gpu = roc(Xsc)
    @test roc(Xsc_gpu).data === Xsc_gpu.data

    # Sparse To Dense
    # @test to_dense(roc(ψsi)).data isa ROCVector{Int64} # TODO: Fix this in AMDGPU.jl
    @test to_dense(roc(ψsf)).data isa ROCVector{Float64}
    @test to_dense(roc(ψsc)).data isa ROCVector{ComplexF64}
    # @test to_dense(roc(Xsi)).data isa ROCMatrix{Int64} # TODO: Fix this in AMDGPU.jl
    @test to_dense(roc(Xsf)).data isa ROCMatrix{Float64}
    @test to_dense(roc(Xsc)).data isa ROCMatrix{ComplexF64}

    # type conversion of QobjEvo
    H = QobjEvo(sigmax(), (p, t) -> sin(t))
    H_gpu = roc(H)
    @test H_gpu isa QuantumObjectEvolution
    @test H_gpu(0.1).data isa ROCSparseMatrixCSC{ComplexF64, Int32}
    @test Array(H_gpu(0.1).data) ≈ sin(0.1) * Array(sigmax().data)
end
