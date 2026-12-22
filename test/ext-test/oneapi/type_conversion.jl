using Test
using QuantumToolbox
using oneAPI
using oneAPI.oneMKL
using Adapt

@testset "oneAPI (type conversion)" verbose = true begin
    # Test that scalar indexing is disallowed
    @test_throws ErrorException oneAPI.rand(1)[1]

    ψdi = Qobj(Int64[1, 0])
    ψdf = Qobj(Float64[1, 0])
    ψdc = Qobj(ComplexF64[1, 0])

    Xdi = Qobj(Int64[0 1; 1 0])
    Xdf = Qobj(Float64[0 1; 1 0])
    Xdc = Qobj(ComplexF64[0 1; 1 0])
    Xsi = to_sparse(Xdi)
    Xsf = to_sparse(Xdf)
    Xsc = to_sparse(Xdc)

    # type conversion of oneAPI dense arrays
    # Note: Float64 / ComplexF64 tests are skipped since not all oneAPI devices support 64-precision
    @test typeof(adapt(oneArray, ψdi).data) == typeof(oneArray(ψdi).data) <: oneArray{Int64, 1}
    @test typeof(adapt(oneArray{Int32}, ψdi).data) == typeof(oneArray{Int32}(ψdi).data) <: oneArray{Int32, 1}
    # @test typeof(adapt(oneArray, ψdf).data) == typeof(oneArray(ψdf).data) <: oneArray{Float64, 1}
    @test typeof(adapt(oneArray{Float32}, ψdf).data) == typeof(oneArray{Float32}(ψdf).data) <: oneArray{Float32, 1}
    # @test typeof(adapt(oneArray, ψdc).data) == typeof(oneArray(ψdc).data) <: oneArray{ComplexF64, 1}
    @test typeof(adapt(oneArray{ComplexF32}, ψdc).data) ==
        typeof(oneArray{ComplexF32}(ψdc).data) <:
        oneArray{ComplexF32, 1}
    @test typeof(adapt(oneArray, Xdi).data) == typeof(oneArray(Xdi).data) <: oneArray{Int64, 2}
    @test typeof(adapt(oneArray{Int32}, Xdi).data) == typeof(oneArray{Int32}(Xdi).data) <: oneArray{Int32, 2}
    # @test typeof(adapt(oneArray, Xdf).data) == typeof(oneArray(Xdf).data) <: oneArray{Float64, 2}
    @test typeof(adapt(oneArray{Float32}, Xdf).data) == typeof(oneArray{Float32}(Xdf).data) <: oneArray{Float32, 2}
    # @test typeof(adapt(oneArray, Xdc).data) == typeof(oneArray(Xdc).data) <: oneArray{ComplexF64, 2}
    @test typeof(adapt(oneArray{ComplexF32}, Xdc).data) ==
        typeof(oneArray{ComplexF32}(Xdc).data) <:
        oneArray{ComplexF32, 2}

    # type conversion of oneAPI sparse arrays (requires `oneMKL` and Linux OS)
    # Note: Float64 / ComplexF64 tests are skipped since not all oneAPI devices support 64-precision
    @test typeof(adapt(oneArray, Xsi).data) == typeof(oneSparseMatrixCSC(Xsi).data) == oneSparseMatrixCSC{Int64, Int64}
    @test typeof(adapt(oneArray{Int32}, Xsi).data) ==
        typeof(oneSparseMatrixCSC{Int32}(Xsi).data) ==
        oneSparseMatrixCSC{Int32, Int64}
    # @test typeof(adapt(oneArray, Xsf).data) ==
    #     typeof(oneSparseMatrixCSC(Xsf).data) ==
    #     oneSparseMatrixCSC{Float64, Int64}
    @test typeof(adapt(oneArray{Float32}, Xsf).data) ==
        typeof(oneSparseMatrixCSC{Float32}(Xsf).data) ==
        oneSparseMatrixCSC{Float32, Int64}
    # @test typeof(adapt(oneArray, Xsc).data) ==
    #     typeof(oneSparseMatrixCSC(Xsc).data) ==
    #     oneSparseMatrixCSC{ComplexF64, Int64}
    @test typeof(adapt(oneArray{ComplexF32}, Xsc).data) ==
        typeof(oneSparseMatrixCSC{ComplexF32}(Xsc).data) ==
        oneSparseMatrixCSC{ComplexF32, Int64}
    @test typeof(oneSparseMatrixCSR(Xsi).data) == oneSparseMatrixCSR{Int64, Int64}
    @test typeof(oneSparseMatrixCSR{Int32}(Xsi).data) == oneSparseMatrixCSR{Int32, Int64}
    # @test typeof(oneSparseMatrixCSR(Xsf).data) == oneSparseMatrixCSR{Float64, Int64}
    @test typeof(oneSparseMatrixCSR{Float32}(Xsf).data) == oneSparseMatrixCSR{Float32, Int64}
    # @test typeof(oneSparseMatrixCSR(Xsc).data) == oneSparseMatrixCSR{ComplexF64, Int64}
    @test typeof(oneSparseMatrixCSR{ComplexF32}(Xsc).data) == oneSparseMatrixCSR{ComplexF32, Int64}

    # Sparse To Dense (oneAPI has no sparse vector type, so matrices only)
    # Note: Float64 / ComplexF64 tests are skipped since not all oneAPI devices support 64-precision
    @test to_dense(adapt(oneArray, Xsi)).data isa oneMatrix{Int64}
    # @test to_dense(adapt(oneArray, Xsf)).data isa oneMatrix{Float64}
    @test to_dense(adapt(oneArray{Float32}, Xsf)).data isa oneMatrix{Float32}
    # @test to_dense(adapt(oneArray, Xsc)).data isa oneMatrix{ComplexF64}
    @test to_dense(adapt(oneArray{ComplexF32}, Xsc)).data isa oneMatrix{ComplexF32}

    # type conversion of QobjEvo
    H = QobjEvo(sigmax(ComplexF32), (p, t) -> sin(t))
    H_gpu = adapt(oneArray{ComplexF32}, H)
    @test H_gpu isa QuantumObjectEvolution
    @test H_gpu(0.1f0).data isa oneSparseMatrixCSC{ComplexF32}
    @test Array(H_gpu(0.1f0).data) ≈ sin(0.1f0) * Array(sigmax(ComplexF32).data)
end
