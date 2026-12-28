using Test
using QuantumToolbox
using CUDA
using CUDA.cuSPARSE
using Adapt

@testset "CUDA (type conversion)" verbose = true begin
    # Test that scalar indexing is disallowed
    @test_throws ErrorException CUDA.rand(1)[1]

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

    # type conversion of CUDA dense arrays
    @test typeof(cu(ψdi).data) == typeof(CuArray(ψdi).data) <: CuArray{Int64, 1}
    @test typeof(adapt(CuArray{Int32}, ψdi).data) == typeof(CuArray{Int32}(ψdi).data) <: CuArray{Int32, 1}
    @test typeof(cu(ψdf).data) == typeof(CuArray(ψdf).data) <: CuArray{Float64, 1}
    @test typeof(adapt(CuArray{Float32}, ψdf).data) == typeof(CuArray{Float32}(ψdf).data) <: CuArray{Float32, 1}
    @test typeof(cu(ψdc).data) == typeof(CuArray(ψdc).data) <: CuArray{ComplexF64, 1}
    @test typeof(adapt(CuArray{ComplexF32}, ψdc).data) == typeof(CuArray{ComplexF32}(ψdc).data) <: CuArray{ComplexF32, 1}
    @test typeof(cu(Xdi).data) == typeof(CuArray(Xdi).data) <: CuArray{Int64, 2}
    @test typeof(adapt(CuArray{Int32}, Xdi).data) == typeof(CuArray{Int32}(Xdi).data) <: CuArray{Int32, 2}
    @test typeof(cu(Xdf).data) == typeof(CuArray(Xdf).data) <: CuArray{Float64, 2}
    @test typeof(adapt(CuArray{Float32}, Xdf).data) == typeof(CuArray{Float32}(Xdf).data) <: CuArray{Float32, 2}
    @test typeof(cu(Xdc).data) == typeof(CuArray(Xdc).data) <: CuArray{ComplexF64, 2}
    @test typeof(adapt(CuArray{ComplexF32}, Xdc).data) == typeof(CuArray{ComplexF32}(Xdc).data) <: CuArray{ComplexF32, 2}

    # type conversion of CUDA sparse arrays
    @test typeof(cu(ψsi).data) == typeof(CuSparseVector(ψsi).data) == CuSparseVector{Int64, Int32}
    @test typeof(adapt(CuArray{Int32}, ψsi).data) == typeof(CuSparseVector{Int32}(ψsi).data) == CuSparseVector{Int32, Int32}
    @test typeof(cu(ψsf).data) == typeof(CuSparseVector(ψsf).data) == CuSparseVector{Float64, Int32}
    @test typeof(adapt(CuArray{Float32}, ψsf).data) ==
        typeof(CuSparseVector{Float32}(ψsf).data) ==
        CuSparseVector{Float32, Int32}
    @test typeof(cu(ψsc).data) == typeof(CuSparseVector(ψsc).data) == CuSparseVector{ComplexF64, Int32}
    @test typeof(adapt(CuArray{ComplexF32}, ψsc).data) ==
        typeof(CuSparseVector{ComplexF32}(ψsc).data) ==
        CuSparseVector{ComplexF32, Int32}
    @test typeof(cu(Xsi).data) == typeof(CuSparseMatrixCSC(Xsi).data) == CuSparseMatrixCSC{Int64, Int32}
    @test typeof(adapt(CuArray{Int32}, Xsi).data) ==
        typeof(CuSparseMatrixCSC{Int32}(Xsi).data) ==
        CuSparseMatrixCSC{Int32, Int32}
    @test typeof(cu(Xsf).data) ==
        typeof(CuSparseMatrixCSC(Xsf).data) ==
        CuSparseMatrixCSC{Float64, Int32}
    @test typeof(adapt(CuArray{Float32}, Xsf).data) ==
        typeof(CuSparseMatrixCSC{Float32}(Xsf).data) ==
        CuSparseMatrixCSC{Float32, Int32}
    @test typeof(cu(Xsc).data) ==
        typeof(CuSparseMatrixCSC(Xsc).data) ==
        CuSparseMatrixCSC{ComplexF64, Int32}
    @test typeof(adapt(CuArray{ComplexF32}, Xsc).data) ==
        typeof(CuSparseMatrixCSC{ComplexF32}(Xsc).data) ==
        CuSparseMatrixCSC{ComplexF32, Int32}
    @test typeof(CuSparseMatrixCSR(Xsi).data) == CuSparseMatrixCSR{Int64, Int32}
    @test typeof(CuSparseMatrixCSR{Int32}(Xsi).data) == CuSparseMatrixCSR{Int32, Int32}
    @test typeof(CuSparseMatrixCSR(Xsf).data) == CuSparseMatrixCSR{Float64, Int32}
    @test typeof(CuSparseMatrixCSR{Float32}(Xsf).data) == CuSparseMatrixCSR{Float32, Int32}
    @test typeof(CuSparseMatrixCSR(Xsc).data) == CuSparseMatrixCSR{ComplexF64, Int32}
    @test typeof(CuSparseMatrixCSR{ComplexF32}(Xsc).data) == CuSparseMatrixCSR{ComplexF32, Int32}

    # deprecated keyword argument `word_size`
    @test_throws DomainError cu(ψdi; word_size = 16)
    @test (@test_deprecated cu(Xdi; word_size = 32)).data isa CuArray{Int32, 2}
    @test (@test_deprecated cu(Xsc; word_size = Val(32))).data isa CuSparseMatrixCSC{ComplexF32, Int32}

    # Sparse To Dense
    # @test to_dense(cu(ψsi)).data isa CuVector{Int64} # TODO: Fix this in CUDA.jl
    @test to_dense(cu(ψsf)).data isa CuVector{Float64}
    @test to_dense(cu(ψsc)).data isa CuVector{ComplexF64}
    # @test to_dense(cu(Xsi)).data isa CuMatrix{Int64} # TODO: Fix this in CUDA.jl
    @test to_dense(cu(Xsf)).data isa CuMatrix{Float64}
    @test to_dense(cu(Xsc)).data isa CuMatrix{ComplexF64}

    # Matrix form of superoperators, and entries of constant operators
    @testset "$(AType), matrix_form = $(matrix_form)" for AType in (CuSparseMatrixCSC, CuSparseMatrixCSR), matrix_form in (Val(false), Val(true))
        a = destroy(5)
        ρ = rand(ComplexF64, 5, 5)
        u = matrix_form isa Val{true} ? ρ : vec(ρ)
        Lu = cache_operator(QobjEvo(liouvillian(a + a', (a, 0.5 * a'); matrix_form)), u).data * u

        L_cu = cache_operator(cu(QobjEvo(liouvillian(a + a', (a, 0.5 * a'); matrix_form))), CuArray(u)).data
        L_gpu = cache_operator(QobjEvo(liouvillian(AType(a + a'), (AType(a), AType(0.5 * a')); matrix_form)), CuArray(u)).data
        for L in (L_cu, L_gpu)
            entries, restore = QuantumToolbox._destructure(L)
            @test entries isa CuVector{ComplexF64}
            @test Array(L * CuArray(u)) ≈ Lu
            @test Array(restore(entries) * CuArray(u)) ≈ Lu
        end
    end
end
