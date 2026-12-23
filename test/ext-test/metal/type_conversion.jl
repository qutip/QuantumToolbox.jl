using Test
using QuantumToolbox
using Metal
using Adapt

@testset "Metal (type conversion)" verbose = true begin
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

    # type conversion of Metal dense arrays
    # since Apple GPUs have no hardware support for double precision
    # `mtl` downcasts Float64/ComplexF64 to Float32/ComplexF32
    @test typeof(mtl(ψdi).data) == typeof(MtlArray(ψdi).data) <: MtlArray{Int64, 1}
    @test typeof(adapt(MtlArray{Int32}, ψdi).data) == typeof(MtlArray{Int32}(ψdi).data) <: MtlArray{Int32, 1}
    @test typeof(mtl(ψdf).data) <: MtlArray{Float32, 1}
    @test typeof(adapt(MtlArray{Float32}, ψdf).data) == typeof(MtlArray{Float32}(ψdf).data) <: MtlArray{Float32, 1}
    @test typeof(mtl(ψdc).data) <: MtlArray{ComplexF32, 1}
    @test typeof(adapt(MtlArray{ComplexF32}, ψdc).data) ==
        typeof(MtlArray{ComplexF32}(ψdc).data) <:
        MtlArray{ComplexF32, 1}
    @test typeof(mtl(Xdi).data) == typeof(MtlArray(Xdi).data) <: MtlArray{Int64, 2}
    @test typeof(adapt(MtlArray{Int32}, Xdi).data) == typeof(MtlArray{Int32}(Xdi).data) <: MtlArray{Int32, 2}
    @test typeof(mtl(Xdf).data) <: MtlArray{Float32, 2}
    @test typeof(adapt(MtlArray{Float32}, Xdf).data) == typeof(MtlArray{Float32}(Xdf).data) <: MtlArray{Float32, 2}
    @test typeof(mtl(Xdc).data) <: MtlArray{ComplexF32, 2}
    @test typeof(adapt(MtlArray{ComplexF32}, Xdc).data) ==
        typeof(MtlArray{ComplexF32}(Xdc).data) <:
        MtlArray{ComplexF32, 2}

    # explicitly requesting Float64/ComplexF64 fails instead of downcasting, since
    # Metal has no hardware support for double precision
    @test_throws ErrorException adapt(MtlArray{Float64}, ψdf)
    @test_throws ErrorException adapt(MtlArray{ComplexF64}, ψdc)
    @test_throws ErrorException MtlArray(Xdf)
    @test_throws ErrorException MtlArray{Float64}(Xdf)

    # type conversion of sparse arrays
    # Metal has no sparse GPU array type, so sparse arrays are converted to dense arrays automatically
    @test typeof(mtl(ψsi).data) == typeof(MtlArray(ψsi).data) <: MtlArray{Int64, 1}
    @test typeof(adapt(MtlArray{Int32}, ψsi).data) == typeof(MtlArray{Int32}(ψsi).data) <: MtlArray{Int32, 1}
    @test typeof(mtl(ψsf).data) <: MtlArray{Float32, 1}
    @test typeof(adapt(MtlArray{Float32}, ψsf).data) == typeof(MtlArray{Float32}(ψsf).data) <: MtlArray{Float32, 1}
    @test typeof(mtl(ψsc).data) <: MtlArray{ComplexF32, 1}
    @test typeof(adapt(MtlArray{ComplexF32}, ψsc).data) ==
        typeof(MtlArray{ComplexF32}(ψsc).data) <:
        MtlArray{ComplexF32, 1}
    @test typeof(mtl(Xsi).data) == typeof(MtlArray(Xsi).data) <: MtlArray{Int64, 2}
    @test typeof(adapt(MtlArray{Int32}, Xsi).data) == typeof(MtlArray{Int32}(Xsi).data) <: MtlArray{Int32, 2}
    @test typeof(mtl(Xsf).data) <: MtlArray{Float32, 2}
    @test typeof(adapt(MtlArray{Float32}, Xsf).data) == typeof(MtlArray{Float32}(Xsf).data) <: MtlArray{Float32, 2}
    @test typeof(mtl(Xsc).data) <: MtlArray{ComplexF32, 2}
    @test typeof(adapt(MtlArray{ComplexF32}, Xsc).data) ==
        typeof(MtlArray{ComplexF32}(Xsc).data) <:
        MtlArray{ComplexF32, 2}

    # Sparse To Dense
    @test to_dense(mtl(ψsf)).data isa MtlVector{Float32}
    @test to_dense(mtl(ψsc)).data isa MtlVector{ComplexF32}
    @test to_dense(mtl(Xsf)).data isa MtlMatrix{Float32}
    @test to_dense(mtl(Xsc)).data isa MtlMatrix{ComplexF32}

    # type conversion of QobjEvo
    H = QobjEvo(sigmax(ComplexF32), (p, t) -> sin(t))
    H_gpu = mtl(H)
    @test H_gpu isa QuantumObjectEvolution
    @test H_gpu(0.1f0).data isa MtlMatrix{ComplexF32}
    @test Array(H_gpu(0.1f0).data) ≈ sin(0.1f0) * Array(sigmax(ComplexF32).data)
end
