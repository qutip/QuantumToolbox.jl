using Test
using QuantumToolbox
using Metal
using Adapt

@testset "Metal (example in README)" verbose = true begin
    N = 20
    ω32 = 1.0f0  # Float32
    γ32 = 0.1f0  # Float32
    tlist = range(0, 10, 100)

    ## calculate by CPU (with 32-bit)
    a_cpu32 = destroy(ComplexF32, N)
    ψ0_cpu32 = fock(ComplexF32, N, 3)
    H_cpu32 = ω32 * a_cpu32' * a_cpu32
    c_ops_cpu32 = [sqrt(γ32) * a_cpu32]
    sol_cpu32 = mesolve(H_cpu32, ψ0_cpu32, tlist, c_ops_cpu32, e_ops = [a_cpu32' * a_cpu32], progress_bar = Val(false))

    ## calculate by GPU (with 32-bit), since Metal has no hardware support for `64`-bit precision
    a_gpu32 = adapt(MtlArray{ComplexF32}, destroy(N))
    ψ0_gpu32 = adapt(MtlArray{ComplexF32}, fock(N, 3))
    H_gpu32 = ω32 * a_gpu32' * a_gpu32
    c_ops_gpu32 = [sqrt(γ32) * a_gpu32]
    sol_gpu32 = mesolve(H_gpu32, ψ0_gpu32, tlist, c_ops_gpu32, e_ops = [a_gpu32' * a_gpu32], progress_bar = Val(false))
    # matrix_form = Val(true) case
    sol_gpu32_mat = mesolve(
        H_gpu32,
        ψ0_gpu32,
        tlist,
        c_ops_gpu32,
        e_ops = [a_gpu32' * a_gpu32],
        progress_bar = Val(false),
        matrix_form = Val(true),
    )

    @test all([isapprox(sol_cpu32.expect[i], sol_gpu32.expect[i]; atol = 1.0f-6) for i in 1:length(tlist)])
    @test all([isapprox(sol_cpu32.expect[i], sol_gpu32_mat.expect[i]; atol = 1.0f-6) for i in 1:length(tlist)])
end
