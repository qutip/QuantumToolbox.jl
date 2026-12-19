using Test
using QuantumToolbox
using AMDGPU
using Adapt
using LinearAlgebra
using FillArrays: Eye
import SparseArrays: SparseMatrixCSC

@testset "AMDGPU (example in README)" verbose = true begin
    # --- live dispatch trace: print the type after every step of liouvillian's internals,
    # to find exactly where (if anywhere) an Adjoint/Transpose wrapper survives unmaterialized ---
    let
        dbg_N = 20
        dbg_a = roc(destroy(dbg_N))
        println("[dbg] a.data :: ", typeof(dbg_a.data)); flush(stdout)

        dbg_adj_a = dbg_a'
        println("[dbg] a'.data :: ", typeof(dbg_adj_a.data)); flush(stdout)

        dbg_H = 1.0 * dbg_adj_a * dbg_a
        println("[dbg] H.data :: ", typeof(dbg_H.data)); flush(stdout)

        dbg_c = sqrt(0.1) * dbg_a
        println("[dbg] c_op.data :: ", typeof(dbg_c.data)); flush(stdout)

        dbg_O = dbg_c.data
        dbg_OdO = dbg_O' * dbg_O
        println("[dbg] O'*O :: ", typeof(dbg_OdO)); flush(stdout)

        dbg_Eye = Eye{ComplexF64}(size(dbg_O, 1))
        dbg_spre = kron(dbg_Eye, dbg_OdO)
        println("[dbg] kron(Eye, Od_O) :: ", typeof(dbg_spre)); flush(stdout)

        dbg_spost = kron(transpose(dbg_OdO), dbg_Eye)
        println("[dbg] kron(transpose(Od_O), Eye) :: ", typeof(dbg_spost)); flush(stdout)

        dbg_summed = dbg_spre + dbg_spost
        println("[dbg] spre+spost :: ", typeof(dbg_summed)); flush(stdout)

        dbg_halved = dbg_summed / 2
        println("[dbg] (spre+spost)/2 :: ", typeof(dbg_halved)); flush(stdout)

        dbg_sprepost = kron(conj(dbg_O), dbg_O)
        println("[dbg] sprepost = kron(conj(O),O) :: ", typeof(dbg_sprepost)); flush(stdout)

        dbg_dissipator = dbg_sprepost - dbg_halved
        println("[dbg] dissipator :: ", typeof(dbg_dissipator)); flush(stdout)

        println(); flush(stdout)
        println("[dbg] === now via the real QuantumToolbox API ==="); flush(stdout)
        dbg_L = liouvillian(dbg_H, [dbg_c])
        println("[dbg] L.data :: ", typeof(dbg_L.data)); flush(stdout)
        println("[dbg] is Adjoint/Transpose wrapped? ", dbg_L.data isa Union{Adjoint, Transpose}); flush(stdout)
        println(); flush(stdout)
    end
    # --- end live dispatch trace ---

    N = 20
    ω64 = 1.0    # Float64
    ω32 = 1.0f0  # Float32
    γ64 = 0.1    # Float64
    γ32 = 0.1f0  # Float32
    tlist = range(0, 10, 100)

    ## calculate by CPU (with 64-bit)
    a_cpu64 = destroy(N)
    ψ0_cpu64 = fock(N, 3)
    H_cpu64 = ω64 * a_cpu64' * a_cpu64
    c_ops_cpu64 = [sqrt(γ64) * a_cpu64]
    sol_cpu64 = mesolve(H_cpu64, ψ0_cpu64, tlist, c_ops_cpu64, e_ops = [a_cpu64' * a_cpu64], progress_bar = Val(false))

    ## calculate by CPU (with 32-bit)
    a_cpu32 = destroy(ComplexF32, N)
    ψ0_cpu32 = fock(ComplexF32, N, 3)
    H_cpu32 = ω32 * a_cpu32' * a_cpu32
    c_ops_cpu32 = [sqrt(γ32) * a_cpu32]
    sol_cpu32 = mesolve(H_cpu32, ψ0_cpu32, tlist, c_ops_cpu32, e_ops = [a_cpu32' * a_cpu32], progress_bar = Val(false))

    ## calculate by GPU (with 64-bit)
    a_gpu64 = roc(destroy(N))
    ψ0_gpu64 = roc(fock(N, 3))
    H_gpu64 = ω64 * a_gpu64' * a_gpu64
    c_ops_gpu64 = [sqrt(γ64) * a_gpu64]
    sol_gpu64 = mesolve(H_gpu64, ψ0_gpu64, tlist, c_ops_gpu64, e_ops = [a_gpu64' * a_gpu64], progress_bar = Val(false))
    # matrix_form = Val(true) case
    sol_gpu64_mat = mesolve(H_gpu64, ψ0_gpu64, tlist, c_ops_gpu64, e_ops = [a_gpu64' * a_gpu64], progress_bar = Val(false), matrix_form = Val(true))

    ## calculate by GPU (with 32-bit)
    a_gpu32 = adapt(ROCArray{ComplexF32}, destroy(N))
    ψ0_gpu32 = adapt(ROCArray{ComplexF32}, fock(N, 3))
    H_gpu32 = ω32 * a_gpu32' * a_gpu32
    c_ops_gpu32 = [sqrt(γ32) * a_gpu32]
    sol_gpu32 = mesolve(H_gpu32, ψ0_gpu32, tlist, c_ops_gpu32, e_ops = [a_gpu32' * a_gpu32], progress_bar = Val(false))
    # matrix_form = Val(true) case
    sol_gpu32_mat = mesolve(H_gpu32, ψ0_gpu32, tlist, c_ops_gpu32, e_ops = [a_gpu32' * a_gpu32], progress_bar = Val(false), matrix_form = Val(true))

    L_cpu64 = liouvillian(H_cpu64, c_ops_cpu64)
    L_gpu64 = liouvillian(H_gpu64, c_ops_gpu64)

    @test SparseMatrixCSC(L_gpu64.data) ≈ L_cpu64.data

    @test all([isapprox(sol_cpu64.expect[i], sol_gpu64.expect[i]) for i in 1:length(tlist)])
    @test all([isapprox(sol_cpu32.expect[i], sol_gpu32.expect[i]; atol = 1.0f-6) for i in 1:length(tlist)])
    @test all([isapprox(sol_cpu64.expect[i], sol_gpu64_mat.expect[i]) for i in 1:length(tlist)])
    @test all([isapprox(sol_cpu32.expect[i], sol_gpu32_mat.expect[i]; atol = 1.0f-6) for i in 1:length(tlist)])
end
