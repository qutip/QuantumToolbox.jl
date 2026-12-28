using Test
using QuantumToolbox
using ForwardDiff
using Enzyme
using Mooncake
using SciMLSensitivity
using SciMLSensitivity: MooncakeVJP

# setup problem
const ψ0_sesolve = fock(2, 1)
t_max = 10
const tlist_sesolve = range(0, t_max, 100)

# Operators built directly from the parameters. The adjoint methods need `sensealg`
function my_f_sesolve_direct(p; kwargs...)
    H = p[1] * sigmax()
    sol = sesolve(H, ψ0_sesolve, tlist_sesolve; progress_bar = Val(false), kwargs...)

    return real(expect(projection(2, 0, 0), sol.states[end]))
end
my_f_sesolve_direct(p, sensealg) = my_f_sesolve_direct(p; sensealg)

# Operators depending on the parameters through `QobjEvo`
coef_Ω(p, t) = p[1]
const H_evo = QobjEvo(sigmax(), coef_Ω)

function my_f_sesolve(p, sensealg)
    sol = sesolve(
        H_evo,
        ψ0_sesolve,
        tlist_sesolve,
        progress_bar = Val(false),
        params = p,
        sensealg = sensealg,
    )

    return real(expect(projection(2, 0, 0), sol.states[end]))
end

# Continuous adjoint methods of SciMLSensitivity.jl
const adjoint_methods = (BacksolveAdjoint, InterpolatingAdjoint, GaussAdjoint)

# Analytical solution
my_f_analytic(Ω) = abs2(sin(Ω * t_max))
my_f_analytic_deriv(Ω) = 2 * t_max * sin(Ω * t_max) * cos(Ω * t_max)

@testset "AutoDiff (sesolve)" verbose = true begin
    Ω = 1.2
    params = [Ω]

    my_f_sesolve_direct(params)

    grad_exact = [my_f_analytic_deriv(params[1])]

    @testset "Type inference" begin
        sensealg = GaussAdjoint(autojacvec = EnzymeVJP())
        @inferred sesolveProblem(sigmax(), ψ0_sesolve, tlist_sesolve; progress_bar = Val(false), sensealg)
    end

    @testset "ForwardDiff.jl" begin
        grad_qt = ForwardDiff.gradient(my_f_sesolve_direct, params)

        @test grad_qt ≈ grad_exact atol = 1.0e-6
    end

    @testset "Mooncake.jl ($(nameof(adjoint)))" for adjoint in adjoint_methods
        for my_f in (my_f_sesolve, my_f_sesolve_direct)
            f = Base.Fix{2}(my_f, adjoint(autojacvec = MooncakeVJP()))
            grad_cache = Mooncake.prepare_gradient_cache(f, params)
            _, grad_mooncake = Mooncake.value_and_gradient!!(grad_cache, f, params)
            @test grad_mooncake[2] ≈ grad_exact atol = 1.0e-6
        end
    end

    @testset "Enzyme.jl ($(nameof(adjoint)))" for adjoint in adjoint_methods
        ψ0_copy = copy(ψ0_sesolve)
        for my_f in (my_f_sesolve, my_f_sesolve_direct), _ in 1:2 # a second call must give the same result: the initial state must not be modified
            f = Base.Fix{2}(my_f, adjoint(autojacvec = EnzymeVJP()))
            dparams = Enzyme.make_zero(params)
            Enzyme.autodiff(Enzyme.set_runtime_activity(Enzyme.Reverse), f, Active, Duplicated(params, dparams))
            @test dparams ≈ grad_exact atol = 1.0e-6
        end
        @test ψ0_sesolve == ψ0_copy
    end
end
