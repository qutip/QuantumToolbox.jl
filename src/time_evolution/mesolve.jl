export mesolveProblem, mesolve, mesolve_map

_mesolve_make_L_QobjEvo(
    H::Union{QuantumObject, Nothing},
    c_ops,
    matrix_form = Val(false),
) = QuantumObjectEvolution(liouvillian(H, c_ops; matrix_form = matrix_form))
_mesolve_make_L_QobjEvo(
    H::Union{QuantumObjectEvolution, Tuple},
    c_ops,
    matrix_form = Val(false),
) = liouvillian(QobjEvo(H), c_ops; matrix_form = matrix_form)
_mesolve_make_L_QobjEvo(
    H::Nothing,
    c_ops::Nothing,
    matrix_form = Val(false),
) = throw(ArgumentError("Both H and c_ops are Nothing. You are probably running the wrong function."))

function _gen_mesolve_solution(
        sol,
        prob::TimeEvolutionProblem{ST},
    ) where {ST <: Union{Operator, OperatorKet, SuperOperator}}
    if prob.states_type isa Operator
        ρt = map(sol.u) do ϕ
            if ϕ isa AbstractMatrix
                return QuantumObject(ϕ, type = prob.states_type, dims = prob.dimensions)
            else
                return QuantumObject(vec2mat(ϕ), type = prob.states_type, dims = prob.dimensions)
            end
        end
    else
        ρt = map(ϕ -> QuantumObject(ϕ, type = prob.states_type, dims = prob.dimensions), sol.u)
    end

    kwargs = NamedTuple(sol.prob.kwargs) # Convert to NamedTuple for Zygote.jl compatibility

    return TimeEvolutionSol(
        prob.times,
        sol.t,
        ρt,
        _get_expvals(sol, SaveFuncMESolve),
        sol.retcode,
        sol.alg,
        kwargs.abstol,
        kwargs.reltol,
    )
end

@doc raw"""
    mesolveProblem(
        H::Union{AbstractQuantumObject,Tuple},
        ψ0::QuantumObject,
        tlist,
        c_ops::Union{Nothing,AbstractVector,Tuple} = nothing;
        e_ops::Union{Nothing,AbstractVector,Tuple} = nothing,
        params = NullParameters(),
        progress_bar::Union{Val,Bool} = Val(true),
        inplace::Union{Val,Bool} = Val(true),
        matrix_form::Union{Val,Bool} = Val(false),
        kwargs...,
    )

Generate the ODEProblem for the master equation time evolution of an open quantum system:

```math
\frac{\partial \hat{\rho}(t)}{\partial t} = -i[\hat{H}, \hat{\rho}(t)] + \sum_n \mathcal{D}(\hat{C}_n) [\hat{\rho}(t)]
```

where 

```math
\mathcal{D}(\hat{C}_n) [\hat{\rho}(t)] = \hat{C}_n \hat{\rho}(t) \hat{C}_n^\dagger - \frac{1}{2} \hat{C}_n^\dagger \hat{C}_n \hat{\rho}(t) - \frac{1}{2} \hat{\rho}(t) \hat{C}_n^\dagger \hat{C}_n
```

# Arguments

- `H`: Hamiltonian of the system ``\hat{H}``. It can be either a [`QuantumObject`](@ref), a [`QuantumObjectEvolution`](@ref), or a `Tuple` of operator-function pairs.
- `ψ0`: Initial state of the system ``|\psi(0)\rangle``. It can be either a [`Ket`](@ref), [`Operator`](@ref), [`OperatorKet`](@ref), or [`SuperOperator`](@ref).
- `tlist`: List of time points at which to save either the state or the expectation values of the system.
- `c_ops`: List of collapse operators ``\{\hat{C}_n\}_n``. It can be either a `Vector` or a `Tuple`.
- `e_ops`: List of operators for which to calculate expectation values. It can be either a `Vector` or a `Tuple`.
- `params`: Parameters to pass to the solver. This argument is usually expressed as a `NamedTuple` or `AbstractVector` of parameters. For more advanced usage, any custom struct can be used.
- `progress_bar`: Whether to show the progress bar. Using non-`Val` types might lead to type instabilities.
- `inplace`: Whether to use the inplace version of the ODEProblem. The default is `Val(true)`. It is recommended to use `Val(true)` for better performance, but it is sometimes necessary to use `Val(false)`, for example when performing automatic differentiation using [Zygote.jl](https://github.com/FluxML/Zygote.jl).
- `matrix_form`: If `Val(true)`, keep the density matrix as an ``N \times N`` [`Operator`](@ref) and apply the Liouvillian lazily instead of materializing an ``N^2 \times N^2`` matrix.
  This is most useful for large Hilbert spaces, sparse operators, GPU calculations, and poorly sparse Liouvillians. For small or dense systems, the default vectorized form can be faster.
  Matrix form accepts a [`Ket`](@ref) or [`Operator`](@ref) initial state and returns [`Operator`](@ref) states. Prefer `Val(true)` or `Val(false)` over `Bool` values when type stability matters.
- `kwargs`: The keyword arguments for the ODEProblem.

# Notes

- The initial state `ψ0` can also be [`SuperOperator`](@ref). This is useful for simulating many density matrices simultaneously or calculating propagator. For example, when `H` is a [`SuperOperator`](@ref), `ψ0` can be given as `qeye_like(H)` (an identity [`SuperOperator`](@ref) matrix).
- The states will be saved depend on the keyword argument `saveat` in `kwargs`.
- If `e_ops` is empty, the default value of `saveat=tlist` (saving the states corresponding to `tlist`), otherwise, `saveat=[tlist[end]]` (only save the final state). You can also specify `e_ops` and `saveat` separately.
- If `H` is an [`Operator`](@ref), `ψ0` is a [`Ket`](@ref) and `c_ops` is `Nothing`, the function will call [`sesolveProblem`](@ref) instead.
- The default tolerances in `kwargs` are given as `reltol=1e-6` and `abstol=1e-8`.
- For more details about `kwargs` please refer to [`DifferentialEquations.jl` (Keyword Arguments)](https://docs.sciml.ai/DiffEqDocs/stable/basics/common_solver_opts/)

# Returns

- `prob::ODEProblem`: The ODEProblem for the master equation time evolution.
"""
function mesolveProblem(
        H::Union{AbstractQuantumObject{HOpType}, Tuple},
        ψ0::QuantumObject{StateOpType},
        tlist,
        c_ops::Union{Nothing, AbstractVector, Tuple} = nothing;
        e_ops::Union{Nothing, AbstractVector, Tuple} = nothing,
        params = NullParameters(),
        progress_bar::Union{Val, Bool} = Val(true),
        inplace::Union{Val, Bool} = Val(true),
        matrix_form::Union{Val, Bool} = Val(false),
        kwargs...,
    ) where {HOpType <: Union{Operator, SuperOperatorType}, StateOpType <: Union{Ket, Operator, OperatorKet, SuperOperator}}
    (isoper(H) && isket(ψ0) && isnothing(c_ops)) && return sesolveProblem(
        H,
        ψ0,
        tlist;
        e_ops = e_ops,
        params = params,
        progress_bar = progress_bar,
        inplace = inplace,
        kwargs...,
    )

    haskey(kwargs, :save_idxs) &&
        throw(ArgumentError("The keyword argument \"save_idxs\" is not supported in QuantumToolbox."))

    L_evo = _mesolve_make_L_QobjEvo(H, c_ops, matrix_form)

    # Convert initial state to dense vector with complex element type (T) and check dimensions
    T, ρ0, states_type, dimensions = _handle_init_state_and_sol_type_dims(L_evo, ψ0)

    L = cache_operator(L_evo.data, ρ0)

    tlist = _check_tlist(tlist, _float_type(T))

    kwargs2 = _merge_saveat(tlist, e_ops, default_ode_solver_options(T); kwargs...)
    kwargs3 = _merge_tstops(kwargs2, isconstant(L), tlist)
    kwargs4 = _generate_se_me_kwargs(e_ops, makeVal(progress_bar), tlist, kwargs3, SaveFuncMESolve, T)

    tspan = (tlist[1], tlist[end])

    f, p = _ode_function_and_params(L, params, get(kwargs, :sensealg, nothing))
    prob = ODEProblem{getVal(inplace), FullSpecialize}(f, ρ0, tspan, p; kwargs4...)

    return TimeEvolutionProblem(prob, tlist, states_type, dimensions)
end

@doc raw"""
    mesolve(
        H::Union{AbstractQuantumObject,Tuple},
        ψ0::QuantumObject,
        tlist::AbstractVector,
        c_ops::Union{Nothing,AbstractVector,Tuple} = nothing;
        alg::AbstractODEAlgorithm = DP5(),
        e_ops::Union{Nothing,AbstractVector,Tuple} = nothing,
        params = NullParameters(),
        progress_bar::Union{Val,Bool} = Val(true),
        inplace::Union{Val,Bool} = Val(true),
        matrix_form::Union{Val,Bool} = Val(false),
        kwargs...,
    )

Time evolution of an open quantum system using Lindblad master equation:

```math
\frac{\partial \hat{\rho}(t)}{\partial t} = -i[\hat{H}, \hat{\rho}(t)] + \sum_n \mathcal{D}(\hat{C}_n) [\hat{\rho}(t)]
```

where 

```math
\mathcal{D}(\hat{C}_n) [\hat{\rho}(t)] = \hat{C}_n \hat{\rho}(t) \hat{C}_n^\dagger - \frac{1}{2} \hat{C}_n^\dagger \hat{C}_n \hat{\rho}(t) - \frac{1}{2} \hat{\rho}(t) \hat{C}_n^\dagger \hat{C}_n
```

# Arguments

- `H`: Hamiltonian of the system ``\hat{H}``. It can be either a [`QuantumObject`](@ref), a [`QuantumObjectEvolution`](@ref), or a `Tuple` of operator-function pairs.
- `ψ0`: Initial state of the system ``|\psi(0)\rangle``. It can be either a [`Ket`](@ref), [`Operator`](@ref), [`OperatorKet`](@ref), or [`SuperOperator`](@ref).
- `tlist`: List of time points at which to save either the state or the expectation values of the system.
- `c_ops`: List of collapse operators ``\{\hat{C}_n\}_n``. It can be either a `Vector` or a `Tuple`.
- `alg`: The algorithm for the ODE solver. The default value is `DP5()`.
- `e_ops`: List of operators for which to calculate expectation values. It can be either a `Vector` or a `Tuple`.
- `params`: Parameters to pass to the solver. This argument is usually expressed as a `NamedTuple` or `AbstractVector` of parameters. For more advanced usage, any custom struct can be used.
- `progress_bar`: Whether to show the progress bar. Using non-`Val` types might lead to type instabilities.
- `inplace`: Whether to use the inplace version of the ODEProblem. The default is `Val(true)`. It is recommended to use `Val(true)` for better performance, but it is sometimes necessary to use `Val(false)`, for example when performing automatic differentiation using [Zygote.jl](https://github.com/FluxML/Zygote.jl).
- `matrix_form`: If `Val(true)`, keep the density matrix as an ``N \times N`` [`Operator`](@ref) and apply the Liouvillian lazily instead of materializing an ``N^2 \times N^2`` matrix.
  This is most useful for large Hilbert spaces, sparse operators, GPU calculations, and poorly sparse Liouvillians. For small or dense systems, the default vectorized form can be faster.
  Matrix form accepts a [`Ket`](@ref) or [`Operator`](@ref) initial state and returns [`Operator`](@ref) states. Prefer `Val(true)` or `Val(false)` over `Bool` values when type stability matters.
- `kwargs`: The keyword arguments for the ODEProblem.

# Notes
- The initial state `ψ0` can also be [`SuperOperator`](@ref). This is useful for simulating many density matrices simultaneously or calculating propagator. For example, when `H` is a [`SuperOperator`](@ref), `ψ0` can be given as `qeye_like(H)` (an identity [`SuperOperator`](@ref) matrix).
- The states will be saved depend on the keyword argument `saveat` in `kwargs`.
- If `e_ops` is empty, the default value of `saveat=tlist` (saving the states corresponding to `tlist`), otherwise, `saveat=[tlist[end]]` (only save the final state). You can also specify `e_ops` and `saveat` separately.
- If `H` is an [`Operator`](@ref), `ψ0` is a [`Ket`](@ref) and `c_ops` is `Nothing`, the function will call [`sesolve`](@ref) instead.
- The default tolerances in `kwargs` are given as `reltol=1e-6` and `abstol=1e-8`.
- For more details about `alg` please refer to [`DifferentialEquations.jl` (ODE Solvers)](https://docs.sciml.ai/DiffEqDocs/stable/solvers/ode_solve/)
- For more details about `kwargs` please refer to [`DifferentialEquations.jl` (Keyword Arguments)](https://docs.sciml.ai/DiffEqDocs/stable/basics/common_solver_opts/)

# Returns

- `sol::TimeEvolutionSol`: The solution of the time evolution. See also [`TimeEvolutionSol`](@ref)
"""
function mesolve(
        H::Union{AbstractQuantumObject{HOpType}, Tuple},
        ψ0::QuantumObject{StateOpType},
        tlist::AbstractVector,
        c_ops::Union{Nothing, AbstractVector, Tuple} = nothing;
        alg::AbstractODEAlgorithm = DP5(),
        e_ops::Union{Nothing, AbstractVector, Tuple} = nothing,
        params = NullParameters(),
        progress_bar::Union{Val, Bool} = Val(true),
        inplace::Union{Val, Bool} = Val(true),
        matrix_form::Union{Val, Bool} = Val(false),
        kwargs...,
    ) where {HOpType <: Union{Operator, SuperOperatorType}, StateOpType <: Union{Ket, Operator, OperatorKet, SuperOperator}}
    (isoper(H) && isket(ψ0) && isnothing(c_ops)) && return sesolve(
        H,
        ψ0,
        tlist;
        alg = alg,
        e_ops = e_ops,
        params = params,
        progress_bar = progress_bar,
        inplace = inplace,
        kwargs...,
    )

    prob = mesolveProblem(
        H,
        ψ0,
        tlist,
        c_ops;
        alg = alg,
        e_ops = e_ops,
        params = params,
        progress_bar = progress_bar,
        inplace = inplace,
        matrix_form = matrix_form,
        kwargs...,
    )

    return mesolve(prob, alg)
end

function mesolve(prob::TimeEvolutionProblem, alg::AbstractODEAlgorithm = DP5(); kwargs...)
    sol = solve(prob.prob, alg; kwargs...)

    return _gen_mesolve_solution(sol, prob)
end

@doc raw"""
    mesolve_map(
        H::Union{AbstractQuantumObject,Tuple},
        ψ0::Union{QuantumObject,AbstractVector{<:QuantumObject}},
        tlist::AbstractVector,
        c_ops::Union{Nothing,AbstractVector,Tuple} = nothing;
        alg::AbstractODEAlgorithm = DP5(),
        ensemblealg::EnsembleAlgorithm = EnsembleThreads(),
        e_ops::Union{Nothing,AbstractVector,Tuple} = nothing,
        params::Union{NullParameters,Tuple} = NullParameters(),
        progress_bar::Union{Val,Bool} = Val(true),
        matrix_form::Union{Val,Bool} = Val(false),
        kwargs...,
    )

Solve the master equation for multiple initial states and parameter sets using ensemble simulation.

This function computes the time evolution for all combinations (Cartesian product) of initial states and parameter sets, solving the Lindblad master equation (see [`mesolve`](@ref)):

```math
\frac{\partial \hat{\rho}(t)}{\partial t} = -i[\hat{H}, \hat{\rho}(t)] + \sum_n \mathcal{D}(\hat{C}_n) [\hat{\rho}(t)]
```

where

```math
\mathcal{D}(\hat{C}_n) [\hat{\rho}(t)] = \hat{C}_n \hat{\rho}(t) \hat{C}_n^\dagger - \frac{1}{2} \hat{C}_n^\dagger \hat{C}_n \hat{\rho}(t) - \frac{1}{2} \hat{\rho}(t) \hat{C}_n^\dagger \hat{C}_n
```

for each combination in the ensemble.

# Arguments

- `H`: Hamiltonian of the system ``\hat{H}``. It can be either a [`QuantumObject`](@ref), a [`QuantumObjectEvolution`](@ref), or a `Tuple` of operator-function pairs.
- `ψ0`: Initial state(s) of the system. Can be a single [`QuantumObject`](@ref) or a `Vector` of initial states. It can be either a [`Ket`](@ref), [`Operator`](@ref), [`OperatorKet`](@ref), or [`SuperOperator`](@ref).
- `tlist`: List of time points at which to save either the state or the expectation values of the system.
- `c_ops`: List of collapse operators ``\{\hat{C}_n\}_n``. It can be either a `Vector` or a `Tuple`.
- `alg`: The algorithm for the ODE solver. The default is `DP5()`.
- `ensemblealg`: Ensemble algorithm to use for parallel computation. Default is `EnsembleThreads()`.
- `e_ops`: List of operators for which to calculate expectation values. It can be either a `Vector` or a `Tuple`.
- `params`: A `Tuple` of parameter sets. Each element should be an `AbstractVector` representing the sweep range for that parameter. The function will solve for all combinations of initial states and parameter sets.
- `progress_bar`: Whether to show the progress bar. Using non-`Val` types might lead to type instabilities.
- `matrix_form`: If `Val(true)`, keep each density matrix as an ``N \times N`` [`Operator`](@ref) and apply the Liouvillian lazily instead of materializing an ``N^2 \times N^2`` matrix.
  This is most useful for large Hilbert spaces, sparse operators, GPU calculations, and poorly sparse Liouvillians. For small or dense systems, the default vectorized form can be faster.
  Matrix form accepts [`Ket`](@ref) or [`Operator`](@ref) initial states and returns [`Operator`](@ref) states. Prefer `Val(true)` or `Val(false)` over `Bool` values when type stability matters.
- `kwargs`: The keyword arguments for the ODEProblem.

# Notes

- The initial state `ψ0` can also be [`SuperOperator`](@ref). This is useful for simulating many density matrices simultaneously or calculating propagator. For example, when `H` is a [`SuperOperator`](@ref), `ψ0` can be given as `qeye_like(H)` (an identity [`SuperOperator`](@ref) matrix).
- The function returns an array of solutions with dimensions matching the Cartesian product of initial states and parameter sets.
- If `ψ0` is a vector of `m` states and `params = (p1, p2, ...)` where `p1` has length `n1`, `p2` has length `n2`, etc., the output will be of size `(m, n1, n2, ...)`.
- If `H` is an [`Operator`](@ref), `ψ0` is a [`Ket`](@ref) and `c_ops` is `Nothing`, the function will call [`sesolve_map`](@ref) instead.
- See [`mesolve`](@ref) for more details.

# Returns

- An array of [`TimeEvolutionSol`](@ref) objects with dimensions `(length(ψ0), length(params[1]), length(params[2]), ...)`.
"""
function mesolve_map(
        H::Union{AbstractQuantumObject{HOpType}, Tuple},
        ψ0::AbstractVector{<:QuantumObject{StateOpType}},
        tlist::AbstractVector,
        c_ops::Union{Nothing, AbstractVector, Tuple} = nothing;
        alg::AbstractODEAlgorithm = DP5(),
        ensemblealg::EnsembleAlgorithm = EnsembleThreads(),
        e_ops::Union{Nothing, AbstractVector, Tuple} = nothing,
        params::Union{NullParameters, Tuple} = NullParameters(),
        progress_bar::Union{Val, Bool} = Val(true),
        matrix_form::Union{Val, Bool} = Val(false),
        kwargs...,
    ) where {HOpType <: Union{Operator, SuperOperatorType}, StateOpType <: Union{Ket, Operator, OperatorKet, SuperOperator}}
    (isoper(H) && all(isket, ψ0) && isnothing(c_ops)) && return sesolve_map(
        H,
        ψ0,
        tlist;
        alg = alg,
        ensemblealg = ensemblealg,
        e_ops = e_ops,
        params = params,
        progress_bar = progress_bar,
        kwargs...,
    )

    # mapping initial states and parameters
    # Convert to appropriate format based on state type
    matrix_form_val = makeVal(matrix_form)
    ψ0_iter = map(ψ0) do state
        T = _complex_float_type(eltype(state))
        if getVal(matrix_form_val)
            if isket(state) || isoper(state)
                to_dense(T, ket2dm(copy(state)).data)
            else
                throw(ArgumentError("When `matrix_form = Val(true)`, initial states for `mesolve_map` must be `Ket` or `Operator`."))
            end
        elseif isoperket(state) || issuper(state)
            to_dense(T, copy(state.data))
        else
            to_dense(T, mat2vec(ket2dm(copy(state)).data))
        end
    end
    if params isa NullParameters
        iter = collect(Iterators.product(ψ0_iter, [params])) |> vec # convert nx1 Matrix into Vector
    else
        iter = collect(Iterators.product(ψ0_iter, params...))
    end

    # we disable the progress bar of the mesolveProblem because we use a global progress bar for all the trajectories
    prob = mesolveProblem(
        H,
        first(ψ0),
        tlist,
        c_ops;
        e_ops = e_ops,
        params = first(iter)[2:end],
        progress_bar = Val(false),
        matrix_form = matrix_form_val,
        kwargs...,
    )

    return mesolve_map(prob, iter, alg, ensemblealg; progress_bar = progress_bar)
end
mesolve_map(
    H::Union{AbstractQuantumObject{HOpType}, Tuple},
    ψ0::QuantumObject{StateOpType},
    tlist::AbstractVector,
    c_ops::Union{Nothing, AbstractVector, Tuple} = nothing;
    kwargs...,
) where {HOpType <: Union{Operator, SuperOperator}, StateOpType <: Union{Ket, Operator, OperatorKet, SuperOperator}} =
    mesolve_map(H, [ψ0], tlist, c_ops; kwargs...)

# this method is for advanced usage
# User can define their own iterator structure, prob_func and output_func
#   - `prob_func`: Function to use for generating the ODEProblem.
#   - `output_func`: a `Tuple` containing the `Function` to use for generating the output of a single trajectory, the (optional) `Progress` object, and the (optional) `RemoteChannel` object.
#   - `safetycopy`: Whether to deep copy the problem before generating each trajectory. Defaults to `false` when using the built-in `prob_func` (already safe), and to `true` when a custom `prob_func` is supplied, since a custom `prob_func` that doesn't independently reset per-trajectory callback state (e.g. the e_ops save counter) would otherwise alias that state across trajectories (see issue #645). Pass `safetycopy = false` explicitly to opt back into the faster path with a custom `prob_func`, at your own risk.
#
# Return: An array of TimeEvolutionSol objects with the size same as the given iter.
function mesolve_map(
        prob::TimeEvolutionProblem{StateOpType, <:Dimensions, <:ODEProblem},
        iter::AbstractArray,
        alg::AbstractODEAlgorithm = DP5(),
        ensemblealg::EnsembleAlgorithm = EnsembleThreads();
        prob_func::Union{Function, Nothing} = nothing,
        output_func::Union{Tuple, Nothing} = nothing,
        safetycopy::Union{Bool, Nothing} = nothing,
        progress_bar::Union{Val, Bool} = Val(true),
    ) where {StateOpType <: Union{Ket, Operator, OperatorKet, SuperOperator}}
    # generate ensemble problem
    ntraj = length(iter)
    _prob_func = isnothing(prob_func) ? (prob, ctx) -> _se_me_map_prob_func(prob, ctx, iter) : prob_func
    _safetycopy = isnothing(safetycopy) ? !isnothing(prob_func) : safetycopy
    _output_func =
        isnothing(output_func) ?
        _ensemble_dispatch_output_func(
            ensemblealg,
            progress_bar,
            ntraj,
            _standard_output_func;
            progr_desc = "[mesolve_map] ",
        ) : output_func
    ens_prob = TimeEvolutionProblem(
        EnsembleProblem(prob.prob, prob_func = _prob_func, output_func = _output_func[1], safetycopy = _safetycopy),
        prob.times,
        prob.states_type,
        prob.dimensions,
        (progr = _output_func[2], channel = _output_func[3]),
    )

    sol = _ensemble_dispatch_solve(ens_prob, alg, ensemblealg, ntraj)

    # handle solution and make it become an Array of TimeEvolutionSol
    sol_vec = [_gen_mesolve_solution(sol.u[i], prob) for i in eachindex(sol.u)] # map is type unstable
    return reshape(sol_vec, size(iter))
end
