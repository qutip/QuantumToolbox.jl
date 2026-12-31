# ChangeLog

All notable changes to [`QuantumToolbox.jl`](https://github.com/qutip/QuantumToolbox.jl) will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased](https://github.com/qutip/QuantumToolbox.jl/tree/main)

- Fix wrong gradients of `sesolve` and `mesolve` with the adjoint methods of `SciMLSensitivity.jl` other than `BacksolveAdjoint` (e.g. `InterpolatingAdjoint` and `GaussAdjoint`), by no longer setting `save_everystep = false`, which is already the default. ([#808])
- Fix `eigsolve` with `sigma` for sparse complex matrices (e.g., Liouvillians), which now use `UMFPACKFactorization` by default, as the real ones. The default sparse LU of `LinearSolve.jl` uses static pivoting and could miss the eigenvalue closest to `sigma`. ([#816])
- Updates for GPU (CUDA) arrays ([#815]):
  - Support `Adapt.jl` for `QuantumObject` and `QuantumObjectEvolution`. This is now the standard way to convert quantum objects between CPU and GPU arrays, e.g., `adapt(CuArray, A)`, `adapt(CuArray{ComplexF32}, A)` or `adapt(Array, A)` (after `using Adapt`). It also works for quantum objects inside a `Tuple` or `NamedTuple`.
  - Fix `cu` and `adapt` for `QuantumObjectEvolution`, which previously returned the object on the CPU without converting it.
  - `cu(A)` now keeps the element type of quantum objects. The keyword argument `word_size` of `cu` is deprecated, use `adapt(CuArray{T}, A)` from `Adapt.jl` instead, e.g., `adapt(CuArray{ComplexF32}, A)`.
  - Remove type piracy of `LinearAlgebra.dot` in the CUDA extension.
- Fix `QobjEvo` throwing an `AssertionError` when built from a `Tuple` that contains only constant operators. ([#817], [#819])
- Fix `hilbert_dist` returning a complex number. It now returns a real number. ([#821])
- Improvements of the matrix form (`matrix_form = Val(true)`) of `liouvillian` and `lindblad_dissipator` for time-dependent operators ([#825]):
  - Merge all the terms acting on the same side of the density matrix into a single matrix, which strongly reduces the number of matrix products.
  - Fix wrong results of `L(ρ, p, t)` when the collapse operators are time-dependent. `mesolve` was not affected.
  - Fix `L(p, t)`, which threw a `MethodError`. It now returns a constant `QuantumObjectEvolution`.

## [v0.52.0]
Release date: 2026-11-13

- Add `default_eltype` to `QuantumToolbox.settings`, which sets the element type of the quantum objects created without specifying it, e.g., `destroy(N)` or `fock(N, j)`. Add also `show_eltype_warning`, which warns (once) when a quantum object is created with an element type more general than `default_eltype`. ([#803])
- Rename `ProgressMeterKWARGS` in `QuantumToolbox.settings` to `progressmeter_kwargs`. The old name is deprecated. ([#803])
- Fix type-instability of the progress bar, which also allows a custom `output` stream in `progressmeter_kwargs`. ([#803])
- Add `QuantumInterface.jl` extension, which extends its `tensor`, `⊗`, `expect`, `variance`, `fidelity`, `entropy_vn`, `ptrace`, and `commutator` for `QuantumObject`. This allows resolving the name conflicts with the packages built on `QuantumInterface.jl` (e.g., `QuantumOptics.jl` and `SecondQuantizedAlgebra.jl`) by explicitly importing these functions from one of them. Note that `QuantumInterface.ptrace` follows the convention of `QuantumInterface.jl`, namely the given indices are the subsystems to trace out. The functions exported by `QuantumToolbox` are not changed. ([#805])
- Add `ensemblealg`, `matrix_form`, and `max_t_plus_tau` keyword arguments to the two-time correlation functions ([#801]):
  - The `τ`-evolution starting from every `t` is now solved with `mesolve_map` in parallel.
  - `matrix_form` allows matrix form support instead of vectorizing the density matrices. 
  - Add keyword argument `max_t_plus_tau` to align with `qutip` (python).
- [lib] Bump `QuantumToolboxCore` version to `v0.4.0`. ([#807])
- [lib] Bump `QuantumToolboxVisual` version to `v0.3.0`. ([#807])

## [v0.51.1]
Release date: 2026-10-16

- Fix documentation. ([#797])

## [v0.51.0]
Release date: 2026-10-12

- Add `mcsolve_map` to solve the quantum trajectories for multiple initial states and parameter sets. All the trajectories of all the combinations are solved within a single `EnsembleProblem`, interleaved over the combinations to balance the load, and each trajectory is reduced to its states, expectation values and jump records before being returned, which reduces the memory usage and the data sent back by the workers of distributed ensembles. ([#790])
- Fix `EnsembleDistributed` and `EnsembleSplitThreads` failing with `progress_bar = Val(false)` in `sesolve_map`, `mesolve_map`, `mcsolve`, `ssesolve`, and `smesolve`. ([#790])
- Fix `eigsolve` and `eigsolve_al` (restarted Arnoldi) stalling when the `eigvals`-th and the next Ritz values tie in `sortby`, e.g. a complex-conjugate pair of a Hermiticity-preserving map. Tied values are now kept together at each restart, and convergence is checked only on the wanted eigenvalues. ([#791])
- Fix `mcsolveProblem` and `mcsolveEnsembleProblem` consuming a random number from `rng` when building the problem, which made reusing a built problem with a new `rng` not reproduce `mcsolve(...; rng = rng)`. The threshold of the first jump is now drawn when the solver starts, and it has the precision of the system instead of always `Float64`. Seeded `mcsolve` results change. ([#792])
- Remove `ContinuousLindbladJumpCallback`, `DiscreteLindbladJumpCallback`, and keyword argument `jump_callback`. The jumps are now always handled by the continuous callback with `interp_points = 0`, which is exact. This change affects all `mcsolve`-related functions, including: ([#792])
  - `mcsolve`
  - `mcsolveProblem`
  - `mcsolveEnsembleProblem`
  - `mcsolve_map`
  - `dsf_mcsolve`
  - `dsf_mcsolveEnsembleProblem`
- [lib] Bump `QuantumToolboxCore` version to `v0.3.1`. ([#795])

## [v0.50.0]
Release date: 2026-10-02

- Fix type inference failures in `ssesolve` and `smesolve`. Their `SDEProblem` was built without specifying a solver specialization level, defaulting to `SciMLBase.AutoSpecialize`. After this update, we build their `SDEProblem` with `SciMLBase.FullSpecialize`, matching what `sesolve`/`mesolve`/`mcsolve` already do. ([#776])
- Reduce the memory allocated by the multi-trajectory solvers. `mcsolve`, `ssesolve`, `smesolve` (with the default `keep_runs_results = Val(false)`) and `average_states` now accumulate the average of the states in place, averaging kets with one matrix product per 64 trajectories (10 times faster for `N = 960`), and `mcsolve`, `sesolve_map` and `mesolve_map` no longer deep-copy the matrices of the constant terms of the operator for each trajectory. For `mcsolve` with `N = 120` and `200` trajectories, the total memory allocated drops from `188` MiB to `10` MiB. ([#778])
- Simplify solving an ensemble problem generated by `mcsolveEnsembleProblem`, `ssesolveEnsembleProblem` or `smesolveEnsembleProblem`. The problem now stores `ntraj` and `ensemblealg`, which were needed to build its progress bar, so they are no longer passed again to the solver, while `keep_runs_results` (and `normalize_states` for `mcsolve`) became keyword arguments, e.g., `mcsolve(ens_prob, alg; keep_runs_results = Val(true))`. ([#778])

## [v0.49.0]
Release date: 2026-09-19

- Support weighted number operators (`N = \sum_j c_j a_j^\dagger a_j`) for excitation number restricted (ENR) spaces through the new `excitation_weights` keyword argument of `EnrSpace` (and the `enr_*` functions), useful for Hamiltonians that conserve a weighted excitation number such as parametric down-conversion. ([#663], [#739])
- [lib] Introduce `QuantumToolboxVisual` library. ([#766])
- [lib] Fix `SVector`-related errors in `Core` library. Now we use `StaticArrays` as dependency instead of `StaticArraysCore`. ([#771])
- [lib] Bump `QuantumToolboxCore` version to `v0.3.0`. ([#772])
- [lib] Bump `QuantumToolboxVisual` version to `v0.2.0`. ([#775])

## [v0.48.0]
Release date: 2026-09-11

- [lib] Introduce `QuantumToolboxCore` library. ([#686], [#753])
- [lib] Move more basic functionalities to `QuantumToolboxCore` library. ([#751])
- Show extension information in `versioninfo`. ([#767])
- Add support for matrix form `liouvillian`, `liouvillian_dressed_nonsecular` and `mesolve` time evolution. By setting `matrix_form = Val(true)`, the density matrix is not vectorized, which improves the memory efficiency for large systems. The superoperators are now stored through SciMLOperators.jl objects. ([#707])
- Speed up `mcsolve` by changing the default of `ContinuousLindbladJumpCallback` from `interp_points = 10` to `interp_points = 0`. Since `mcsolve` propagates the unnormalized state under the non-Hermitian effective Hamiltonian, `d⟨ψ|ψ⟩/dt = -Σₙ⟨ψ|Ĉₙ†Ĉₙ|ψ⟩ ≤ 0`, so the norm decreases monotonically between jumps and the jump condition can change sign at most once per solver step. Checking only the step endpoints is therefore exact, whereas the previous default also evaluated the ODE interpolant at 9 interior points on every accepted step. Trajectories are bit-for-bit unchanged; the driven Jaynes-Cummings benchmark gets `1.2x` to `1.6x` faster, with the largest gains at small Hilbert space dimensions. Pass `interp_points > 0` to restore the old behaviour, which is only needed if a deliberately non-Hermitian `H` breaks the monotonicity of the norm. ([#752])
- [lib] Bump `QuantumToolboxCore` version to `v0.2.0`. ([#769])

## [v0.47.3]
Release date: 2026-07-28

- Add documentation about arbitrary precision computations. ([#745])
- Fix `e_ops` expectation values being always stored as `ComplexF64` in `sesolve`, `mesolve`, `mcsolve`, `ssesolve`, and `smesolve`. They now follow the element type of the problem, so that arbitrary precision solutions return `sol.expect` with the requested precision instead of silently narrowing it to double precision. ([#745])
- Fix `sesolve_map` and `mesolve_map` sharing mutable e_ops-saving callback state across trajectories when a custom `prob_func` is supplied, which could throw a `BoundsError` or produce incorrect results. Both now accept a `safetycopy` keyword (smart-defaulting to `true` for a custom `prob_func`, `false` otherwise) mirroring `SciMLBase.EnsembleProblem`. ([#645], [#747])
- Fix the number of solver steps in `ssesolve` and `smesolve` scaling with `length(tlist)` whenever `e_ops` or a progress bar was given. `tstops = tlist` was being forced for every callback, but it is only required by `store_measurement = true` (to reconstruct `dW/dt`); expectation values are recorded by interpolation, as in `mesolve`. Solves with `e_ops` are now up to several times faster and their cost no longer depends on the output resolution. ([#748])

## [v0.47.2]
Release date: 2026-06-21

- Add support for time-dependent collapse operators (`QobjEvo`) in `mcsolve`. ([#733])
- Support `Base.lastindex` (`end`) for quantum objects. ([#736])

## [v0.47.1]
Release date: 2026-06-11

- Improvement for `multisite_operator` ([#722], [#725], [#727]):
  - Add a convenient method when the Hilbert space dimension of all sites are equal.
  - Improve the documentation and docstring. 
- Updates for `fdestroy` and `fcreate`:
  - Efficient Jordan Wigner transformation. ([#723])
  - Add Bravyi-Kitaev fermion-to-qubit mapping via the keyword argument `method = :BK` (`method = :JW` for Jordan-Wigner transformation remains the default). ([#724])
- Fix `mcsolve` error when both keyword arguments `e_ops` and `save_end=false` are specified. ([#728])
- Fix wrong order in filtered kronecker product in `liouvillian_dressed_nonsecular`. ([#729])

## [v0.47.0]
Release date: 2026-05-19

- Fix `entropy_mutual` (mutual information) when the input state is a pure state (`Ket`). ([#716])
- Use `expm1` in `n_thermal` for stability. ([#717], [#718])
- Use `CUDACore` and `cuSPARSE` as dependencies instead of `CUDA`. ([#687])

## [v0.46.0]
Release date: 2026-05-11

- Several improvements in `SteadyStateSolver`:
  - Allow specifying initial guess for `SteadyStateLinearSolver`. ([#698])
  - Add keyword argument (`return_details`) to `SteadyStateODESolver` and `SteadyStateLinearSolver`. ([#708])
  - Simplify the implementation of `SteadyStateDirectSolver` and `SteadyStateLinearSolver`. ([#708])
  - Move `steadystate_floquet` to deprecated function, use `steadystate_fourier` instead. ([#708])
- Bump compat for several package of SciML ecosystem. ([#697])
  - `SciMLBase.jl` v3
  - `OrdinaryDiffEqCore.jl` v4
  - `OrdinaryDiffEqLowOrderRK.jl` v2
  - `OrdinaryDiffEqVerner.jl` v2
  - `StochasticDiffEqHighOrder.jl` v2

## [v0.45.0]
Release date: 2026-04-19

- Restructure `Dimensions` and `Space` to align with `qutip` (`Python`) ([#659]). Note that this update basically overwrites many changes made in PR [#600]:
  - Replace `ProductDimensions` and `HilbertSpace` structures with `Dimensions` + `Space`/`TensorSpace`/`LiouvilleSpace`.
  - Remove `get_hilbert_size` and `get_liouville_size`, and use `get_size` instead.
- Use `Base.AbstractVecOrTuple` for type definitions. ([#679], [#683])
- Allow specifying random number generator by keyword argument `rng` for the following random `Qobj` generating functions ([#680]): 
  - `rand_ket`
  - `rand_dm`
  - `rand_unitary`
- Fix benchmarks instability for autodiff. ([#681])
- Use `StochasticDiffEqHighOrder` as dependency instead of `StochasticDiffEq` for stochastic solvers. ([#682])
- Fix arithmetic operations (`+`, `-`, `*`) for quantum objects. ([#688])
- Throw `ArgumentError` for the functions that should not allow time-dependent collapse operators (`c_ops`). ([#689])
- Use FillArrays for `qeye` and better support to GPU for `steadystate` and `correlation` functions. ([#690])
- Improve `correlation_2op_1t` and `correlation_3op_1t`. ([#692])

## [v0.44.0]
Release date: 2026-03-11

- Align with last changes in CUDA.jl v5.9.6+. Use `GPUArrays.AbstractGPUSparseArray` instead of `CUDA.CUSPARSE.AbstractCuSparseArray` to support more GPU backends. ([#625])
- Update to DocumenterVitepress.jl `v0.3`. ([#667])
- Add limit tests of the filter in `liouvillian_dressed_nonsecular`. In the limit of the filter width going to zero, we should recover the dressed liouvillian within secular approximation (see, e.g., https://doi.org/10.1103/PhysRevA.84.043832). ([#669])
- Support generic `AbstractMatrix` for `mat2vec`. ([#670])

## [v0.43.1]
Release date: 2026-02-23

- Remove internal function `_check_dims_to`. ([#657])
- Improve memory efficiency of `liouvillian_dressed_nonsecular` by implementing the filtering directly during the Kronecker product. ([#656])

## [v0.43.0]
Release date: 2026-02-04

- Restructure `Dimensions` and `Space`. Avoid using `prod(::Dimensions)` for getting matrix sizes, and instead use `get_hilbert_size` and `get_liouville_size`. ([#600])
- Merge `ProductDimensions` and `GeneralProductDimensions` into `ProductDimensions`. The dimensions are now assumed to be always general. This simplifies the structure and usage of dimensions. ([#649])
- Add support to time-dependent Hamiltonian and collapse operators in `lr_mesolve`. ([#650])
- Adapt time evolution solver options as well as `spre` and `spost` identity type to input. ([#653])

## [v0.42.0]
Release date: 2026-01-17

- Allow specifying element types (`eltype`) for states and operators generating functions. ([#641])

## [v0.41.0]
Release date: 2026-01-12

- Introduce `matrix_heatmap` and `matrix_histogram` for visualizing operators. ([#621])
- Allow rectangular eigenvector matrices in `liouvillian_generalized` and expand its documentation with proper citation. Rename it to `liouvillian_dressed_nonsecular`. ([#624])
- Optimize `liouvillian_dressed_nonsecular`: avoid O(N⁴) dense filter matrices. ([#627])
- Restrict `CUDA.jl` version compatibility to < 5.9.6 due to breaking changes in that release. ([#630])
- Move from `JuliaFormatter.jl` to `Runic.jl` for code formatting. ([#633])
- Improve eigsolve_al initial state handling and returned values and vectors. ([#636])
- Convert `tlist` to promoted type in all time evolution solvers. ([#638])

## [v0.40.0]
Release date: 2025-12-21

- Add error message for bad input in state/operator generating functions ([#603])
- Extend `sesolve` and `mesolve` to handle `Operator` and `SuperOperator` as initial conditions for propagator calculation. This introduces a `states_type` field to `TimeEvolutionProblem`. ([#606], [#619])
- Support time-dependent operators on `dsf_mesolve` ([#610])
- Fix `thermal_dm` and `enr_thermal_dm` for extreme cases. ([#614], [#613])

## [v0.39.1]
Release date: 2025-11-19

- Add `spre` and `spost` methods for `ComposedOperator` and cache propagator in every time evolution solver. ([#596])

## [v0.39.0]
Release date: 2025-11-17

- Change default solver detection in `eigensolve` when using `sigma` keyword argument (shift-inverse algorithm). If the operator is a `SparseMatrixCSC`, the default solver is `UMFPACKFactorization`, otherwise it is automatically chosen by LinearSolve.jl, depending on the type of the operator. ([#580]) 
- Add keyword argument `assume_hermitian` to `liouvillian`. This allows users to disable the assumption that the Hamiltonian is Hermitian. ([#581])
- Improve accuracy of ODE solvers for general cases. ([#586])
- Use LinearSolve's internal methods for preconditioners in `SteadyStateLinearSolver`. ([#588])
- Use `FillArrays.jl` for handling superoperators. This makes the code cleaner and potentially more efficient. ([#589])
- Make sure state generating functions return dense array by default. ([#591])

## [v0.38.1]
Release date: 2025-10-27

- Add `ProgressMeterKWARGS` in `QuantumToolbox.settings` for customizing progress bar. ([#579])

## [v0.38.0]
Release date: 2025-10-27

- Introduce new methods of `sesolve_map` and `mesolve_map` for advanced usage. Users can now customize their own `iter`ator structure, `prob_func` and `output_func`. ([#565])
- Use `ProgressMeter.jl` for progress bar rather than our in-house implementation. ([#569], [#575])
- Simplify type structure for time evolution solutions. ([#572])
- Add support to arbitrary precision computation. Tested for `sesolve`, `mesolve` and `eigensolve`. ([#576])

## [v0.37.0]
Release date: 2025-10-12

- Fix `cite()` bibtex output. ([#552])
- Implement `sesolve_map` and `mesolve_map` for solving multiple initial states and parameter sets in parallel. ([#554])
- Add `qeye_like` and `qzero_like`, which are synonyms of `one` and `zero`. ([#555])
- Add steadystate and DSF benchmarks. The `SteadyStateODESOlver` tolerances are lowered to `terminate_reltol=1e-4` and `terminate_abstol=1e-6` to improve speed at the cost of accuracy. ([#557])

## [v0.36.0]
Release date: 2025-09-29

- Add `QuantumToolbox.cite()` for bibtex generator of `QuantumToolbox.jl`. ([#544])
- Add `sortby` and `rev` keyword arguments to eigensolvers. ([#546])

## [v0.35.0]
Release date: 2025-09-03

- Add support of `QobjEvo` for `steadystate` (ODE solver only). ([#536])
- Changes to `SteadyStateODESolver`. ([#537])
  - Introduce the tolerances for `steadystate` terminate condition (two new fields: `terminate_reltol = 1e-5` and `terminate_abstol = 1e-7`)
  - Fix keyword argument handling for `SteadyStateODESolver` before passing to `mesolve`.
- Fix incorrect `negativity` and `partial_transpose` for arbitrary subsystem dimension. ([#539])

## [v0.34.1]
Release date: 2025-08-23

- Improve Bloch sphere rendering for animation. ([#520])
- Add support to `Enzyme.jl` for `sesolve` and `mesolve`. ([#531])

## [v0.34.0]
Release date: 2025-07-29

- Improve efficiency of `bloch_redfield_tensor` by avoiding unnecessary conversions. ([#509])
- Support `SciMLOperators v1.4+`. ([#470])
- Fix compatibility with `Makie v0.24+`. ([#513])
- Add `keep_runs_results` option for multi-trajectory solvers to align with `QuTiP`. ([#512])
  - Breaking changes for multi-trajectory solutions:
    - the original fields `expect` and `states` now store the results depend on keyword argument `keep_runs_results` (decide whether to store all trajectories results or not).
    - remove field `average_expect`
    - remove field `runs_expect`
  - New statistical analysis functions:
    - `average_states`
    - `average_expect`
    - `std_expect`
- Add support to ForwardDiff.jl for `sesolve` and `mesolve`. ([#515])
- Add documentation about automatic differentiation. ([#517])

## [v0.33.0]
Release date: 2025-07-22

- Implement `EnrSpace` and corresponding functionality. ([#500])
- Check for orthogonality breakdown in `Lanczos` solver for `spectrum`. ([#501])
- Store both `times` and `times_states` in time evolution solutions. ([#506], [#504])
- Fix errors in `Julia v1.12`. ([#507])

## [v0.32.1]
Release date: 2025-06-24

This is a release just for updating documentation.

## [v0.32.0]
Release date: 2025-06-23

- Introduce `Lanczos` solver for `spectrum`. ([#476])
- Add Bloch-Redfield master equation solver. ([#473])
- Implement Bloch Sphere rendering and align style with qutip. ([#472], [#480], [#485], [#487], [#489])
- Add `Base.copy` method for `AbstractQuantumObject`. ([#486])
- Add documentation for Bloch-Redfield master equation. ([#494])

## [v0.31.1]
Release date: 2025-05-16

- Introduce `QuantumToolbox.settings` and `auto_tidyup`. ([#460])

## [v0.31.0]
Release date: 2025-05-03

- Return `sesolve` when `mesolve` allows it. ([#455])
- Simplify structure of `QuantumObjectType`s. ([#456])

## [v0.30.1]
Release date: 2025-04-24

- Support different length for `to` and `from` on GeneralDimensions. ([#448])
- Extend the `Makie.jl` extension to all the other available backends. ([#450])
- Fix definition of noise derivative in stochastic solvers. ([#453])

## [v0.30.0]
Release date: 2025-04-12

- Make CUDA conversion more general using Adapt.jl. ([#436], [#437])
- Make the generation of `fock` states non-mutating to support Zygote.jl. ([#438])
- Remove Reexport.jl from the dependencies. ([#443])
- Add support for automatic differentiation for `sesolve` and `mesolve`. ([#440])

## [v0.29.1]
Release date: 2025-03-07

- Minor changes for GPU matrices element type and word size handling. ([#430])

## [v0.29.0]
Release date: 2025-03-07

- Add support for `OperatorKet` state input for `mesolve` and `smesolve`. ([#423])
- Introduce `plot_fock_distribution` to plot the population of a state (ket, bra, or density matrix) in its basis (assumed to be Fock basis). ([#428])

## [v0.28.0]
Release date: 2025-02-22

- Support for single `AbstractQuantumObject` in `sc_ops` for faster specific method in `ssesolve` and `smesolve`. ([#408])
- Change save callbacks from `PresetTimeCallback` to `FunctionCallingCallback`. ([#410])
- Align `eigenstates` and `eigenenergies` to QuTiP. ([#411])
- Introduce `vector_to_operator` and `operator_to_vector`. ([#413])
- Introduce some entropy related functions. ([#414], [#416])
  - `entropy_linear`
  - `entropy_mutual`
  - `entropy_conditional`
  - `entropy_relative`
- Fix `entanglement` and introduce `concurrence`. ([#414], [#418], [#419])
- Introduce some metric functions. ([#414], [#420])
  - `hilbert_dist`
  - `hellinger_dist`
  - `bures_dist`
  - `bures_angle`
- Align `steadystate` ODE solver to other methods and improve GPU support. ([#421])

## [v0.27.0]
Release date: 2025-02-14

- Rename `sparse_to_dense` as `to_dense` and `dense_to_sparse` as `to_sparse`. ([#392])
- Fix erroneous definition of the stochastic term in `smesolve`. ([#393])
- Change name of `MultiSiteOperator` to `multisite_operator`. ([#394])
- Fix `smesolve` for specifying initial state as density matrix. ([#395])
- Add more generic solver for `steadystate_floquet` to allow more linear solvers. ([#396])
- Fix time evolution output when using `saveat` keyword argument. ([#398])
- Align some attributes of `mcsolve`, `ssesolve` and `smesolve` results with `QuTiP`. ([#402])
- Improve ensemble generation of `ssesolve` and change parameters handling on stochastic processes. ([#403])
- Set default trajectories to 500 and rename the keyword argument `ensemble_method` to `ensemblealg`. ([#405])
- Introduce measurement on `ssesolve` and `smesolve`. ([#404])

## [v0.26.0]
Release date: 2025-02-09

- Fix CUDA `sparse_to_dense`. ([#386])
- Improve pseudo inverse spectrum solver. ([#388])
- Add `smesolve` function for stochastic master equation. ([#389])

## [v0.25.2]
Release date: 2025-02-02

- Move code quality dependencies to separate environment. ([#380])
- Add additional normalization of the state during time evolution of `ssesolve`. This improves the numerical stability of the solver. ([#383])

## [v0.25.1]
Release date: 2025-01-29

- Fix Dynamical Fock Dimension states saving due to wrong saving of dimensions. ([#375])
- Support a list of observables for `expect`. ([#374], [#376])
- Add checks for `tlist` in time evolution solvers. The checks are to ensure that `tlist` is not empty, the elements are in increasing order, and the elements are unique. ([#378])

## [v0.25.0]
Release date: 2025-01-20

- Change the structure of block diagonalization functions, using `BlockDiagonalForm` struct and changing the function name from `bdf` to `block_diagonal_form`. ([#349])
- Add **GPUArrays** compatibility for `ptrace` function, by using **KernelAbstractions.jl**. ([#350])
- Introduce `Space`, `Dimensions`, `GeneralDimensions` structures to support wider definitions and operations of `Qobj/QobjEvo`, and potential functionalities in the future. ([#271], [#353], [#360])
- Improve lazy tensor warning for `SciMLOperators`. ([#370])
- Change order of `AbstractQuantumObject` data type. For example, from `QuantumObject{DataType,ObjType,DimsType}` to `QuantumObject{ObjType,DimsType,DataType}`. ([#371])

## [v0.24.0]
Release date: 2024-12-13

- Improve the construction of `QobjEvo`. ([#338], [#339])
- Support `Base.zero` and `Base.one` for `AbstractQuantumObject`. ([#342], [#346])
- Introduce visualization and function `plot_wigner` for easy plotting of Wigner functions. ([#86], [#292], [#347])

## [v0.23.1]
Release date: 2024-12-06

- Update `[compat]` to fix the incompatibility between `QuantumToolbox v0.22.0+` and `DiffEqCallbacks < v4.2.1`. ([#335])

## [v0.23.0]
Release date: 2024-12-04

- Change `SingleSiteOperator` with the more general `MultiSiteOperator`. ([#324])
- Make `spectrum` and `correlation` functions align with `Python QuTiP`, introduce spectrum solver `PseudoInverse`, remove spectrum solver `FFTCorrelation`, and introduce `spectrum_correlation_fft`. ([#330])

## [v0.22.0]
Release date: 2024-11-20

- Change the parameters structure of `sesolve`, `mesolve` and `mcsolve` functions to possibly support automatic differentiation. ([#311])
- Fix type instability and reduce extra memory allocation in `liouvillian`. ([#315], [#318])

## [v0.21.5]
Release date: 2024-11-15

- This is a demonstration of how to bump version number and also modify `CHANGELOG.md` before new release. ([#309])

## [v0.21.4]
Release date: 2024-11-13

- This is just a demonstration about [`Changelog.jl`](https://github.com/JuliaDocs/Changelog.jl). ([#139], [#306])


<!-- Links generated by Changelog.jl -->

[v0.21.4]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.21.4
[v0.21.5]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.21.5
[v0.22.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.22.0
[v0.23.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.23.0
[v0.23.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.23.1
[v0.24.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.24.0
[v0.25.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.25.0
[v0.25.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.25.1
[v0.25.2]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.25.2
[v0.26.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.26.0
[v0.27.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.27.0
[v0.28.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.28.0
[v0.29.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.29.0
[v0.29.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.29.1
[v0.30.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.30.0
[v0.30.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.30.1
[v0.31.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.31.0
[v0.31.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.31.1
[v0.32.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.32.0
[v0.32.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.32.1
[v0.33.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.33.0
[v0.34.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.34.0
[v0.34.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.34.1
[v0.35.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.35.0
[v0.36.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.36.0
[v0.37.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.37.0
[v0.38.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.38.0
[v0.38.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.38.1
[v0.39.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.39.0
[v0.39.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.39.1
[v0.40.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.40.0
[v0.41.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.41.0
[v0.42.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.42.0
[v0.43.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.43.0
[v0.43.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.43.1
[v0.44.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.44.0
[v0.45.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.45.0
[v0.46.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.46.0
[v0.47.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.47.0
[v0.47.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.47.1
[v0.47.2]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.47.2
[v0.47.3]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.47.3
[v0.48.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.48.0
[v0.49.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.49.0
[v0.50.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.50.0
[v0.51.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.51.0
[v0.51.1]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.51.1
[v0.52.0]: https://github.com/qutip/QuantumToolbox.jl/releases/tag/v0.52.0
[#86]: https://github.com/qutip/QuantumToolbox.jl/issues/86
[#139]: https://github.com/qutip/QuantumToolbox.jl/issues/139
[#271]: https://github.com/qutip/QuantumToolbox.jl/issues/271
[#292]: https://github.com/qutip/QuantumToolbox.jl/issues/292
[#306]: https://github.com/qutip/QuantumToolbox.jl/issues/306
[#309]: https://github.com/qutip/QuantumToolbox.jl/issues/309
[#311]: https://github.com/qutip/QuantumToolbox.jl/issues/311
[#315]: https://github.com/qutip/QuantumToolbox.jl/issues/315
[#318]: https://github.com/qutip/QuantumToolbox.jl/issues/318
[#324]: https://github.com/qutip/QuantumToolbox.jl/issues/324
[#330]: https://github.com/qutip/QuantumToolbox.jl/issues/330
[#335]: https://github.com/qutip/QuantumToolbox.jl/issues/335
[#338]: https://github.com/qutip/QuantumToolbox.jl/issues/338
[#339]: https://github.com/qutip/QuantumToolbox.jl/issues/339
[#342]: https://github.com/qutip/QuantumToolbox.jl/issues/342
[#346]: https://github.com/qutip/QuantumToolbox.jl/issues/346
[#347]: https://github.com/qutip/QuantumToolbox.jl/issues/347
[#349]: https://github.com/qutip/QuantumToolbox.jl/issues/349
[#350]: https://github.com/qutip/QuantumToolbox.jl/issues/350
[#353]: https://github.com/qutip/QuantumToolbox.jl/issues/353
[#360]: https://github.com/qutip/QuantumToolbox.jl/issues/360
[#370]: https://github.com/qutip/QuantumToolbox.jl/issues/370
[#371]: https://github.com/qutip/QuantumToolbox.jl/issues/371
[#374]: https://github.com/qutip/QuantumToolbox.jl/issues/374
[#375]: https://github.com/qutip/QuantumToolbox.jl/issues/375
[#376]: https://github.com/qutip/QuantumToolbox.jl/issues/376
[#378]: https://github.com/qutip/QuantumToolbox.jl/issues/378
[#380]: https://github.com/qutip/QuantumToolbox.jl/issues/380
[#383]: https://github.com/qutip/QuantumToolbox.jl/issues/383
[#386]: https://github.com/qutip/QuantumToolbox.jl/issues/386
[#388]: https://github.com/qutip/QuantumToolbox.jl/issues/388
[#389]: https://github.com/qutip/QuantumToolbox.jl/issues/389
[#392]: https://github.com/qutip/QuantumToolbox.jl/issues/392
[#393]: https://github.com/qutip/QuantumToolbox.jl/issues/393
[#394]: https://github.com/qutip/QuantumToolbox.jl/issues/394
[#395]: https://github.com/qutip/QuantumToolbox.jl/issues/395
[#396]: https://github.com/qutip/QuantumToolbox.jl/issues/396
[#398]: https://github.com/qutip/QuantumToolbox.jl/issues/398
[#402]: https://github.com/qutip/QuantumToolbox.jl/issues/402
[#403]: https://github.com/qutip/QuantumToolbox.jl/issues/403
[#404]: https://github.com/qutip/QuantumToolbox.jl/issues/404
[#405]: https://github.com/qutip/QuantumToolbox.jl/issues/405
[#408]: https://github.com/qutip/QuantumToolbox.jl/issues/408
[#410]: https://github.com/qutip/QuantumToolbox.jl/issues/410
[#411]: https://github.com/qutip/QuantumToolbox.jl/issues/411
[#413]: https://github.com/qutip/QuantumToolbox.jl/issues/413
[#414]: https://github.com/qutip/QuantumToolbox.jl/issues/414
[#416]: https://github.com/qutip/QuantumToolbox.jl/issues/416
[#418]: https://github.com/qutip/QuantumToolbox.jl/issues/418
[#419]: https://github.com/qutip/QuantumToolbox.jl/issues/419
[#420]: https://github.com/qutip/QuantumToolbox.jl/issues/420
[#421]: https://github.com/qutip/QuantumToolbox.jl/issues/421
[#423]: https://github.com/qutip/QuantumToolbox.jl/issues/423
[#428]: https://github.com/qutip/QuantumToolbox.jl/issues/428
[#430]: https://github.com/qutip/QuantumToolbox.jl/issues/430
[#436]: https://github.com/qutip/QuantumToolbox.jl/issues/436
[#437]: https://github.com/qutip/QuantumToolbox.jl/issues/437
[#438]: https://github.com/qutip/QuantumToolbox.jl/issues/438
[#440]: https://github.com/qutip/QuantumToolbox.jl/issues/440
[#443]: https://github.com/qutip/QuantumToolbox.jl/issues/443
[#448]: https://github.com/qutip/QuantumToolbox.jl/issues/448
[#450]: https://github.com/qutip/QuantumToolbox.jl/issues/450
[#453]: https://github.com/qutip/QuantumToolbox.jl/issues/453
[#455]: https://github.com/qutip/QuantumToolbox.jl/issues/455
[#456]: https://github.com/qutip/QuantumToolbox.jl/issues/456
[#460]: https://github.com/qutip/QuantumToolbox.jl/issues/460
[#470]: https://github.com/qutip/QuantumToolbox.jl/issues/470
[#472]: https://github.com/qutip/QuantumToolbox.jl/issues/472
[#473]: https://github.com/qutip/QuantumToolbox.jl/issues/473
[#476]: https://github.com/qutip/QuantumToolbox.jl/issues/476
[#480]: https://github.com/qutip/QuantumToolbox.jl/issues/480
[#485]: https://github.com/qutip/QuantumToolbox.jl/issues/485
[#486]: https://github.com/qutip/QuantumToolbox.jl/issues/486
[#487]: https://github.com/qutip/QuantumToolbox.jl/issues/487
[#489]: https://github.com/qutip/QuantumToolbox.jl/issues/489
[#494]: https://github.com/qutip/QuantumToolbox.jl/issues/494
[#500]: https://github.com/qutip/QuantumToolbox.jl/issues/500
[#501]: https://github.com/qutip/QuantumToolbox.jl/issues/501
[#504]: https://github.com/qutip/QuantumToolbox.jl/issues/504
[#506]: https://github.com/qutip/QuantumToolbox.jl/issues/506
[#507]: https://github.com/qutip/QuantumToolbox.jl/issues/507
[#509]: https://github.com/qutip/QuantumToolbox.jl/issues/509
[#512]: https://github.com/qutip/QuantumToolbox.jl/issues/512
[#513]: https://github.com/qutip/QuantumToolbox.jl/issues/513
[#515]: https://github.com/qutip/QuantumToolbox.jl/issues/515
[#517]: https://github.com/qutip/QuantumToolbox.jl/issues/517
[#520]: https://github.com/qutip/QuantumToolbox.jl/issues/520
[#531]: https://github.com/qutip/QuantumToolbox.jl/issues/531
[#536]: https://github.com/qutip/QuantumToolbox.jl/issues/536
[#537]: https://github.com/qutip/QuantumToolbox.jl/issues/537
[#539]: https://github.com/qutip/QuantumToolbox.jl/issues/539
[#544]: https://github.com/qutip/QuantumToolbox.jl/issues/544
[#546]: https://github.com/qutip/QuantumToolbox.jl/issues/546
[#552]: https://github.com/qutip/QuantumToolbox.jl/issues/552
[#554]: https://github.com/qutip/QuantumToolbox.jl/issues/554
[#555]: https://github.com/qutip/QuantumToolbox.jl/issues/555
[#557]: https://github.com/qutip/QuantumToolbox.jl/issues/557
[#565]: https://github.com/qutip/QuantumToolbox.jl/issues/565
[#569]: https://github.com/qutip/QuantumToolbox.jl/issues/569
[#572]: https://github.com/qutip/QuantumToolbox.jl/issues/572
[#575]: https://github.com/qutip/QuantumToolbox.jl/issues/575
[#576]: https://github.com/qutip/QuantumToolbox.jl/issues/576
[#579]: https://github.com/qutip/QuantumToolbox.jl/issues/579
[#580]: https://github.com/qutip/QuantumToolbox.jl/issues/580
[#581]: https://github.com/qutip/QuantumToolbox.jl/issues/581
[#586]: https://github.com/qutip/QuantumToolbox.jl/issues/586
[#588]: https://github.com/qutip/QuantumToolbox.jl/issues/588
[#589]: https://github.com/qutip/QuantumToolbox.jl/issues/589
[#591]: https://github.com/qutip/QuantumToolbox.jl/issues/591
[#596]: https://github.com/qutip/QuantumToolbox.jl/issues/596
[#600]: https://github.com/qutip/QuantumToolbox.jl/issues/600
[#603]: https://github.com/qutip/QuantumToolbox.jl/issues/603
[#606]: https://github.com/qutip/QuantumToolbox.jl/issues/606
[#610]: https://github.com/qutip/QuantumToolbox.jl/issues/610
[#613]: https://github.com/qutip/QuantumToolbox.jl/issues/613
[#614]: https://github.com/qutip/QuantumToolbox.jl/issues/614
[#619]: https://github.com/qutip/QuantumToolbox.jl/issues/619
[#621]: https://github.com/qutip/QuantumToolbox.jl/issues/621
[#624]: https://github.com/qutip/QuantumToolbox.jl/issues/624
[#625]: https://github.com/qutip/QuantumToolbox.jl/issues/625
[#627]: https://github.com/qutip/QuantumToolbox.jl/issues/627
[#630]: https://github.com/qutip/QuantumToolbox.jl/issues/630
[#633]: https://github.com/qutip/QuantumToolbox.jl/issues/633
[#636]: https://github.com/qutip/QuantumToolbox.jl/issues/636
[#638]: https://github.com/qutip/QuantumToolbox.jl/issues/638
[#641]: https://github.com/qutip/QuantumToolbox.jl/issues/641
[#645]: https://github.com/qutip/QuantumToolbox.jl/issues/645
[#649]: https://github.com/qutip/QuantumToolbox.jl/issues/649
[#650]: https://github.com/qutip/QuantumToolbox.jl/issues/650
[#653]: https://github.com/qutip/QuantumToolbox.jl/issues/653
[#656]: https://github.com/qutip/QuantumToolbox.jl/issues/656
[#657]: https://github.com/qutip/QuantumToolbox.jl/issues/657
[#659]: https://github.com/qutip/QuantumToolbox.jl/issues/659
[#663]: https://github.com/qutip/QuantumToolbox.jl/issues/663
[#667]: https://github.com/qutip/QuantumToolbox.jl/issues/667
[#669]: https://github.com/qutip/QuantumToolbox.jl/issues/669
[#670]: https://github.com/qutip/QuantumToolbox.jl/issues/670
[#679]: https://github.com/qutip/QuantumToolbox.jl/issues/679
[#680]: https://github.com/qutip/QuantumToolbox.jl/issues/680
[#681]: https://github.com/qutip/QuantumToolbox.jl/issues/681
[#682]: https://github.com/qutip/QuantumToolbox.jl/issues/682
[#683]: https://github.com/qutip/QuantumToolbox.jl/issues/683
[#686]: https://github.com/qutip/QuantumToolbox.jl/issues/686
[#687]: https://github.com/qutip/QuantumToolbox.jl/issues/687
[#688]: https://github.com/qutip/QuantumToolbox.jl/issues/688
[#689]: https://github.com/qutip/QuantumToolbox.jl/issues/689
[#690]: https://github.com/qutip/QuantumToolbox.jl/issues/690
[#692]: https://github.com/qutip/QuantumToolbox.jl/issues/692
[#697]: https://github.com/qutip/QuantumToolbox.jl/issues/697
[#698]: https://github.com/qutip/QuantumToolbox.jl/issues/698
[#707]: https://github.com/qutip/QuantumToolbox.jl/issues/707
[#708]: https://github.com/qutip/QuantumToolbox.jl/issues/708
[#716]: https://github.com/qutip/QuantumToolbox.jl/issues/716
[#717]: https://github.com/qutip/QuantumToolbox.jl/issues/717
[#718]: https://github.com/qutip/QuantumToolbox.jl/issues/718
[#722]: https://github.com/qutip/QuantumToolbox.jl/issues/722
[#723]: https://github.com/qutip/QuantumToolbox.jl/issues/723
[#724]: https://github.com/qutip/QuantumToolbox.jl/issues/724
[#725]: https://github.com/qutip/QuantumToolbox.jl/issues/725
[#727]: https://github.com/qutip/QuantumToolbox.jl/issues/727
[#728]: https://github.com/qutip/QuantumToolbox.jl/issues/728
[#729]: https://github.com/qutip/QuantumToolbox.jl/issues/729
[#733]: https://github.com/qutip/QuantumToolbox.jl/issues/733
[#736]: https://github.com/qutip/QuantumToolbox.jl/issues/736
[#739]: https://github.com/qutip/QuantumToolbox.jl/issues/739
[#745]: https://github.com/qutip/QuantumToolbox.jl/issues/745
[#747]: https://github.com/qutip/QuantumToolbox.jl/issues/747
[#748]: https://github.com/qutip/QuantumToolbox.jl/issues/748
[#751]: https://github.com/qutip/QuantumToolbox.jl/issues/751
[#752]: https://github.com/qutip/QuantumToolbox.jl/issues/752
[#753]: https://github.com/qutip/QuantumToolbox.jl/issues/753
[#766]: https://github.com/qutip/QuantumToolbox.jl/issues/766
[#767]: https://github.com/qutip/QuantumToolbox.jl/issues/767
[#769]: https://github.com/qutip/QuantumToolbox.jl/issues/769
[#771]: https://github.com/qutip/QuantumToolbox.jl/issues/771
[#772]: https://github.com/qutip/QuantumToolbox.jl/issues/772
[#775]: https://github.com/qutip/QuantumToolbox.jl/issues/775
[#776]: https://github.com/qutip/QuantumToolbox.jl/issues/776
[#778]: https://github.com/qutip/QuantumToolbox.jl/issues/778
[#790]: https://github.com/qutip/QuantumToolbox.jl/issues/790
[#791]: https://github.com/qutip/QuantumToolbox.jl/issues/791
[#792]: https://github.com/qutip/QuantumToolbox.jl/issues/792
[#795]: https://github.com/qutip/QuantumToolbox.jl/issues/795
[#797]: https://github.com/qutip/QuantumToolbox.jl/issues/797
[#801]: https://github.com/qutip/QuantumToolbox.jl/issues/801
[#803]: https://github.com/qutip/QuantumToolbox.jl/issues/803
[#805]: https://github.com/qutip/QuantumToolbox.jl/issues/805
[#807]: https://github.com/qutip/QuantumToolbox.jl/issues/807
[#808]: https://github.com/qutip/QuantumToolbox.jl/issues/808
[#815]: https://github.com/qutip/QuantumToolbox.jl/issues/815
[#816]: https://github.com/qutip/QuantumToolbox.jl/issues/816
[#817]: https://github.com/qutip/QuantumToolbox.jl/issues/817
[#819]: https://github.com/qutip/QuantumToolbox.jl/issues/819
[#821]: https://github.com/qutip/QuantumToolbox.jl/issues/821
[#825]: https://github.com/qutip/QuantumToolbox.jl/issues/825
