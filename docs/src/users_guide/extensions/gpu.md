# [Extension for JuliaGPU ecosystem](@id doc:GPU)

## Introduction

`QuantumToolbox.jl` supports GPU computation by converting the `data` of quantum objects from standard CPU arrays (dense or sparse) to GPU arrays. This conversion is based on [`Adapt.jl`](https://github.com/JuliaGPU/Adapt.jl), which is the standard way to move data between the CPU and the GPU in the Julia ecosystem, and it works the same way regardless of which GPU backend you load. The function `adapt` is not exported by `QuantumToolbox`, so `Adapt.jl` must be installed and imported to use it:

```julia
using Adapt
```

Since `Adapt.jl` works recursively, `adapt` (and a backend's own convenience function, e.g. `cu`, `roc`, or `mtl`) can also be applied to a `Tuple` or `NamedTuple` containing quantum objects, e.g., `cu((H, ψ0))`. A `Vector` of quantum objects can be converted with broadcasting instead, e.g., `cu.(c_ops)`.

The extensions below are triggered automatically once the corresponding GPU package is loaded together with `QuantumToolbox`, and no extra setup is needed on the `QuantumToolbox` side. Currently supported backends are:

| Backend | Package | GPU sparse array | 64-bit precision |
|:-------:|:-------:|:----------------- |:------------------:|
| NVIDIA CUDA | [`CUDA.jl`](https://github.com/juliagpu/cuda.jl) | ✔ (`cuSPARSE`) | ✔ |
| AMD ROCm | [`AMDGPU.jl`](https://github.com/JuliaGPU/AMDGPU.jl) | ✔ (`rocSPARSE`) | ✔ |
| Intel oneAPI | [`oneAPI.jl`](https://github.com/JuliaGPU/oneAPI.jl) | ⚠ (`oneMKL`) | ⚠ |
| Apple Metal | [`Metal.jl`](https://github.com/JuliaGPU/Metal.jl) | ✘ | ✘ |

Any other GPU array type that implements `Adapt.jl` correctly should work for dense arrays as well, even without a dedicated `QuantumToolbox` extension.

## CUDA.jl

This is an extension to support GPU computation on NVIDIA GPUs with [`CUDA.jl`](https://github.com/JuliaGPU/CUDA.jl), by converting the `data` of the quantum objects from standard dense and sparse CPU arrays to GPU arrays.

This extension will be automatically triggered if `QuantumToolboxCore.jl`, `CUDACore`, and `cuSPARSE` are all loaded:

```julia
using QuantumToolbox
using CUDACore, cuSPARSE
```

User can also trigger the extension by importing the entire `CUDA` package, since it internally loads both libraries (`CUDACore` and `cuSPARSE`):

```julia
using QuantumToolbox
using CUDA, CUDA.cuSPARSE
CUDA.allowscalar(false) # Avoid unexpected scalar indexing
```

The available functions are listed as follows (where input `A` is a [`QuantumObject`](@ref) or a [`QuantumObjectEvolution`](@ref)):

- `cu(A)`: convert dense arrays to `CuArray`, and sparse arrays to `CuSparseVector` or `CuSparseMatrixCSC`, while keeping the element type. It also supports the keyword arguments of `CUDA.cu`, such as `unified = true`.
- `adapt(CuArray, A)`: same as `cu(A)`.
- `adapt(CuArray{T}, A)`: same as `cu(A)`, but also convert the element type to `T`.
- `adapt(Array, A)`: convert back to CPU arrays.

Furthermore, the following constructors can be used to convert [`QuantumObject`](@ref) to a specific GPU array type (with element type `T`, if specified):

- `CuArray(A)` and `CuArray{T}(A)`
- `CuSparseVector(A)` and `CuSparseVector{T}(A)`
- `CuSparseMatrixCSC(A)` and `CuSparseMatrixCSC{T}(A)`
- `CuSparseMatrixCSR(A)` and `CuSparseMatrixCSR{T}(A)`

!!! note "`cu` keeps the element type of quantum objects"
    For standard arrays, `CUDA.cu` converts `Float64` to `Float32` (and `ComplexF64` to `ComplexF32`). For quantum objects, `cu` keeps the element type instead, so that it only moves the data to the GPU. See [Choosing the precision](@ref doc-CUDA:Choosing-the-precision) to run the calculations with `32`-bit precision.

Here are some examples:

### Converting dense arrays

```julia
V = fock(2, 0) # CPU dense vector
```

```
Quantum Object:   type=Ket()   dims=([2], [1])   size=(2,)
2-element Vector{ComplexF64}:
 1.0 + 0.0im
 0.0 + 0.0im
```

```julia
adapt(CuArray, V)
```

```
Quantum Object:   type=Ket()   dims=([2], [1])   size=(2,)
2-element CuArray{ComplexF64, 1, CUDACore.DeviceMemory}:
 1.0 + 0.0im
 0.0 + 0.0im
```

```julia
adapt(CuArray{ComplexF32}, V)
```

```
Quantum Object:   type=Ket()   dims=([2], [1])   size=(2,)
2-element CuArray{ComplexF32, 1, CUDACore.DeviceMemory}:
 1.0f0 + 0.0f0im
 0.0f0 + 0.0f0im
```

```julia
M = Qobj([1 2; 3 4]) # CPU dense matrix
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=false
2×2 Matrix{Int64}:
 1  2
 3  4
```

```julia
cu(M)
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=false
2×2 CuArray{Int64, 2, CUDACore.DeviceMemory}:
 1  2
 3  4
```

```julia
adapt(CuArray{Int32}, M)
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=false
2×2 CuArray{Int32, 2, CUDACore.DeviceMemory}:
 1  2
 3  4
```

### Converting sparse arrays

```julia
V = fock(2, 0; sparse=true) # CPU sparse vector
```

```
Quantum Object:   type=Ket()   dims=([2], [1])   size=(2,)
2-element SparseVector{ComplexF64, Int64} with 1 stored entry:
  [1]  =  1.0+0.0im
```

```julia
cu(V)
```

```
Quantum Object:   type=Ket()   dims=([2], [1])   size=(2,)
2-element CuSparseVector{ComplexF64, Int32} with 1 stored entry:
  [1]  =  1.0+0.0im
```

```julia
M = sigmax() # CPU sparse matrix
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=true
2×2 SparseMatrixCSC{ComplexF64, Int64} with 2 stored entries:
     ⋅      1.0+0.0im
 1.0+0.0im      ⋅    
```

```julia
M_gpu = cu(M)
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=true
2×2 CuSparseMatrixCSC{ComplexF64, Int32} with 2 stored entries:
      ⋅       1.0 + 0.0im
 1.0 + 0.0im       ⋅     
```

```julia
adapt(CuArray{ComplexF32}, M)
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=true
2×2 CuSparseMatrixCSC{ComplexF32, Int32} with 2 stored entries:
        ⋅         1.0f0 + 0.0f0im
 1.0f0 + 0.0f0im         ⋅       
```

```julia
CuSparseMatrixCSR(M)
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=true
2×2 CuSparseMatrixCSR{ComplexF64, Int32} with 2 stored entries:
      ⋅       1.0 + 0.0im
 1.0 + 0.0im       ⋅     
```

```julia
adapt(Array, M_gpu) # back to CPU
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=true
2×2 SparseMatrixCSC{ComplexF64, Int32} with 2 stored entries:
     ⋅      1.0+0.0im
 1.0+0.0im      ⋅    
```

### Converting time-dependent quantum objects

The operators inside a [`QuantumObjectEvolution`](@ref) are converted in the same way, while the time-dependent coefficients are kept:

```julia
H = QobjEvo(sigmax(), (p, t) -> sin(t))
H_gpu = cu(H)
```

```
Quantum Object Evo.:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=true   isconstant=false
ScalarOperator(0.0 + 0.0im) * MatrixOperator(2 × 2)
```

```julia
H_gpu(0.1)
```

```
Quantum Object:   type=Operator()   dims=([2], [2])   size=(2, 2)   ishermitian=true
2×2 CuSparseMatrixCSC{ComplexF64, Int32} with 2 stored entries:
                      ⋅       0.09983341664682815 + 0.0im
 0.09983341664682815 + 0.0im                       ⋅     
```

### [Choosing the precision](@id doc-CUDA:Choosing-the-precision)

Many GPUs are much faster with `32`-bit than with `64`-bit floating point numbers. The simplest way to run the calculations with `32`-bit precision is to create the quantum objects directly with element type `ComplexF32`, by changing `default_eltype` in [`QuantumToolbox.settings`](@ref doc:QuantumToolbox-Settings) at the beginning of the script, and then move them to the GPU with `cu`:

```julia
using QuantumToolbox
using CUDA
CUDA.allowscalar(false) # Avoid unexpected scalar indexing

QuantumToolbox.settings.default_eltype = ComplexF32
```

```julia
N = 20
ω = 1.0f0 # use Float32 numbers to keep the precision
F = 0.1f0
γ = 0.1f0

a = cu(destroy(N)) # CuSparseMatrixCSC{ComplexF32, Int32}
H = ω * a' * a + QobjEvo(F * (a + a'), (p, t) -> cos(ω * t))
ψ0 = cu(fock(N, 0))
c_ops = [sqrt(γ) * a]
e_ops = [a' * a]

tlist = range(0, 10, 100)
sol = mesolve(H, ψ0, tlist, c_ops; e_ops = e_ops)
```

Alternatively, a [`QuantumObject`](@ref) can also be converted to `32`-bit precision with `adapt(CuArray{ComplexF32}, A)`.

!!! warning "Element type of `QuantumObjectEvolution`"
    `adapt(CuArray{ComplexF32}, H)` only converts the arrays of a [`QuantumObjectEvolution`](@ref), but not the time-dependent coefficients, which would lead to mixed precisions. For time-dependent quantum objects, please create them with the desired element type in the first place, as shown above.

## AMDGPU.jl

This extension supports GPU computation on AMD GPUs (ROCm) with [`AMDGPU.jl`](https://github.com/JuliaGPU/AMDGPU.jl), including sparse-array support via its `rocSPARSE` submodule. It is triggered automatically once `AMDGPU` is loaded together with `QuantumToolbox`:

```julia
using QuantumToolbox
using AMDGPU
```

The available functions are listed as follows (where input `A` is a [`QuantumObject`](@ref) or a [`QuantumObjectEvolution`](@ref)):

- `roc(A)`: convert dense arrays to `ROCArray`, and sparse arrays to `ROCSparseVector` or `ROCSparseMatrixCSC`, while keeping the element type.
- `adapt(ROCArray, A)`: same as `roc(A)`.
- `adapt(ROCArray{T}, A)`: same as `roc(A)`, but also convert the element type to `T`.
- `adapt(Array, A)`: convert back to CPU arrays.

Furthermore, the following constructors can be used to convert [`QuantumObject`](@ref) to a specific GPU array type (with element type `T`, if specified):

- `ROCArray(A)` and `ROCArray{T}(A)`
- `ROCSparseVector(A)` and `ROCSparseVector{T}(A)`
- `ROCSparseMatrixCSC(A)` and `ROCSparseMatrixCSC{T}(A)`
- `ROCSparseMatrixCSR(A)` and `ROCSparseMatrixCSR{T}(A)`

```julia
a = roc(destroy(20)) # ROCSparseMatrixCSC{ComplexF64, Int32}
ψ0 = roc(fock(20, 0))
```

Just like `cuSPARSE`, `rocSPARSE` has a full sparse GPU array type and full `64`-bit precision support, so the [Choosing the precision](@ref doc-CUDA:Choosing-the-precision) section for `CUDA` also works here.

## oneAPI.jl

This extension supports GPU computation on Intel GPUs with [`oneAPI.jl`](https://github.com/JuliaGPU/oneAPI.jl). It is triggered automatically once `oneAPI` is loaded together with `QuantumToolbox`:

```julia
using QuantumToolbox
using oneAPI
```

The available functions are listed as follows (where input `A` is a [`QuantumObject`](@ref) or a [`QuantumObjectEvolution`](@ref)):

- `adapt(oneArray, A)`: convert arrays to `oneArray`
- `adapt(oneArray{T}, A)`: convert arrays to `oneArray` and also convert the element type to `T`.
- `adapt(Array, A)`: convert back to CPU arrays.

!!! warning "64-bit precision depends on the device"
    Whether `Float64`/`ComplexF64` is supported depends on the specific GPU; `oneAPI.jl` will check this at runtime.

Furthermore, the following constructors can be used to convert [`QuantumObject`](@ref) to a specific GPU array type (with element type `T`, if specified):

- `oneArray(A)` and `oneArray{T}(A)`
- `oneSparseMatrixCSC(A)` and `oneSparseMatrixCSC{T}(A)`
- `oneSparseMatrixCSR(A)` and `oneSparseMatrixCSR{T}(A)`

!!! warning "Sparse support is Linux-only"
    `oneAPI.jl` only loads its sparse-array support (`oneMKL`) on Linux. On other platforms, converting a sparse `QuantumObject` returns a dense `oneArray`, which uses more memory.

```julia
a = oneArray(destroy(20))
ψ0 = oneArray(fock(20, 0))
```

## Metal.jl

This extension supports GPU computation on Apple Silicon GPU with [`Metal.jl`](https://github.com/JuliaGPU/Metal.jl). It is triggered automatically once `Metal` is loaded together with `QuantumToolbox`:

```julia
using QuantumToolbox
using Metal
```

The available functions are listed as follows (where input `A` is a [`QuantumObject`](@ref) or a [`QuantumObjectEvolution`](@ref)):

- `mtl(A)`: convert dense arrays to `MtlArray`, while keeping the element type.
- `adapt(MtlArray, A)`: same as `mtl(A)`.
- `adapt(MtlArray{T}, A)`: same as `mtl(A)`, but also convert the element type to `T`.
- `adapt(Array, A)`: convert back to CPU arrays.

!!! warning "Metal has no sparse GPU array type and only supports `32`-bit precision"
    There is currently no sparse GPU array type for `Metal.jl`. Converting a sparse `QuantumObject` with `mtl`/`adapt` returns a dense `MtlArray`, which uses more memory. Furthermore, Apple GPUs have no hardware support for `64`-bit precision. It therefore downcasts `Float64`/`ComplexF64` data to `Float32`/`ComplexF32` automatically. Explicitly requesting `adapt(MtlArray{Float64}, A)` (or `{ComplexF64}`) fails instead of silently converting. It is recommended to create the quantum objects directly with `ComplexF32`, as described in [Choosing the precision](@ref doc-CUDA:Choosing-the-precision) for CUDA.

```julia
a = mtl(destroy(ComplexF32, 20))
ψ0 = mtl(fock(ComplexF32, 20, 0))
```
