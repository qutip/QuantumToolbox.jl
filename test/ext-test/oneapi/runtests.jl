using QuantumToolbox
using oneAPI
using ParallelTestRunner

QuantumToolbox.about()
try
    oneAPI.versioninfo()
catch e
    # oneAPI.versioninfo() can throw errors on platforms/setups without a working Level Zero driver
    # don't let this stop the actual test below.
    @warn "oneAPI.versioninfo() failed" exception = (e, catch_backtrace())
end

testsuite = find_tests(dirname(@__FILE__))

include(joinpath(@__DIR__, "..", "..", "utils", "generate_test_worker.jl"))

runtests(QuantumToolbox, ARGS; testsuite, test_worker = generate_test_worker(testsuite))
