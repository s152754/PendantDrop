# test/test_params.jl
# Quick tests for src/params.jl and src/cases.jl.
# Run from the repo root:   julia --project test/test_params.jl

using Test, Distributions, LinearAlgebra, Roots, OrderedCollections

src = joinpath(@__DIR__, "..", "src")
include(joinpath(src, "BI_functions.jl"))   # mostdln, old lprior
include(joinpath(src, "priors.jl"))         # prior6 (for comparison with the old code)
include(joinpath(src, "params.jl"))
include(joinpath(src, "cases.jl"))

# the old parameter vector from main_BI.jl (line 73), in sampler space
θ_old = [log(72.0), log(1.62), 0.0, 0.0, 0.0, -8.3, 0.6, 0.0]

@testset "params.jl and cases.jl" begin

    @testset "parameter table" begin
        params = default_params()
        @test paramnames(params) == vcat(PHYS, REL, MARKER, NEEDLE)
        @test getparam(params, :γ).unit == "mN/m"
        @test getparam(params, :θx).unit == "deg"
        @test getparam(params, :mrx).unit == "rad"
        @test getparam(params, :scale).unit == "mm/px"
        @test getparam(params, :γ).logscale && !getparam(params, :tx).logscale
        @test_throws ErrorException getparam(params, :does_not_exist)
        print_params(params)                       # check by eye
    end

    @testset ":relative reproduces the old setup" begin
        params, free = case_params(:relative)
        @test free == vcat(PHYS, REL)
        # start vector = the old θ (the log is done for you)
        @test start_vector(free, params) ≈ θ_old
        # prior = the old prior from prior6
        @test logprior(θ_old, free, params) ≈ lprior(θ_old, values(prior6))
    end

    @testset "assemble: physical values by name" begin
        params, free = case_params(:relative)
        p = assemble(θ_old, free, params)
        @test p.γ ≈ 72.0
        @test p.Rapex ≈ 1.62
        @test p.tx == -8.3
        @test p.mrx == 0.0 && p.mtz == 0.0         # fixed at init
        @test_throws AssertionError assemble(θ_old[1:3], free, params)   # wrong length
    end

    @testset "log space: correction term" begin
        params = default_params()
        x = 70.0
        lp_log = logprior([log(x)], [:γ], params)                          # sampler in log space
        lp_lin = logprior([x], [:γ], set_logscale(params, :γ => false))    # sampler linear
        @test lp_log - lp_lin ≈ log(x)     # difference is exactly the Jacobian term
        @test lp_lin ≈ logpdf(getparam(params, :γ).prior, x)
    end

    @testset "set_prior and set_logscale" begin
        params = default_params()
        p2 = set_prior(params, :tx => Normal(-8.3, 0.1))
        @test std(getparam(p2, :tx).prior) ≈ 0.1
        @test std(getparam(params, :tx).prior) ≈ 0.5            # original unchanged
        @test getparam(p2, :tx).unit == "mm"                    # unit kept
        # a prior that allows negative values is refused for a log-space parameter
        @test_throws ErrorException set_prior(params, :γ => Normal(72.0, 5.0))
        # ... but allowed after switching that parameter to linear
        p3 = set_prior(set_logscale(params, :γ => false), :γ => Normal(72.0, 5.0))
        @test mean(getparam(p3, :γ).prior) ≈ 72.0
        @test_throws ErrorException set_prior(params, :nope => Normal())
    end

    @testset "camera cases" begin
        @test case_params(:physics_only)[2] == PHYS
        @test_throws ErrorException case_params(:marker)        # no Σ_marker
        @test_throws ErrorException case_params(:both)
        @test_throws ErrorException case_params(:unknown_case)

        σ = [1e-3, 2e-3, 3e-3, 0.1, 0.2, 0.3]                    # made-up test values
        Σ = Matrix(Diagonal(σ .^ 2))
        params, free = case_params(:both; Σ_marker = Σ)
        @test free == vcat(PHYS, REL, MARKER)
        @test std(getparam(params, :mry).prior) ≈ 2e-3
        @test std(getparam(params, :mtz).prior) ≈ 0.3

        params_tf, _ = case_params(:marker; Σ_marker = Σ, rot_first = false)
        @test std(getparam(params_tf, :mrx).prior) ≈ 0.1        # translation block read first
        @test_throws ErrorException case_params(:marker; Σ_marker = zeros(5, 5))
    end

    @testset "conventional cases" begin
        @test_throws ErrorException case_params(:needle)        # no needle input
        needle = (scale = 0.0065, σ_scale = 3e-5,               # made-up test values
                  u0 = 2000.0, σ_u0 = 1.0, v0 = 1500.0, σ_v0 = 1.0)
        params, free = case_params(:needle; needle = needle)
        @test free == PHYS
        params, free = case_params(:needle_scale; needle = needle)
        @test free == vcat(PHYS, NEEDLE)
        @test median(getparam(params, :scale).prior) ≈ 0.0065
        @test getparam(params, :u0).init == 2000.0
        p = assemble(start_vector(free, params), free, params)
        @test p.scale ≈ 0.0065 && p.v0 == 1500.0
        @test_throws ErrorException case_params(:needle; needle = (scale = 0.0065,))   # missing fields
    end

    @testset "chain to physical units" begin
        params, free = case_params(:relative)
        chain = repeat(θ_old, 1, 5)                  # 8 parameters × 5 samples
        phys = chain_to_physical(chain, free, params)
        @test all(phys[1, :] .≈ 72.0)                # γ back in mN/m
        @test all(phys[6, :] .== -8.3)               # tx unchanged
    end
end