# Validate model targets and independent gamma parameters; no fits or jobs are run.
using Test
include(joinpath(@__DIR__, "fig23_common.jl"))

@testset "Two-state hidden regulation" begin
    for c in CONFIGS
        config = config_code(c...)
        original = model_spec("2$(config)gior")
        initiate = model_spec("2$(config)hIni")
        both = model_spec("2$(config)hR12Ini")
        @test initiate.transitions == both.transitions == original.transitions
        @test original.target_rates == [1]
        @test initiate.target_rates == [3]
        @test both.target_rates == [1, 3]
        @test hidden_coupling(initiate) == ((1, 2), [(2, 2, 1, 3)], [:activate])
        @test hidden_coupling(both) == ((1, 2), [(2, 2, 1, 1), (2, 2, 1, 3)], [:activate, :activate])
        L = layout(both)
        @test length(L.gamma) == 2
        fitted, ties, _ = fitted_and_ties(both)
        @test all(in(fitted), L.gamma)
        @test all(t -> isempty(intersect(t, L.gamma)), ties)
        @test all(in(refit_indices(both)), L.gamma)
        @test isempty(intersect(frozen_indices(both), L.gamma))
        for sample in ("3Prime", "5Prime"), condition in ("gene", "enhancer")
            mean, cv = trace_priors(both, sample, condition)
            @test mean[L.gamma] == fill(GIOR_GAMMA, 2)
            @test cv[L.gamma] == fill(GIOR_GAMMA_CV, 2)
        end
    end
    @test model_spec("3301hIni").target_rates == [5]
    @test_throws ErrorException model_spec("3301hR12Ini")
    withenv("SG_MODELS" => nothing, "SG_CONFIGS" => nothing, "SG_TOPOLOGIES" => nothing) do
        models = model_list()
        @test length(models) == 108
        @test count(m -> m.G == 2 && m.topology in ("hIni", "hR12Ini"), models) == 18
    end
end
