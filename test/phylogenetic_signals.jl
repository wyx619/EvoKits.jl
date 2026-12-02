using Test, EvoKits, DataFrames, LinearAlgebra, Random

@testset "Continuous-trait phylogenetic signals" begin
    mktempdir() do dir
        path = joinpath(dir, "signal.nwk")
        write(path, "((A:1,B:1):2,(C:2,D:2):1);")
        tree = read_tree(path)
        trait = [0.0, 3.0, 5.0, 6.0]
        C = [3.0 2 0 0; 2 3 0 0; 0 0 3 1; 0 0 1 3]

        function dense_profile(C, trait, lambda)
            covariance = cholesky(Symmetric(lambda * C + (1 - lambda) * Diagonal(diag(C))))
            inv_ones = covariance \ ones(length(trait))
            mu = dot(inv_ones, trait) / sum(inv_ones)
            residual = trait .- mu
            rss = dot(residual, covariance \ residual)
            sigma2 = rss / length(trait)
            loglik = -(length(trait) * (log(2pi * sigma2) + 1) + logdet(covariance)) / 2
            return (; mu, rss, sigma2, loglik, root_variance = inv(sum(inv_ones)))
        end

        brownian = dense_profile(C, trait, 1.0)
        expected_k = (sum(abs2, trait .- brownian.mu) / brownian.rss) /
            ((tr(C) - length(trait) * brownian.root_variance) / (length(trait) - 1))
        pic = phylogenetic_contrasts(tree, trait)
        @test pic.ancestral_values[end] ≈ brownian.mu
        @test sum(abs2, pic.contrasts) ≈ brownian.rss
        @test phylogenetic_contrasts(tree, trait; scaled = false, weighted = false).contrasts == [-3.0, -1.0, -4.0]

        k = phylogenetic_signal_k(tree, reverse(trait); tip_labels = reverse(tree.tip_labels),
            permutations = 20, rng = MersenneTwister(5))
        @test k.k ≈ expected_k
        @test k.trait == trait
        @test k.pic_variance_observed ≈ brownian.rss / 2
        @test k.valid_replicates == 20
        @test phylogenetic_signal_k(tree, trait .+ 1e12; permutations = 0).k ≈ k.k

        fit = pagel_lambda(tree, trait)
        @test fit.success && fit.converged
        @test 0 < fit.lambda < 1
        reference = dense_profile(C, trait, fit.lambda)
        @test fit.loglik ≈ reference.loglik
        @test fit.sigma2 ≈ reference.sigma2
        @test fit.lr_stat ≈ 2 * (reference.loglik - dense_profile(C, trait, 0.0).loglik)
        @test fit.aic ≈ 6 - 2 * reference.loglik
        for nearby in (fit.lambda - 1e-4, fit.lambda + 1e-4)
            @test fit.loglik >= dense_profile(C, trait, nearby).loglik
        end
        data = DataFrame(species = reverse(tree.tip_labels), value = reverse(trait .+ 1e12))
        @test pagel_lambda(tree, data, :value; taxon_col = :species).lambda ≈ fit.lambda
        @test !pagel_lambda(tree, ones(length(trait))).success

        write(path, "((A:0.01,B:0.01):3,(C:0.01,D:0.01):3);")
        short_tips = read_tree(path)
        Cshort = [3.01 3.0 0 0; 3.0 3.01 0 0; 0 0 3.01 3.0; 0 0 3.0 3.01]
        values = [0.0, 0.01, 2.0, 2.01]
        upper = 3.01 / 3.0
        # The two groups contribute 4 to the between-group eigenspace
        # and 0.01^2 to the within-group eigenspace.
        expected_lambda = upper * (4.0 - 0.01^2) / (4.0 + 0.01^2)
        strong = pagel_lambda(short_tips, values)
        @test strong.success && strong.converged
        @test 1.0 < strong.lambda < upper
        @test strong.lambda ≈ expected_lambda atol=5e-8
        @test strong.loglik ≈ dense_profile(Cshort, values, expected_lambda).loglik atol=1e-8
        @test 0.0 < strong.ci_lower < strong.lambda < strong.ci_upper < upper
        for bound in (strong.ci_lower, strong.ci_upper)
            @test dense_profile(Cshort, values, bound).loglik ≈ strong.loglik - 1.92 atol=1e-5
        end

        values = [0.0, 4.0, 0.0, 4.0]
        weak = pagel_lambda(short_tips, values)
        @test weak.success && weak.lambda == 0.0 && weak.p_value == 1.0
        @test 0.0 < weak.ci_upper < upper
        @test dense_profile(Cshort, values, weak.ci_upper).loglik ≈ weak.loglik - 1.92 atol=1e-7

        write(path, "(A:1,B:1);")
        flat = pagel_lambda(read_tree(path), [0.0, 1.0])
        @test flat.success && flat.lambda == 0.0 && flat.p_value == 1.0
        @test (flat.ci_lower, flat.ci_upper) == (0.0, Inf)
    end
end
