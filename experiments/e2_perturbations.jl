using ShiftedQR, Random, LinearAlgebra, Statistics, Plots

mkpath("figures")
mkpath("results")

epsilons = [exp10(-k) for k in 1:15]

labels = Dict(:rayleigh => "Rayleigh",
              :wilkinson => "Wilkinson",
              :wilkinson_exceptional => "Wilkinson + exceptional")

io = open("results/table2_e2.txt", "w")
println(io, "# E2: QR steps to convergence for P_n + eps*E, 21 random E (seeds 1-21), ||E|| = 1")
println(io, "# NaN = at least one run did not converge in 1000 steps")
println(io, rpad("# n", 6), rpad("strategy", 26), rpad("eps", 12), rpad("median", 10), rpad("min", 8), "max")

io_slopes = open("results/table2b_slopes.txt", "w")
println(io_slopes, "# E2: extra QR steps per decade of eps, linear fit of the medians for eps = 1e-3 ... 1e-15")
println(io_slopes, rpad("# n", 5), rpad("strategy", 24), "steps per decade")

for n in [3, 4, 6]
    # one plot per n
    p = plot(xscale = :log10, xflip = true, ylims = (0, 80),
             xlabel = "perturbation size ε", ylabel = "QR steps to convergence",
             title = "n = $n", legend = :topleft, size = (400, 300),
             tickfontsize = 12, guidefontsize = 14, legendfontsize = 10, titlefontsize = 14)

    for strategy in [:none, :rayleigh, :wilkinson, :wilkinson_exceptional]
        # median, min and max over the 21 seeds, one value per ε
        med = Float64[]    
        mn  = Float64[]
        mx  = Float64[]

        for ε in epsilons
            y = Float64[]
            for seed in 1:21
                rng = Xoshiro(seed)
                E = random_hessenberg(rng, n) + im * random_hessenberg(rng, n)
                E = E / norm(E)                  # perturbation of norm ε
                H = cyclic_permutation(n) + ε*E
                r = qr_algorithm(H, strategy)
                if r.converged
                    push!(y, r.iterations)
                else
                    push!(y, NaN)
                end
            end
            push!(med, median(y))
            push!(mn, minimum(y))
            push!(mx, maximum(y))
            println(n, " ", strategy, " ", ε, " ", median(y))
            println(io, rpad(n, 6), rpad(string(strategy), 26), rpad(ε, 12),
                    rpad(median(y), 10), rpad(minimum(y), 8), maximum(y))
        end
        
        # slope of the median against log10(1/ε): Rayleigh and Wilkinson only
        if strategy == :rayleigh || strategy == :wilkinson
            x = collect(3:15)                  # log10(1/ε)
            b = [ones(13) x] \ med[3:15]
            println(io_slopes, rpad(n, 5), rpad(string(strategy), 24), round(b[2], digits=2))
        end

        # curve with a band from min to max (no shift never converges: not plotted)
        if strategy != :none
            plot!(p, epsilons, med, ribbon = (med .- mn, mx .- med), fillalpha = 0.2,
                  marker = :circle, markersize = 3, markerstrokewidth = 0,
                  label = labels[strategy])
        end
    end

    savefig(p, "figures/e2_P$(n).pdf")
end

close(io)
close(io_slopes)