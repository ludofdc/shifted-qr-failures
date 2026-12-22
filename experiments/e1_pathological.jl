using ShiftedQR, Random, LinearAlgebra, Plots

mkpath("figures")    # create the output folders
mkpath("results")

rng = Xoshiro(1)    # fixed seed for reproducibility
C = random_hessenberg(rng, 6) + im * random_hessenberg(rng, 6)  # random 6x6 matrix

matrices = [("swap", swap_matrix()),
            ("P3", cyclic_permutation(3)),
            ("P4", cyclic_permutation(4)),
            ("P6", cyclic_permutation(6)),
            ("random", C)]

# to chromatically order the subdiagonals entries
blues = ["#9ec5f4", "#6da7ec", "#3987e5", "#1c5cab", "#0d366b"]

io = open("results/table1_e1.txt", "w")    # table file, "w" = write
println(io, "# E1: iterations to convergence (no = not converged in 1000 steps)")
println(io, rpad("# matrix", 12), rpad("strategy", 26), "iterations")

for (name, H) in matrices
    for strategy in [:none, :rayleigh, :wilkinson, :wilkinson_exceptional]
        r = qr_algorithm(H, strategy)

        # table row: iterations to convergence, or "no"
        if r.converged
            n = r.iterations
        else
            n = "no"
        end
        println(name, " ", strategy, " ", n)
        println(io, rpad(name, 12), rpad(string(strategy), 26), n)    # in the output file

        # convergence plot: one curve per subdiagonal entry
        p = plot(yscale = :log10, xlims = (0, 25), ylims = (1e-20, 1e2),
                 xlabel = "QR step", ylabel = "|h(i+1,i)|",
                 legend = :bottomleft, size = (400, 300),
                 tickfontsize = 14, guidefontsize = 16, legendfontsize = 11)
                 
        for i in 1:size(H, 1)-1
            y = [row[i] for row in r.subdiag_history]
            y[y .== 0] .= NaN    # log scale cannot show 0
            plot!(p, y, marker = :circle, markersize = 3, markerstrokewidth = 0,
                  color = blues[end - size(H, 1) + 1 + i], label = "|h$(i+1),$(i)|")
        end
        fig = name in ("P3", "random") ? "fig1" : "fig3"
        savefig(p, "figures/$(fig)_$(name)_$(strategy).pdf")
    end
end

close(io)


# Rate check: random matrix without shift
# Each subdiagonal entry should decay like |λ(j+1)/λ(j)|^k.
# Fit log10|h(j+1,j)| = a + b*k over steps 100-200: the measured ratio per step is 10^b.
r = qr_algorithm(C, :none)
λ = sort(abs.(eigvals(C)), rev = true)    # eigenvalue moduli, largest first
steps = 100:200

io = open("results/table1b_rates.txt", "w")
println(io, "# E1 rate check: random matrix, no shift, fit over steps 100-200")
println(io, rpad("# entry", 10), rpad("predicted", 12), "measured")
for j in 1:5
    y = [row[j] for row in r.subdiag_history[steps]]
    if all(y .> 0)    # skip entries already deflated (set to 0)
        b = [ones(length(steps)) collect(steps)] \ log10.(y)
        println(io, rpad("h$(j+1),$j", 10), rpad(round(λ[j+1]/λ[j], digits=4), 12), round(10^b[2], digits=4))
    end
end
close(io)