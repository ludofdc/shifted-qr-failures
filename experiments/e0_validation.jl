using ShiftedQR, Random, LinearAlgebra

mkpath("results")

io = open("results/table0_validation.txt", "w")
println(io, "# Validation: random real n x n matrix, Hessenberg reduction + Wilkinson shift")
println(io, "# error = max distance from the eigenvalues computed by LinearAlgebra.eigvals")
println(io, rpad("# n", 6), rpad("iterations", 12), "max error")

for n in [5, 10, 20, 50]
    A = randn(Xoshiro(n), n, n)    # random real matrix, seed = n
    r = qr_algorithm(hessenberg_form(A), :wilkinson)

    # for each true eigenvalue, distance to the closest computed one and keep the worst
    err = maximum(minimum(abs.(r.eigenvalues .- λ)) for λ in eigvals(A))

    println(n, " ", r.iterations, " ", err)
    println(io, rpad(n, 6), rpad(r.iterations, 12), err)
end

close(io)