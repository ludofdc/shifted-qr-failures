using ShiftedQR, Random

rng = Xoshiro(1)    # fixed seed for reproducibility
C = random_hessenberg(rng, 6) + im * random_hessenberg(rng, 6)  # random 6x6 matrix

matrices = [("swap", swap_matrix()),
           ("P3", cyclic_permutation(3)),
           ("P4", cyclic_permutation(4)),
           ("P6", cyclic_permutation(6)),
           ("random", C)]

for (name, H) in matrices
    for strategy in [:none, :rayleigh, :wilkinson, :wilkinson_exceptional]
        r = qr_algorithm(H, strategy)
        if r.converged 
            n = r.iterations
        else 
            n = "no"
        end
        println(name, " ", strategy, " ", n)
    end
end