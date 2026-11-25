# Test matrices for the shifted QR experiments: pathological cases
# swap matrix, cyclic permutations, and random controls.


"""
swap_matrix() -> Matrix{Float64}

The 2×2 matrix [0 1; 1 0]. Its eigenvalues are ±1 and its Rayleigh shift is 0,
equidistant from both: the unshifted and Rayleigh-shifted QR iterations make no progress on it.
"""
function swap_matrix()
    return [0.0 1.0; 1.0 0.0]
end


"""
cyclic_permutation(n) -> Matrix{Float64}

Return the n×n cyclic permutation matrix P_n: ones on the first subdiagonal and in the top-right corner, zeros elsewhere.
P_n is already upper Hessenberg, and its eigenvalues are the n-th roots of
unity, on the unit circle. Its Rayleigh shift is 0, equidistant from all of them.
"""
function cyclic_permutation(n)
    A = zeros(n, n) 
    for i in 1:n-1
        A[i+1,i] = 1.0
    end
    A[1,n] = 1.0
    return A
end


"""
random_hessenberg(rng, n) -> Matrix{Float64}

Return a random n×n upper Hessenberg matrix: entries drawn from the standard
normal distribution using rng, then set to zero below the first subdiagonal.
Passing rng explicitly makes the result reproducible.
Used as a generic control matrix (E1) and as the perturbation E in P_n + εE (E2).
"""
function random_hessenberg(rng, n)
    A = randn(rng, n, n)
    for j in 1:n
        for i in j+2:n
            A[i,j] = 0
        end
    end
    return A
end