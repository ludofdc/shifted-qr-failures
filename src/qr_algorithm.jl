"""
    qr_algorithm(H0, strategy; tol = 10*eps(), maxiter = 1000) -> NamedTuple

Compute the eigenvalues of the upper Hessenberg matrix `H0` with the explicit
shifted QR algorithm: complex QR steps with shifts chosen by `strategy`
(see `compute_shift`), deflating whenever a subdiagonal entry is negligible
(see `find_deflation`). General matrices must first be reduced with
`hessenberg_form`.

If the last subdiagonal entry of the active block is negligible, an eigenvalue
has converged and the block shrinks. If an entry in the middle is negligible,
the iteration continues on the bottom block.

QR steps are applied only to the active block H[lo:n, lo:n]: this is enough for
the eigenvalues, but does not produce the full Schur form.

Returns a NamedTuple with fields:
- `converged`: true if all eigenvalues were found within `maxiter` iterations
- `eigenvalues`: diagonal of the final H (meaningful only if `converged`)
- `iterations`: number of QR steps performed
- `subdiag_history`: |subdiagonal of H| after each iteration
- `shift_history`: shift used at each iteration
"""
function qr_algorithm(H0, strategy; tol=10 * eps(), maxiter=1000)
    H = ComplexF64.(H0)
    n = size(H, 1)
    lo = 1
    iter = 0 
    k = 0
    
    # lists to store subdiag entries and shifts 
    h = Vector{Float64}[]
    shifts = ComplexF64[]  

    # main 
    while n > 1 && iter < maxiter
        iter += 1 
        k += 1

        # compute shift and do H - μI on the active block
        μ = compute_shift(H[lo:n, lo:n], strategy, k)
        for i in lo:n 
            H[i,i] -= μ
        end

        qr_step!(@view(H[lo:n, lo:n]))

        # H + μI
        for i in lo:n 
            H[i,i] += μ
        end

        push!(h, abs.(diag(H, -1)))
        push!(shifts, μ)  

        # if it finds negligible subdiag, sets it = 0,
        # deflate and restart count k for exceptional shifts
        j = find_deflation(@view(H[1:n, 1:n]), tol) 
        if j == n-1
            H[n, n-1] = 0
            n -= 1
            lo = 1
            k = 0
        elseif j !== nothing
            H[j+1, j] = 0
            lo = j + 1
        end

    end

    return (converged = n == 1, eigenvalues = diag(H), iterations = iter,
            subdiag_history = h, shift_history = shifts)
end