# Shift strategies for the shifted QR iteration.
# The QR loop always calls compute_shift(H, strategy, k): to add a new
# strategy, add a branch here and nothing else changes.

"""
    compute_shift(H, strategy, k) -> μ

Return the shift μ (a ComplexF64) for one step of the shifted QR iteration.

Arguments:
- `H`: the active (not yet deflated) block, upper Hessenberg, complex, size n×n with n ≥ 2.
- `strategy`: a Symbol choosing the shift strategy (see below).
- `k`: number of iterations since the last deflation (used only by `:wilkinson_exceptional`).

Strategies:
- `:none`: μ = 0 (unshifted QR).
- `:rayleigh`: μ = H[n,n] (Rayleigh quotient shift).
- `:wilkinson`: μ = eigenvalue of the trailing 2×2 block [a b; c d] closest to d = H[n,n],
  computed as (a+d)/2 ± sqrt(((a-d)/2)^2 + bc) (general nonsymmetric formula, complex sqrt).
  Tie-break: if both eigenvalues are equally close to d, the one with "+" is returned
  (e.g. μ = +1 for the swap matrix [0 1; 1 0]).
- `:wilkinson_exceptional`: Wilkinson shift with the exceptional shifts of LAPACK ZLAHQR
  (KEXSH = 10, DAT1 = 3/4). If k is a multiple of 20, μ = H[n,n] + 3/4·|Re H[n,n-1]|;
  else if k is a multiple of 10, μ = H[1,1] + 3/4·|Re H[2,1]|; otherwise the Wilkinson shift.
"""

function compute_shift(H, strategy, k)
    n = size(H, 1)

    if strategy == :none
        μ = complex(0.0)

    elseif strategy == :rayleigh
        μ = H[n,n]

    elseif strategy == :wilkinson
        a = H[n-1,n-1];  b = H[n-1,n]     # trailing 2×2 block [a b; c d]
        c = H[n,n-1];    d = H[n,n]
        m = (a + d) / 2                   # half trace
        r = sqrt(((a - d) / 2)^2 + b*c)   # complex sqrt: H is complex
        λ1 = m + r
        λ2 = m - r
        μ = abs(λ1 - d) <= abs(λ2 - d) ? λ1 : λ2   # closest to d; tie → λ1

    elseif strategy == :wilkinson_exceptional
        # exceptional shifts from LAPACK ZLAHQR (KEXSH = 10, DAT1 = 3/4)
        if k % 20 == 0
            μ = H[n,n] + 0.75*abs(real(H[n,n-1]))
        elseif k % 10 == 0
            μ = H[1,1] + 0.75*abs(real(H[2,1]))
        else
            return compute_shift(H, :wilkinson, k)
        end

    else
        error("unknown shift strategy: $strategy")
    end

    return μ
end