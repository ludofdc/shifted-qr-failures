"""
    ShiftedQR

Explicit shifted QR algorithm for nonsymmetric eigenvalue problems, written to
study how the iteration behaves near failure (pathological matrices, shift
strategies, perturbations).

This module contains ONLY the numerical method. It does no plotting, no file
I/O and sets no random seeds: those belong to `experiments/`.
"""
module ShiftedQR

using LinearAlgebra

# Order matters: a file can only use what has been included before it.
include("hessenberg.jl")     # A -> H  (Householder reduction)
include("givens.jl")         # building and applying a single Givens rotation
include("shifts.jl")         # shift strategies (no shift, Rayleigh, Wilkinson, exceptional)
include("qr_step.jl")        # one explicit shifted QR step on H
include("deflation.jl")      # detecting negligible subdiagonal entries
include("qr_algorithm.jl")   # the full iteration: steps + shifts + deflation + history
include("test_matrices.jl")  # pathological and control matrices

export swap_matrix, cyclic_permutation, random_hessenberg
export hessenberg_form
export givens_rotation
export qr_step!
export compute_shift
export find_deflation
export qr_algorithm

end # module