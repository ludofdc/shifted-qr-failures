# This function takes in a matrix T and modifies it 
# in place to Hessenberg form using Householder reduction.

"""
hessenberg_form(A) -> Matrix{Float64}

Reduce the real square matrix A to upper Hessenberg form by Householder
reflections. It works in-place, no memory is allocated.

Returns a new matrix H = Q'*A*Q, with Q orthogonal, so H has the same
eigenvalues as A. The entries of H below the first subdiagonal are set
exactly to zero. A itself is not modified.

At step k, a reflector I - 2vv' is built from the subdiagonal part of
column k and applied from the left (to zero that column below the
subdiagonal) and from the right (to keep the transformation a similarity).

A must be real: complex arithmetic is used only later, in the QR iteration.
"""

function hessenberg_form(A)
    T = copy(A)          # work on a copy: A is left untouched
    m, n = size(T)
    for k in 1:m-2
            nx = norm(@view T[k+1:m, k])    # ‖x‖, x = subdiagonal part of column k
            nx == 0 && continue             # column already zero: nothing to do
            s = T[k+1,k] >= 0 ? 1.0 : -1.0  # choose the sign
            T[k+1,k] += s*nx                # add to the subdiagonal element ±||x||, 
                                            # this is now our "v" not normalized

            nv = norm(@view T[k+1:m, k])    # compute norm of v
            @views T[k+1:m, k] ./= nv       # normalize v

            # Apply I-2vv^T first from the left then from the right, similaraty preserves eigvals
            # left update, T <- P*T (rows k+1:m, columns k+1:m)
            for j in k+1:m                  
                    d = 0.0                      
                    for i in k+1:m
                    d += T[i,k] * T[i,j]       # d = v · (column j)
                    end
                    for i in k+1:m
                    T[i,j] -= 2 * T[i,k] * d   # column j = column j − 2·d·v
                    end
            end

            # right update, T <- T*P (all rows, columns k+1:m)
            for i in 1:m
            d = 0.0
            for j in k+1:m
                    d += T[i,j] * T[j,k]        # d = (row i) · v
            end
            for j in k+1:m
                    T[i,j] -= 2 * d * T[j,k]    # row i -= 2 d v^T
            end
            end

            # final column k = P*x = (-s*nx, 0, ..., 0)
            T[k+1,k] = -s*nx
            for i in k+2:m
            T[i,k] = 0.0
            end
    end
    return T     
end