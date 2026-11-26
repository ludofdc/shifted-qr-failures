"""
    qr_step!(T)

One unshifted QR step on the upper Hessenberg matrix T, in place:
T = QR is computed with m-1 Givens rotations (step 1), then T is
overwritten with RQ (step 2). T stays upper Hessenberg and keeps the
same eigenvalues. T must be complex (ComplexF64), since the rotations
are complex.
"""

function qr_step!(T)
        m = size(T, 1)
        # vectors of length m-1 to store the pairs (c_i,s_i)
        c = zeros(m-1)
        s = zeros(ComplexF64, m-1)
        # Step 1: QR factorization via Givens
        for k in 1:m-1
                # compute entry of the givens rotation
                c[k], s[k] = givens_rotation(T[k,k], T[k+1,k])

                # overwrite k-th and k+1-th rows, column by column
                for j in k:m 
                        a = T[k,j]              # to keep the old values
                        b = T[k+1, j]
                        T[k,j]   = c[k]*a + s[k]*b
                        T[k+1,j] = -conj(s[k])*a + c[k]*b
                end
        end

        # Step 2: overwriting T <-- R*Q
        for k in 1:m-1
                for i in 1:k+1
                        a = T[i,k]
                        b = T[i, k+1]
                        T[i,k]   = c[k]*a + conj(s[k])*b
                        T[i,k+1] = -s[k]*a + c[k]*b
                end
        end
end