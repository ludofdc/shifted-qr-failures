"""
    givens_rotation(a, b) -> (c, s)

Coefficients of the Givens rotation G = [c s; -conj(s) c] such that
G * [a, b] = [r, 0]. `c` is real, `s` complex, and G is unitary.
"""
function givens_rotation(a, b)
    ρ = hypot(abs(a), abs(b))
    if ρ == 0                        # a = b = 0: nothing to rotate
        return 1.0, complex(0.0)
    elseif a == 0                    # swap the two entries
        return 0.0, complex(1.0)
    end
    c = abs(a) / ρ
    s = (a / abs(a)) * conj(b) / ρ   # a/|a| = complex "sign" of a
    return c, s
end