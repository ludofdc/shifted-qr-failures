"""
find_deflation(H, tol) -> Union{Int, Nothing}

Scan the subdiagonal of the upper Hessenberg matrix H from the bottom up and
return the largest index i such that H[i+1, i] is negligible, i.e.

    |H[i+1, i]| < tol * (|H[i, i]| + |H[i+1, i+1]|)

Return nothing if no subdiagonal entry is negligible.
The entry is only located, not set to zero: splitting or deflating the matrix 
is done by the caller.
"""

function find_deflation(H, tol)
    n = size(H, 1)
    for i in n-1:-1:1
        # is it finds a negligible element, return its column index
        if abs(H[i+1, i]) < tol * (abs(H[i, i]) + abs(H[i+1, i+1]))
            return i
        end
    end
    # otherwise return nothing
    return nothing
end