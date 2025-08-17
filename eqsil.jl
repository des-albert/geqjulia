"""
        eqsil!(q)

        Updates the equilibrium solution array `q` using boundary conditions and matrix operations.
        Applies zero boundary conditions, transforms the solution, and updates `q` using the boundary matrix.
        Relies on global variables for grid and matrix parameters.

        Globals required:
            - Nm1, Mr, MN, Mm1, llp, ip, jp, aux, flux!

        Returns:
            - nothing (modifies `q` in-place)
"""
function eqsil!(q)

    # Make a copy of q for transformation
    qq = deepcopy(q)

    # Zero out boundary values (bottom/top and left/right)
    npn = Nm1 * Mr
    for i in 1:Mr
        qq[i] = 0.
        qq[i+npn] = 0.
    end
    for k in 1:Mr:MN
        qq[k] = 0.
        qq[k+Mm1] = 0.
    end

    # Transform the solution using flux!
    flux!(qq)

    # Update q using the boundary matrix
    for i in 1:llp
        sum = 0.
        for l = 1:llp
            sum += qq[ip[l]] * aux[l, i]
        end
        q[jp[i]] = q[jp[i]] + sum
    end

    # Final transformation of q
    flux!(q)

    return nothing

end
