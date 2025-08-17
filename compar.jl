"""
        compar!()

        Compares the current solution array `g` at the axis index `naxis` to the previous solution `com`.
        Computes the maximum relative error across all grid points and prints it.
        Sets the global flag `idecis` to 1 if the error is below the convergence threshold `error`.
        Updates `com` for the next iteration.

        Globals required:
            - icycle, Mr, g, naxis, com, error, idecis

        Returns:
            - nothing (modifies global arrays and flags in-place)
"""
function compar!()

    # Only compare if at least one iteration has occurred
    if (icycle >= 1)
        rel = 0.
        # Compute maximum relative error across all grid points
        for j in 1:Mr
            tot = abs(g[j, naxis]) / 2. + abs(com[j]) / 2.
            dev = abs(g[j, naxis] - com[j]) / 2.
            ren = dev / tot
            if (ren > rel)
                rel = ren
            end
        end
        @printf(" Relative Error = %12.5e\n", rel)
        # Check for convergence
        if (rel <= error)
            global idecis = 1
            return nothing
        end
    end
    # Update previous solution for next iteration
    for j in 1:Mr
        com[j] = g[j, naxis]
    end
    global idecis = 0
    return nothing
end