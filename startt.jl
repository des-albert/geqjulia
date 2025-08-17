"""
        startt!()

        Initializes the starting current profile in the solution array `g` using a parabolic formula.
        Computes a scaling factor and fills a region of `g` with the initial profile based on global parameters.

        Globals required:
            - totcurr, dr, dz, ndes, naxis, jaxis, g

        Returns:
            - nothing (modifies `g` in-place)
"""
function startt!()

    # Compute scaling factor for initial current profile
    cp = 3. * totcurr / (20. * dr * dz) / abs(ndes - naxis)

    println(" Start current : ", totcurr)

    # Determine range for profile initialization
    nmin = 2 * naxis - ndes
    njmax = ndes

    if njmax <= nmin
        njmax = nmin
        nmin = ndes
    end
    # Fill region of g with parabolic current profile
    for j in nmin:njmax
        for i in 1:5
            g[jaxis-3+i, j] = (cp * (1.0 - ((j - naxis) / (ndes - naxis))^2)) * dz^2
        end
    end
    return nothing
end

