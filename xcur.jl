"""
        xcur!()

        Assembles and solves the linear system for plasma current and equilibrium using global arrays and parameters.
        Builds the matrix system, sets up the right-hand side, and solves using gelg!.
        Computes equilibrium energy and updates global variables.

        Globals required:
            - mpnmax, Mmax, Nmax, cl, bb, icops, llmax, alph, eb, fk, ityp, value, gelg!, psicon

        Returns:
            - nothing (modifies global arrays and variables in-place)
"""
function xcur!()

    # Initialize matrix and right-hand side
    ax = zeros(mpnmax, mpnmax)
    mmaxp1 = Mmax + 1
    mmaxp2 = Mmax + 2
    bv = [-1., 0., 0.]

    # Assemble matrix ax and right-hand side fk
    for i in 1:Mmax
        for j in i:Mmax
            ax[i, j] = cl[i, j]
        end
        ax[i, Mmax+1] = 0.
        for j in 1:Nmax
            ax[i, mmaxp1+j] = bb[j, i]
        end
        if (icops >= 2)
            if (icops > 2)
                ax[i, mpnmax] = 0.
            else
                ax[i, mpnmax] = cl[mmaxp1, i]
            end
        end
    end

    ax[mmaxp1, mmaxp1] = 0.

    # Add boundary and constraint terms
    if (Nmax > 0)
        for j in 1:Nmax
            ax[mmaxp1, mmaxp1+j] = bv[ityp[j]]
        end
    end
    if (icops >= 2)
        if (icops > 2)
            ax[mmaxp1, mpnmax] = 1.
        else
            ax[mmaxp1, mpnmax] = 0.
        end
    end

    # Zero out unused matrix elements
    for i in mmaxp2:mpnmax
        for j in i:mpnmax
            ax[i, j] = 0.
        end
    end

    # Initialize right-hand side
    for i in 1:mmaxp1
        fk[i] = 0.
    end

    # Add contributions from boundary elements
    if (llmax > 0)
        for ll in 1:llmax
            for i in 1:Mmax
                for j in i:Mmax
                    ax[i, j] = ax[i, j] + 2. * alph * eb[ll, i] * eb[ll, j]
                end
                ax[i, mmaxp1] = ax[i, mmaxp1] - 2. * alph * eb[ll, i]
                fk[i] += -2. * alph * eb[ll, i] * eb[ll, mmaxp1]
            end
            ax[mmaxp1, mmaxp1] = ax[mmaxp1, mmaxp1] - 2. * alph
            fk[mmaxp1] += 2. * alph * eb[ll, mmaxp1]
        end
    end

    # Symmetrize matrix
    for i in 1:mpnmax
        for k in i:mpnmax
            ax[k, i] = ax[i, k]
        end
    end

    # Set right-hand side for constraints
    for j in 1:Nmax
        fk[mmaxp1+j] = -bb[j, mmaxp1]
    end
    if (icops >= 2)
        fk[mpnmax] = value
    end

    # Solve the linear system
    gelg!(fk, ax, mpnmax, 1, 1e-7)

    # Update global equilibrium value
    global psicon = fk[mmaxp1]
    energy = 0.

    # Compute equilibrium energy
    for i in 1:Mmax
        ki = i + 1
        if (ki <= Mmax)
            for k in ki:Mmax
                energy += cl[i, k] * fk[i] * fk[k]
            end
        end
    end

    fk[mmaxp2] = energy

    return nothing
end