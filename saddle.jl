"""
        saddle!()

        Locates a saddle point in the solution array `g` by checking second derivatives and local tests.
        Updates global variables `psicon`, `irsp`, and `izsp` to record the saddle point location and value.
        Relies on global variables for grid and solution arrays.

        Globals required:
            - psicon, irsp, izsp, g, Nm1, Mm1

        Returns:
            - nothing (modifies global variables in-place)
"""
function saddle!()

    global psicon, irsp, izsp

    # Helper function for saddle test
    f1(a, b, c) = (a - c) * (b - c)

    irsp = 0
    # Loop over grid interior to find saddle point
    for i in 2:Nm1
        for k in 2:Mm1
            hk = g[k, i]
            # Only update if saddle not found or new candidate is lower
            if (!(irsp != 0 && psicon >= hk))
                # Compute second derivatives and mixed derivative
                zfrr = g[k+1, i] - 2. * hk + g[k-1, i]
                zfzz = g[k, i+1] - 2. * hk + g[k, i-1]
                zfrz = g[k+1, i+1] + g[k-1, i-1] - g[k+1, i-1] - g[k-1, i+1]
                # Saddle point test using Hessian determinant
                if ((16. * zfrr * zfzz - zfrz^2) < 0.)
                    sg = false
                    gg = false
                    ko = 1
                    io = -2
                    # Test local neighborhood for saddle characteristics
                    for l in 1:4
                        if (l < 4)
                            io += 1
                        end
                        if (l == 4)
                            ko = 0
                        end
                        if (f1(g[k+ko, i+io], g[k-ko, i-io], hk) > 0.)
                            if (g[k+ko, i+io] > hk)
                                sg = true
                            else
                                gg = true
                            end
                            if (sg && gg)
                                # Found saddle point
                                irsp = k
                                izsp = i
                                psicon = hk
                                break
                            end
                        end
                    end
                end
            end
        end
    end
    return nothing
end