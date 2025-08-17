"""
        topol!(lcod)

        Adjusts the topology of the plasma region in the solution array `g` by zeroing out regions based on boundaries and grid limits.
        Handles cases where plasma runs out of the grid and updates the global solution accordingly.
        Relies on global variables for grid and solution arrays.

        Globals required:
            - psicon, g, Mr, Nz, naxis, jaxis

        Returns:
            - nothing (modifies `g` in-place, prints status messages)
"""
function topol!(lcod)

    ndi = [1, -1]

    # Determine symmetry and initialize variables
    lsym = 1
    nmx = zeros(2)
    if (naxis != 1)
        lsym = 2
    end
    lcod = 0
    js = 0
    global psicon

    # Subtract psicon and zero out negative regions
    for j in 1:Mr
        for n in 1:Nz
            g[j, n] -= psicon
            if (g[j, n] <= 0.)
                g[j, n] = 0.
            end
        end
    end

    n = naxis
    jma = jaxis
    if (g[jma, n] == 0.)
        lcod = 5
        println(" Plasma disappeared of region, probably squeezed of f at center ")
    else
        for l in 1:lsym
            jma = jaxis
            n = naxis
            # Find plasma boundary in j-direction
            found_outer = false
            for j in jma:Mr
                if (g[j, n] == 0.)
                    js = j
                    found_outer = true
                    break
                end
            end
            if !found_outer
                println(" Plasma runs out of grid on outside at axis")
                lcod = 1
                println(" Case abondoned")
                return nothing
            end
            jmax = js - 1
            jnu = Mr - jmax + 1
            found_inner = false
            for ji in jnu:Mr
                j = Mr - ji + 1
                if (g[j, n] == 0.)
                    js = j
                    found_inner = true
                    break
                end
            end
            if !found_inner
                println(" Plasma runs out of grid on inside at axis")
                lcod = 6
                println(" Case abondoned")
                return nothing
            end
            jmin = js + 1
            while true
                j1 = jmin - 1
                j2 = jmax + 1
                for j in 1:j1
                    g[j, n] = 0.
                end
                for j in j2:Mr
                    g[j, n] = 0.
                end
                if (jmax <= jmin)
                    nmx[l] = n + ndi[l]
                    break
                end
                n += ndi[l]
                if (!(n < Nz && n > 1))
                    println("Plasma runs out on top immersing probably top conductor")
                    lcod = 2
                    println(" Case abondoned")
                    return nothing
                end
                if (g[jmax, n] == 0.)
                    jnu = Mr - jmax + 1
                    found_inner2 = false
                    for ji in jnu:Mr
                        j = Mr - ji + 1
                        if (g[j, n] != 0.)
                            js = j
                            found_inner2 = true
                            break
                        end
                    end
                    if !found_inner2
                        n -= ndi[l]
                        nmx[l] = n + ndi[l]
                        break
                    end
                    jmax = js
                else
                    jma = jmax
                    found_outer2 = false
                    for j in jma:Mr
                        if (g[j, n] == 0.)
                            js = j
                            found_outer2 = true
                            break
                        end
                    end
                    if !found_outer2
                        println("'Plasma runs out of grid on outside for n = '", n)
                        lcod = 3
                        println(" Case abondoned")
                        return nothing
                    end
                    jmax = js - 1
                end
                jmi = jmin
                if (g[jmin, n] == 0.)
                    found_inner3 = false
                    for j in jmi:Mr
                        if (g[j, n] != 0.)
                            js = j
                            found_inner3 = true
                            break
                        end
                    end
                    if !found_inner3
                        n -= 1
                        nmx[l] = n + ndi[l]
                        break
                    end
                    jmin = js
                else
                    jnu = Mr - jmin + 1
                    found_outer3 = false
                    for ji in jnu:Mr
                        j = Mr - ji + 1
                        if (g[j, n] == 0.)
                            js = j
                            found_outer3 = true
                            break
                        end
                    end
                    if !found_outer3
                        println("'Plasma runs out of grid on inside for n = '", n)
                        lcod = 4
                        println(" Case abondoned")
                        return nothing
                    end
                    jmin = js + 1
                end
            end
        end

        # Zero out regions outside plasma boundaries
        for n in 1:Nz
            if ((nmx[1] - n) * (nmx[2] - n) >= 0.)
                for j = 1:Mr
                    g[j, n] = 0.
                end
            end
        end
        return nothing
    end
end