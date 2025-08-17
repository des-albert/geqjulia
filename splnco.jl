"""
        splnco!(pss)

        Applies a smoothing or spline correction to the array `pss` using custom coefficients and grid structure.
        Uses nested loops and coefficient arrays to iteratively update `pss` for both columns and rows.
        Relies on global variables for grid parameters.

        Globals required:
            - Mr, Nm1, Mm1

        Returns:
            - nothing (modifies `pss` in-place)
"""
function splnco!(pss)

    local as = zeros(8)

    # Calculate smoothing coefficients
    a1 = -4.
    for i in 1:4
        as[i] = 1. / a1
        a1 = a1 - 2.
        as[9-i] = 1. / a1
        a1 = a1 * a1
    end

    # Set up control variables for column smoothing
    jh1 = 1
    lend = Mr * Nm1 + 1
    ls = Mr
    jh2 = min(16, Mm1 ÷ 2)
    il = Mm1 - 1

    # Main smoothing loop (columns and then rows)
    k = 1
    jh = jh1
    mode = 2
    while true
        j = 2 * jh
        for l in 1:ls:lend
            init = l + jh * mode
            iend = l + il
            for i in init:j:iend
                pss[i] = pss[i] + (pss[i+jh] + pss[i-jh] - 2. * pss[i]) * as[k]
            end
        end
        k += 1

        if mode == 2
            jh = 2 * jh
            if jh < jh2
                continue
            end
            mode = 1
            if k == 5
                jh = jh ÷ 2
                if jh >= jh1
                    continue
                end
                if jh1 == Mr
                    break
                end
                # Switch to row smoothing
                jh1 = Mr
                lend = Mr
                ls = 1
                jh2 = min(Mr * 16, Mr * (Nm1 ÷ 2))
                il = (Nm1 - 1) * Mr
                k = 1
                jh = jh1
                mode = 2
                continue
            end
            k = 9 - k
            continue
        elseif mode == 1
            jh = jh ÷ 2
            if jh >= jh1
                continue
            end
            if jh1 == Mr
                break
            end
            # Switch to row smoothing
            jh1 = Mr
            lend = Mr
            ls = 1
            jh2 = min(Mr * 16, Mr * (Nm1 ÷ 2))
            il = (Nm1 - 1) * Mr
            k = 1
            jh = jh1
            mode = 2
            continue
        end
    end
    return nothing
end