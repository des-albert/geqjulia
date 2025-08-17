function axslen(i1::Int64, i2::Int64)
    ccall((:axslen, "libdislin_d.so"), Nothing, (Int32, Int32), i1, i2)
end
function color(s::String)
    ccall((:color, "libdislin_d.so"), Nothing, (Ptr{UInt8},), s)
end
function complx()
    ccall((:complx, "libdislin_d.so"), Nothing, ())
end
function contur(xray::Vector{Float64}, n::Int64, yray::Vector{Float64},
    m::Int64, zmat::Array{Float64,2}, zlev::Float64)
    ccall((:contur, "libdislin_d.so"), Nothing, (Ptr{Float64}, Int32, Ptr{Float64},
            Int32, Ptr{Float64}, Float64), xray, n, yray, m, zmat, zlev)
end
function curve(xray::Vector{Float64}, yray::Vector{Float64}, n::Int64)
    ccall((:curve, "libdislin_d.so"), Nothing,
        (Ptr{Float64}, Ptr{Float64}, Int32), xray, yray, n)
end
function disini()
    ccall((:disini, "libdislin_d.so"), Nothing, ())
end
function disfin()
    ccall((:disfin, "libdislin_d.so"), Nothing, ())
end
function endgrf()
    ccall((:endgrf, "libdislin_d.so"), Nothing, ())
end
function graf(x1::Float64, x2::Float64, x3::Float64, x4::Float64,
    x5::Float64, x6::Float64, x7::Float64, x8::Float64)
    ccall((:graf, "libdislin_d.so"), Nothing, (Float64, Float64, Float64,
            Float64, Float64, Float64, Float64, Float64),
        x1, x2, x3, x4, x5, x6, x7, x8)
end
function name(s1::String, s2::String)
    ccall((:name, "libdislin_d.so"), Nothing, (Ptr{UInt8}, Ptr{UInt8}), s1, s2)
end
function pagera()
    ccall((:pagera, "libdislin_d.so"), Nothing, ())
end
function pagfll(i::Int64)
    ccall((:pagfll, "libdislin_d.so"), Nothing, (Int32,), i)
end
function polcrv(s::String)
    ccall((:polcrv, "libdislin_d.so"), Nothing, (Ptr{UInt8},), s)
end
function rlrec(x1::Float64, x2::Float64, x3::Float64, x4::Float64)
    ccall((:rlrec, "libdislin_d.so"), Nothing, (Float64, Float64, Float64, Float64),
        x1, x2, x3, x4)
end
function setpag(s::String)
    ccall((:setpag, "libdislin_d.so"), Nothing, (Ptr{UInt8},), s)
end
function titlin(s::String, i::Int64)
    ccall((:titlin, "libdislin_d.so"), Nothing, (Ptr{UInt8}, Int32,), s, i)
end
function title()
    ccall((:title, "libdislin_d.so"), Nothing, ())
end
function xaxgit()
    ccall((:xaxgit, "libdislin_d.so"), Nothing, ())
end

"""
        plotit()

        Generates contour plots and profile curves for plasma equilibrium results using Dislin plotting library.
        Plots the flux surface contours and current/pressure profiles based on global arrays and parameters.
        Relies on global variables for grid, solution, and physical parameters.

        Globals required:
            - psicon, fabs, Mr, Nz, g, R, Z, cjt, pr

        Returns:
            - nothing (produces plots via Dislin)
"""
function plotit()

    global psicon
    global fabs


    # Set up page and initialize Dislin for contour plot
    setpag("ps4l")
    disini()
    complx()
    pagera()
    pagfll(255)
    color("blue")
    axslen(1120, 1600)
    graf(0., 14., 0., 2., -10., 10., -10., 2.)
    xaxgit()
    # Draw reference rectangles for geometry
    color("green")
    rlrec(1.3135, 6.0605, 0.749, 1.979)
    rlrec(1.3135, 4.0325, 0.749, 1.979)
    rlrec(1.3135, 2.0035, 0.749, 1.979)
    rlrec(1.3135, -0.0245, 0.749, 1.979)
    rlrec(1.3135, -2.0535, 0.749, 1.979)
    rlrec(1.3135, -4.0815, 0.749, 1.979)
    rlrec(3.47, 8.045, 0.968, 0.976)
    rlrec(7.9845, 6.8275, 0.649, 0.595)
    rlrec(11.581, 3.8275, 0.708, 1.125)
    rlrec(11.5805, -1.6805, 0.649, 1.125)
    rlrec(7.985, -6.2575, 0.82, 0.945)
    rlrec(3.4705, -7.069, 1.633, 0.976)

    color("blue")
    # Prepare flux surface data for contour plot
    t = zeros(Mr, Nz)
    for i in 1:Mr, j in 1:Nz
        t[i, j] = g[j, i]
    end
    # Plot flux surface contours
    for i in 2:16
        plev = (psicon + (i - 1) * (fabs - psicon) / 15.)
        contur(R, Mr, Z, Nz, t, plev)
    end
    color("red")
    contur(R, Mr, Z, Nz, t, psicon)
    endgrf()
    disfin()

    # Plot current and pressure profiles
    disini()
    complx()
    pagera()
    pagfll(255)
    color("blue")
    polcrv("linear")
    titlin("Current Density & Pressure", 1)
    graf(3., 10., 3., 1., 0., 2., 0., 1.)
    title()
    name("Major Radius (m)", "X")
    color("red")
    curve(R, cjt, Mr)
    color("green")
    curve(R, pr, Mr)
    disfin()

end