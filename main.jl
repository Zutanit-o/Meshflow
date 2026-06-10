using GLMakie
using SparseArrays
using Base.Iterators
using IterativeSolvers
using Preconditioners
using LinearAlgebra
using Interpolations

GLMakie.activate!()

const ρ = 1
const Δt = 0.04
const resolution = 6

function divergence(u, v, maxx, maxy)
    Δu = view(u, :, 2:maxx+1) .- view(u, :, 1:maxx)
    Δv = view(v, 2:maxy+1, :) .- view(v, 1:maxy, :)
    Δu .+ Δv
end

mutable struct Grid2d
    const x::Integer            # Horizontal grid size
    const y::Integer            # Vertical grid size
    const ρ::Float64            # Fluid density
    const uv::Array{Float64}    # Position of velocity vertical components
    const vv::Array{Float64}    # Position of velocity horizontal components
    us::Array{Float64}          # Horizontal velocity components
    vs::Array{Float64}          # Vertical velocity components
    p::Array{Float64}           # Pressure per cell
    d::Array{Float64}           # Velocity divergence per cell
    Δt::Float64                 # Simulation time step

    function Grid2d(x, y)
        uv = (1:x+1) .- 0.5
        vv = (1:y+1) .- 0.5
        us = rand(Float64, y, x+1) .- 0.5
        vs = rand(Float64, y+1, x) .- 0.5

        @views us[:, [1, x+1]] .= 0;
        @views vs[[1, y+1], :] .= 0;

        p = rand(Float64, y, x)
        d = divergence(us, vs, x, y)
        new(x, y, ρ, uv, vv, us, vs, p, d, Δt)
    end
end

function interpolatev(g::Grid2d, i, j)
    # i is columns and j is rows
    u′ = [zeros(Float64, 1, g.x+1); g.us; zeros(Float64, 1, g.x+1)]
    v′ = [zeros(Float64, g.y+1, 1) g.vs zeros(Float64, g.y+1)]

    x = extrapolate(interpolate(u′, BSpline(Linear())), 0)
    y = extrapolate(interpolate(v′, BSpline(Linear())), 0)

    (x(j+0.5, i), y(j, i+0.5))
end

function interpolategrid(g::Grid2d)
    xrange = LinRange(1, g.x+1, g.x*resolution + 1)
    yrange = LinRange(1, g.y+1, g.y*resolution + 1)
    [interpolatev(g, x, y) for x ∈ xrange, y ∈ yrange]
end

function displaytest!(g::Grid2d, f::Figure)
    g.us = [b for a ∈ 1:g.y, b ∈ 1:g.x+1]
    g.vs = [b for a ∈ 1:g.y+1, b ∈ 1:g.x]
    g.p = [b for a ∈ 1:g.y, b ∈ 1:g.x]

    hm = heatmap!(1:g.x+1, 1:g.y, transpose(g.us), colormap = :grayC)
    # hm = heatmap!(1:g.x, 1:g.y+1, transpose(g.vs), colormap = :grayC)
    # hm = heatmap!(1:g.x, 1:g.y, transpose(g.p), colormap = :grayC)
    Colorbar(f[:, end+1], hm)
    f
end

# For any grid, pressure values are at integer coordinates
# Velocity values, and by extension the start of the grid are placed
# at multiples of 1/2

function displaygrid!(g::Grid2d, f::Figure)
    u_color = vec(transpose(g.us))
    v_color = vec(transpose(g.vs))

    # hm = heatmap!(1:g.x, 1:g.y, transpose(g.p), colormap = :grayC)
    # Colorbar(f[:, end+1], hm)
    arrows2d!(g.uv, 1:g.y, transpose(g.us), zeros(Float64, g.y, g.x+1), 
                lengthscale = 0.9,
                color = u_color, 
                colormap = :magma)
    arrows2d!(1:g.x, g.vv, zeros(Float64, g.y+1, g.x), transpose(g.vs),
                lengthscale = 0.9,
                color = v_color, 
                colormap = :magma)
    f
end

function displayvel!(g::Grid2d, f::Figure)
    xrange = LinRange(1, g.x+1, g.x*resolution + 1)
    yrange = LinRange(1, g.y+1, g.y*resolution + 1)
    vals = [interpolatev(g, x, y) for x ∈ xrange, y ∈ yrange]
    coords = [(x-0.5, y-0.5) for x ∈ xrange, y ∈ yrange]

    color = [sqrt(x^2 + y^2) for (x, y) ∈ vals]
    # Subtracting 0.5 to align with grid
    arrows2d!(coords, vals,
                lengthscale = 0.5,
                color = vec(color),
                colormap = :viridis)
    f
end

function checkcell(x, y, maxx, maxy)
    if x < 1 || x > maxx || y < 1 || y > maxy
        return 0
    else
        return -1
    end
end

vec

function getgridindex(x, y, maxy)
    y + (x - 1) * maxy
end

function pressureq!(x, y, maxx, maxy, m_cols, m_rows, m_vals)
    n = 0
    rows = []; vals = []
    xa = [x+1, x-1, x, x]
    xb = [y, y, y+1, y-1]

    for (i, j) ∈ zip(xa, xb)
        check = checkcell(i, j, maxx, maxy)
        n -= check

        check == 0 && continue
        push!(rows, getgridindex(i, j, maxy))
        push!(vals, check)
    end

    push!(rows, getgridindex(x, y, maxy)); append!(m_rows, rows)
    push!(vals, n); append!(m_vals, vals)
    append!(m_cols, fill(getgridindex(x, y, maxy), n + 1))
end

function velocityeq!(g::Grid2d, isv)
    u = (isv) ? g.vs : g.us
    for (index, _) ∈ pairs(u)
        # i = rows, j = columns
        i, j = Tuple(index)
        check = (isv) ?  checkcell(j, i-1, g.x, g.y-1) : checkcell(j-1, i, g.x-1, g.y)
        check == 0 && continue

        p′ = (isv) ? g.p[i-1, j] : g.p[i, j-1]
        Δp = g.p[i, j] - p′
        if isv
            g.vs[i, j] -= Δp * g.Δt / g.ρ
        else
            g.us[i, j] -= Δp * g.Δt / g.ρ
        end
    end
end

# TODO Exploit the fact that this matrix is simetrical
function pressurematrix(g::Grid2d)
    m_cols::Array{Float64} = []; m_rows::Array{Float64} = []
    m_vals::Array{Float64} = []
    for (i, j) ∈ product(1:g.x, 1:g.y)
        pressureq!(i, j, g.x, g.y, m_cols, m_rows, m_vals)
    end
    sparse(m_rows, m_cols, m_vals)
end

# ? Determinant should be zero!
function project!(g::Grid2d)
    g.d = divergence(g.us, g.vs, g.x, g.y)
    A = pressurematrix(g)
    p = CholeskyPreconditioner(A, 0)
    x = cg(A, vec(g.d).*(-g.ρ/g.Δt), Pl = p)
    g.p = reshape(x, g.y, g.x)
    velocityeq!(g, false)
    velocityeq!(g, true)
end

function advect!(g::Grid2d)
    uv = g.us
    vv = g.vs
    for (index, _) ∈ pairs(uv)
        i, j = Tuple(index)
        newindex = (j, i + 0.5) .- interpolatev(g, j, i + 0.5) .* g.Δt
        x, y = newindex
        u, _ = interpolatev(g, x, y)
        uv[i, j] = u
    end
    for (index, _) ∈ pairs(vv)
        i, j = Tuple(index)
        newindex = (j + 0.5, i) .- interpolatev(g, j + 0.5, i) .* g.Δt
        x, y = newindex
        _, v = interpolatev(g, x, y)
        vv[i, j] = v
    end
    g.us = uv
    g.vs = vv
end

function step!(g::Grid2d)
    project!(g)
    advect!(g)
end

const X_GRID = 10
const Y_GRID = 10
grid = Grid2d(X_GRID, Y_GRID)

f = Figure(size = (800, 800))
ax = Axis(f[1, 1], backgroundcolor = "black")

framerate = 24
seconds = 5
iterator = 1:(seconds * framerate)

# The animation runs backwards???
step!(grid)
record(f, "animation.mp4", iterator; framerate = framerate) do frame
    empty!(ax)
    displaygrid!(grid, f)
    displayvel!(grid, f)
    step!(grid)
end

