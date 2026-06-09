using GLMakie
using SparseArrays
using Base.Iterators
using IterativeSolvers
using Preconditioners
using LinearAlgebra

GLMakie.activate!()

const ρ = 1
const Δt = 1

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
    Δt::Float64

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

function displaygrid!(g::Grid2d, f::Figure)
    u_color = vec(transpose(g.us))
    v_color = vec(transpose(g.vs))

    hm = heatmap!(1:g.x, 1:g.y, transpose(g.p), colormap = :grayC)
    Colorbar(f[:, end+1], hm)
    arrows2d!(g.uv, 1:g.x, transpose(g.us), zeros(Float64, g.y, g.x+1), 
                lengthscale = 0.4,
                color = u_color, 
                colormap = :vik)
    arrows2d!(1:g.y, g.vv, zeros(Float64, g.y+1, g.x), transpose(g.vs),
                lengthscale = 0.4,
                color = v_color, 
                colormap = :vik)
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

function velocityeq!(u, p, maxx, maxy, isv, Δt, ρ)
    for (index, _) ∈ pairs(u)
        # i = rows, j = columns
        i, j = Tuple(index)
        check = (isv) ?  checkcell(j, i-1, maxx, maxy-1) : checkcell(j-1, i, maxx-1, maxy)
        check == 0 && continue

        p′ = (isv) ? p[i-1, j] : p[i, j-1]
        Δp = p[i, j] - p′
        u[i, j] -= Δp * Δt / ρ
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
    A = pressurematrix(g)
    p = CholeskyPreconditioner(A, 0)
    x = cg(A, vec(g.d).*(-g.ρ/g.Δt), Pl = p)
    g.p = reshape(x, g.y, g.x)
    velocityeq!(g.us, g.p, g.x, g.y, false, g.Δt, g.ρ)
    velocityeq!(g.vs, g.p, g.x, g.y, true, g.Δt, g.ρ)
    g.d = divergence(g.us, g.vs, g.x, g.y)
end

const X_GRID = 10
const Y_GRID = 10
grid = Grid2d(X_GRID, Y_GRID)

f = Figure(size = (800, 800))
Axis(f[1, 1], backgroundcolor = "black")

project!(grid)
displaygrid!(grid, f)

