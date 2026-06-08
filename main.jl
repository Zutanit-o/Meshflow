using GLMakie
using SparseArrays
using Base.Iterators

GLMakie.activate!()

const ρ = 1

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

    function Grid2d(x, y)
        uv = (1:x+1) .- 0.5
        vv = (1:y+1) .- 0.5
        us = rand(Float64, x+1, y) .- 0.5
        vs = rand(Float64, x, y+1) .- 0.5
        p = rand(Float64, (x, y))
        du = view(vs, 1:x-1) .- view(vs, 2:x)
        dv = view(vs, 2:y) .- view(vs, 1:y-1)
        d = du .+ dv
        new(x, y, ρ, uv, vv, us, vs, p, d)
    end
end

function displaygrid!(g::Grid2d, f::Figure)
    u_color = vec(g.us)
    v_color = vec(g.vs)

    heatmap!(1:g.x, 1:g.y, g.p, colormap = :grayC)
    arrows2d!(g.uv, 1:g.y, g.us, zeros(Float64, g.x+1, g.y), 
                lengthscale = 0.5, 
                color = u_color, 
                colormap = :vik)
    arrows2d!(1:g.x, g.vv, zeros(Float64, g.x, g.y+1), g.vs, 
                lengthscale = 0.5, 
                color = v_color, 
                colormap = :vik)
    f
end

function checkcell(x, y, maxx, maxy)::Integer
    if x < 1 || x > maxx || y < 1 || y > maxy
        return 0
    else
        return -1
    end
end

function getgridindex(x, y, maxx)::Integer
    x + (y - 1) * maxx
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
        push!(rows, getgridindex(i, j, maxx))
        push!(vals, check)
    end

    push!(rows, getgridindex(x, y, maxx)); append!(m_rows, rows)
    push!(vals, n); append!(m_vals, vals)
    append!(m_cols, fill(getgridindex(x, y, maxx), n + 1))
end

# TODO Exploit the fact that this matrix is simetrical
function pressurematrix(g::Grid2d)
    m_cols::Array{Integer} = []; m_rows::Array{Integer} = []
    m_vals::Array{Integer} = []
    for (i, j) ∈ product(1:g.x, 1:g.y)
        pressureq!(i, j, g.x, g.y, m_cols, m_rows, m_vals)
    end
    sparse(m_rows, m_cols, m_vals)
end

const X_GRID = 3
const Y_GRID = 3
grid = @time Grid2d(X_GRID, Y_GRID)

f = Figure(size = (800, 800))
Axis(f[1, 1], backgroundcolor = "blue")

pressurematrix(grid)
displaygrid!(grid, f)
