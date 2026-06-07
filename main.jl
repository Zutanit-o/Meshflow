using GLMakie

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

function displaygrid2d(g::Grid2d, f::Figure)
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

const X_GRID = 20
const Y_GRID = 20
grid = @time Grid2d(X_GRID, Y_GRID)

f = Figure(size = (800, 800))
Axis(f[1, 1], backgroundcolor = "black")

displaygrid2d(grid, f)