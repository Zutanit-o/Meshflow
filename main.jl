using GLMakie

GLMakie.activate!()

mutable struct Grid2d
    const x::Integer
    const y::Integer
    const uv::Array{Float64}
    const vv::Array{Float64}
    us::Array{Float64}
    vs::Array{Float64}
    p::Array{Float64}
end

Grid2d(x, y) = Grid2d(x, y, (1:x+1).-0.5,
                            (1:y+1).-0.5,
                            rand(Float64, x+1, y).-0.5, 
                            rand(Float64, x, y+1).-0.5,
                            rand(Float64, x, y))

const X_GRID = 10
const Y_GRID = 10
Grid = Grid2d(X_GRID, Y_GRID)

f = Figure(size = (800, 800))
Axis(f[1, 1], backgroundcolor = "black")

u_color = vec(Grid.us)
v_color = vec(Grid.vs)

arrows2d!(Grid.uv, 1:Grid.y, Grid.us, zeros(Float64, X_GRID+1, Y_GRID), lengthscale = 0.5, color = u_color)
arrows2d!(1:Grid.x, Grid.vv, zeros(Float64, X_GRID, Y_GRID+1), Grid.vs, lengthscale = 0.5, color = v_color)

f