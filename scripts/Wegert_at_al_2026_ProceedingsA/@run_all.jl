# BCs and incident angles
include("boundary_conditions.jl")
# include("incident_angle_all_clamped.jl")
include("incident_angle.jl")
# Shape optimisation
ARGS = ["5.0","6"]
include("shape_opt_deriv_PZT.jl")
ARGS = ["4.5","6"]
include("shape_opt_deriv_PZT.jl")
ARGS = ["4.0","6"]
include("shape_opt_deriv_PZT.jl")

ARGS = ["5.0","5"]
include("shape_opt_deriv_PZT.jl")
ARGS = ["5.0","4"]
include("shape_opt_deriv_PZT.jl")

# Comparision to rectangle base case
include("compare_rectangle_to_opt.jl")

# Structures optimised for different periods
include("several_shape_opt_structures.jl")