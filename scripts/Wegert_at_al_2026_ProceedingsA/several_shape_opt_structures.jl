using SemiAnalyticWECs
using Gridap, Gridap.TensorValues
using DelimitedFiles
using Gmsh, GridapGmsh
include("./util.jl")

dirs = ["results/shape_opt_PZT_n=6_T=5.0/", "results/shape_opt_PZT_n=6_T=4.5/", "results/shape_opt_PZT_n=6_T=4.0/"]
diroutput = "results/shape_opt_PZT_T=4,4.5,5_combine/"
mkpath(diroutput)
N = 200
_num_modes = 200 # Increased because we have three structures
n = 6
χ = 0

# BCs and parameters
bc_case = :clamped
dirichlet_tags = ["boundary2"]

centers = [(0.0,0.0),(0.0,4.0),(0.0,8.0)]
αns = map(dirs) do dir
    convert(Vector{Float64},readdlm("$dir/opt_obj_and_params.txt",',')[5:end])
end
βns = empty.(zero(αns))

# Properties
D,Ib,η11,η12,η22,G,C = plate_properties(:PZT)

# Meshes and solver
model, bbox, lc = generate_multiple_bodies(αns, βns, centers; N)
Γ_vox, δx = generate_voxelised_trian(model,bbox,lc/2)
writevtk(model, "$diroutput/model")
writevtk(Γ_vox, "$diroutput/Γ_vox")
mode_cache = SemiAnalyticWECs.precompute_eigenmode_cache(bc_case,D(5),Ib,model,Γ_vox;dirichlet_tags);
solve_cache = SemiAnalyticWECs.precompute_cache(get_background_model(Γ_vox),δx);
function compute_Pf(ω)
  modes = eigenmodes_2d(bc_case,D(ω),Ib,_num_modes,model,Γ_vox, mode_cache;dirichlet_tags);
  data = SemiAnalyticWECs.solve_submerged_plate_3d(ω, A, χ, H, h, Ib, 1.0, η11, η12, η22, G, C, Γ_vox, δx, modes, solve_cache; g, ρ_w)
  W,f,scs,ecs,P_ff,P_nf,sigma = data
  return W,P_nf
end

# Spectrum
using ProgressMeter
Ts = collect(range(1,10,400));
ωs = 2π ./ Ts
data = progress_map(ω -> compute_Pf(ω), ωs)
Ws = getindex.(data, 1)
Pfs = real(getindex.(data, 2))
writedlm("$diroutput/Pf_vs_T__N=$(N)_Modes=$(_num_modes).txt", [Ts Pfs],',')
writedlm("$diroutput/W__$(N)_Modes=$(_num_modes).txt", Ws,',')

# Displacements at periods T=4, 4.5, 5
Ts = [4.0, 4.5, 5.0]
for T in Ts
  ω = 2π/T
  modes = eigenmodes_2d(bc_case,D(ω),Ib,num_modes,model,Γ_vox, mode_cache;dirichlet_tags);
  data = SemiAnalyticWECs.solve_submerged_plate_3d(ω, A, χ, H, h, Ib, 1.0, η11, η12, η22, G, C, Γ_vox, δx, modes, solve_cache; g, ρ_w)
  W,f,scs,ecs,P_ff,P_nf,sigma = data

  IWh = SemiAnalyticWECs.interpolate_from_Γ_vox_to_Γ(W,Γ_vox,Triangulation(model);α=0.0)
  writevtk(Triangulation(model),"$diroutput/W_T=$T", cellfields=["re(W)"=>real(IWh),"imag(W)"=>imag(IWh)])
end