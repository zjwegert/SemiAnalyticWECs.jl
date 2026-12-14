using SemiAnalyticWECs
using Gridap, Gridap.TensorValues
using DelimitedFiles
using Gmsh, GridapGmsh
using ProgressMeter

include("./util.jl")
opt_dir = "results/shape_opt_PZT_n=6_T=5.0/"
pn = convert(Vector{Float64},readdlm("$opt_dir/opt_obj_and_params.txt",',')[5:end])
N = parse(Int, readdlm("$opt_dir/opt_obj_and_params.txt",',')[3][4:end])
n = parse(Int, readdlm("$opt_dir/opt_obj_and_params.txt",',')[2][4:end])
output_dir = "results/rectangle_PZT_clamped_left_EqAreaToOptim_n=$n/";
mkpath(output_dir)

model_opt, = generate_multiple_bodies((pn,),([],), ([0,0],); N);
vol_opt = sum(get_cell_measure(Triangulation(model_opt)))
χ = 0

# BCs
dirichlet_tags = ["Γ_d_left"]
bc_case = :clamped

# Material properties
D,Ib,η11,η12,η22,G,C = plate_properties(:PZT)

# Mesh and caches
_δx_min = 1/10/2/1.3
_R1 = sqrt(vol_opt)/2 # Match the area of the optimized shape
model, bbox = rectangle_2d(;R1=_R1,h=_δx_min)
Γ_vox, δx = generate_voxelised_trian(model,bbox,_δx_min/2)
mode_cache = SemiAnalyticWECs.precompute_eigenmode_cache(bc_case,D(9),Ib,model,Γ_vox;dirichlet_tags);
solve_cache = SemiAnalyticWECs.precompute_cache(get_background_model(Γ_vox),δx);

function run(ω)
  modes = eigenmodes_2d(bc_case,D(ω),Ib,num_modes,model,Γ_vox;dirichlet_tags);
  data = SemiAnalyticWECs.solve_submerged_plate_3d(ω, A, χ, H, h, Ib, 1.0, η11, η12, η22, G, C, Γ_vox, δx, modes; g, ρ_w)
  W,f,scs,ecs,P_ff,P_nf,sigma = data
  return W,P_nf,P_ff
end

# Multi-frequency
Ts = collect(range(1,10,200));
ωs = 2π./Ts;
Ps = progress_map(ωs) do ω
  _,P_nf,P_ff = run(ω)
  return P_nf,P_ff
end

writedlm("$output_dir/P_nf_P_ff.txt",[Ts real.(first.(Ps)) real.(last.(Ps))],',')

# Single frequency
T = 5;
ω = 2π/T;
W_5,P_nf_5,P_ff_5 = run(ω);

writevtk(Γ_vox,"$output_dir/W_T=$T", cellfields=["re(W)"=>real.(W_5),"imag(W)"=>imag.(W_5)])
IWh = SemiAnalyticWECs.interpolate_from_Γ_vox_to_Γ(W_5,Γ_vox,Triangulation(model);α=0.0)
writevtk(Triangulation(model),"$output_dir/IhW_T=$T",
  cellfields=["re(W)"=>real(IWh),"imag(W)"=>imag(IWh)])