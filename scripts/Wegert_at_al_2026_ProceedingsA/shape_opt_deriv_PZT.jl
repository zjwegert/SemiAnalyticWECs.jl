using SemiAnalyticWECs
using Gridap, Gridap.TensorValues
using DelimitedFiles
using Gmsh, GridapGmsh
include("./util.jl")

Ts = isassigned(ARGS, 1) ? parse(Float64, ARGS[1]) : 5.0
n = isassigned(ARGS, 2) ? parse(Int, ARGS[2]) : 6
ω = 2π/Ts
χ = 0

output_dir = "results/shape_opt_PZT_n=$(n)_T=$Ts/"
mkpath(output_dir)

# BCs
bc_case = :clamped
dirichlet_tags = ["boundary2"]

# Material
D,Ib,η11,η12,η22,G,C = plate_properties(:PZT)

function compute_P(pn)
  model, bbox, lc = generate_multiple_bodies((pn[1:n],),(pn[n+1:end],), ([0,0],); N);
  Γ_vox, δx = generate_voxelised_trian(model,bbox,lc/2)
  modes = eigenmodes_2d(bc_case,D(ω),Ib,num_modes,model,Γ_vox;dirichlet_tags);
  data = SemiAnalyticWECs.solve_submerged_plate_3d(ω, A, χ, H, h, Ib, 1.0, η11, η12, η22, G, C, Γ_vox, δx, modes; g, ρ_w)
  W,f,scs,ecs,P_ff,P_nf,sigma = data
  Γ = Triangulation(model)
  dΓ = Measure(Γ,2)
  Vol_Γ = ∑(∫(1)dΓ)
  return -real(P_nf)/Vol_Γ
end

using Metaheuristics
N = 200
out = optimize(compute_P, [-1ones(n) 0.5ones(n)], ECA(options=Options(verbose=true, iterations=60, seed = 2026)))
pn = out.best_sol.x
writedlm("$output_dir/opt_obj_and_params.txt",["Obj val: $(out.best_sol.f)"; "n: $n"; "N: $N"; "Params:"; pn])

# Spectrum computation
model, bbox, lc = generate_multiple_bodies((pn[1:n],),(pn[n+1:end],), ([0,0],); N);
Γ_vox, δx = generate_voxelised_trian(model,bbox,lc/2)
writevtk(Γ_vox,"$output_dir/vox_model_opt")
writevtk(Triangulation(model),"$output_dir/Γ_model_opt")
writevtk(model,"$output_dir/model_opt")
mode_cache = SemiAnalyticWECs.precompute_eigenmode_cache(bc_case,D(5),Ib,model,Γ_vox;dirichlet_tags);
solve_cache = SemiAnalyticWECs.precompute_cache(get_background_model(Γ_vox),δx);
function compute_Pf(ω)
  modes = eigenmodes_2d(bc_case,D(ω),Ib,num_modes,model,Γ_vox, mode_cache;dirichlet_tags);
  data = SemiAnalyticWECs.solve_submerged_plate_3d(ω, A, χ, H, h, Ib, 1.0, η11, η12, η22, G, C, Γ_vox, δx, modes, solve_cache; g, ρ_w)
  W,f,scs,ecs,P_ff,P_nf,sigma = data
  return P_nf
end

using ProgressMeter
Ts = collect(range(1,10,200));
ωs = 2π ./ Ts
Pfs = real(progress_map(compute_Pf, ωs))
writedlm("$output_dir/Pf_vs_T.txt", [Ts Pfs],',')

# Displacement at maximum power period & first 10 modes
T_max = Ts[argmax(Pfs)]
ω_max = 2π/T_max
modes = eigenmodes_2d(bc_case,D(ω),Ib,num_modes,model,Γ_vox, mode_cache;dirichlet_tags);
data = SemiAnalyticWECs.solve_submerged_plate_3d(ω, A, χ, H, h, Ib, 1.0, η11, η12, η22, G, C, Γ_vox, δx, modes, solve_cache; g, ρ_w)
W,f,scs,ecs,P_ff,P_nf,sigma = data

IWh = SemiAnalyticWECs.interpolate_from_Γ_vox_to_Γ(W,Γ_vox,Triangulation(model);α=0.0)
writevtk(Triangulation(model),"$output_dir/W_T=$T_max", cellfields=["re(W)"=>real(IWh),"imag(W)"=>imag(IWh)])

IUih = [SemiAnalyticWECs.interpolate_from_Γ_vox_to_Γ(modes.Ui[:,i],Γ_vox,Triangulation(model);α=0.0) for i in 1:10]
writevtk(Γ_vox,"$output_dir/Modes=$T_max", cellfields=[
    ["re(U$(i))"=>real(IUih[i]) for i in 1:10];
    ["imag(U$(i))"=>imag(IUih[i]) for i in 1:10]
  ]
)