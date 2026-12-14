using DelimitedFiles
include("./util.jl")

output_dir = "results/piezo_incident_angle_all_clamped/"
mkpath(output_dir)

bc_case = :clamped
dirichlet_tags = ["Γ_d_left","Γ_d_right","Γ_d_top","Γ_d_bottom"]
mats = (:PZT,)#,:PVDF)

χs_spec = [0, π/8, π/4, 3π/8, π/2]
Ts = collect(range(1,10,250))

result_file(mat) = "$output_dir/P_vs_T_$(mat).txt"
chis_file = "$output_dir/chis_spec.txt"

geo = build_rectangle_geometry()
plates = Dict(mat => plate_properties(mat) for mat in mats)

@assert first(χs_spec) == 0
open("$output_dir/summary.csv","w") do io
  println(io,"material,chi_deg,peak_T,peak_P_nf")
  for mat in mats
    Pnf, = power_spectrum(plates[mat],bc_case,dirichlet_tags,geo,Ts,χs_spec)
    writedlm(result_file(mat),[Ts Pnf],',')
    for (j,χ) in enumerate(χs_spec)
      i_pk = argmax(Pnf[:,j])
      χ_deg = round(rad2deg(χ),digits=1)
      println(io,"$mat,$χ_deg,$(Ts[i_pk]),$(Pnf[i_pk,j])")
      flush(io)
      r = solve_single(2π/Ts[i_pk],χ,plates[mat],bc_case,dirichlet_tags,geo)
      write_field("$output_dir/W_$(mat)_chi=$(χ_deg)_peak",r.W,geo)
    end
  end
end
writedlm(chis_file,χs_spec)