using DelimitedFiles
include("./util.jl")

output_dir = "results/piezo_boundary_conditions/"
mkpath(output_dir)

χ = 0.0
mats = (:PZT,)
Ts = collect(range(1,10,250));

all_edges  = ["Γ_d_left","Γ_d_right","Γ_d_top","Γ_d_bottom"]
bcs = [
  (name="clamped_all",        label="Clamped",             bc_case=:clamped,           tags=all_edges),
  (name="ss_all",             label="Simply supported",    bc_case=:simply_supported,  tags=all_edges),
  (name="free",               label="Free",                bc_case=:free,              tags=["Γ_d_left"]),
  (name="clamped_left",       label="Clamped left",        bc_case=:clamped,           tags=["Γ_d_left"]),
]

result_file(mat,bc) = "$output_dir/P_vs_T_$(mat)_$(bc.name).txt"

geo = build_rectangle_geometry()
open("$output_dir/summary.csv","w") do io
  println(io,"material,bc,peak_T,peak_P_nf")
  for mat in mats
    plate = plate_properties(mat)
    for bc in bcs
      Pnf,Pff = power_spectrum(plate,bc.bc_case,bc.tags,geo,Ts,[χ])
      writedlm(result_file(mat,bc),[Ts Pnf Pff],',')
      i_pk = argmax(vec(Pnf))
      println(io,"$mat,$(bc.name),$(Ts[i_pk]),$(Pnf[i_pk])")
      flush(io)
      r = solve_single(2π/Ts[i_pk],χ,plate,bc.bc_case,bc.tags,geo)
      write_field("$output_dir/W_$(mat)_$(bc.name)_peak",r.W,geo)
    end
  end
end