using SemiAnalyticWECs
using Gridap, Gridap.TensorValues
using ProgressMeter

# Wave parameters
const ρ_w = 1025;
const g = 9.81;
const A = 1.0;
const H = 10;
const h = 2;

const num_modes = 100;
const R1 = 1.5;
const δx_min = 1/10/R1;

const mat_labels = Dict(:PZT => "PZT-5H", :PVDF => "PVDF")

function plate_properties(mat::Symbol;
    C0 = plane_stress_elastic_coefficents(3.2*10^6,0.49),
    ρ0 = 1250,
    d0 = 0.01,
    dp = 1.1e-4
  )
  Cp,ep,κp,ρp = mat == :PZT  ? PZT5H_plane_stress_coefficents() :
                mat == :PVDF ? PVDF_plane_stress_coefficents() :
                error("Unknown material: $mat")
  G = κp[1]/(2*dp);
  C = κp[1]/(2*dp);
  B = d0^3/12*C0 + 2*dp*(dp^2/3+d0*dp/2+d0^2/4)*Cp;
  η11 = 1/2*(d0+dp)*ep[1];
  η22 = 1/2*(d0+dp)*ep[2];
  η12 = 1/2*(d0+dp)*ep[3];
  Ib = ρ0*d0 + 2*ρp*dp;
  P = [η11^2 η11*η22 η11*η12;
       η11*η22 η22^2 η22*η12;
       η11*η12 η22*η12 η12^2]
  D(ω) = B - im*ω*P/(G-im*ω*C) |> TensorValue |> from_voigt
  return (;D,Ib,η11,η12,η22,G,C)
end

function build_rectangle_geometry(; R1 = 1.5, R2 = R1, δx_min = 1/10/R1)
  model, bbox = rectangle_2d(;R1,R2,h=δx_min)
  Γ_vox, δx = generate_voxelised_trian(model,bbox,δx_min/2)
  solve_cache = SemiAnalyticWECs.precompute_cache(get_background_model(Γ_vox),δx)
  return (;model,Γ_vox,δx,solve_cache)
end

function solve_plate(ω,χ,plate,geo,modes)
  W,f,scs,ecs,P_ff,P_nf,sigma = solve_submerged_plate_3d(ω,A,χ,H,h,plate.Ib,1.0,
    plate.η11,plate.η12,plate.η22,plate.G,plate.C,geo.Γ_vox,geo.δx,modes,geo.solve_cache;g,ρ_w)
  return (;W,P_nf=real(P_nf),P_ff=real(P_ff))
end

function solve_single(ω,χ,plate,bc_case,dirichlet_tags,geo)
  modes = eigenmodes_2d(bc_case,plate.D(ω),plate.Ib,num_modes,geo.model,geo.Γ_vox;dirichlet_tags)
  return solve_plate(ω,χ,plate,geo,modes)
end

function power_spectrum(plate,bc_case,dirichlet_tags,geo,Ts,χs)
  mode_cache = SemiAnalyticWECs.precompute_eigenmode_cache(bc_case,plate.D(9),plate.Ib,
    geo.model,geo.Γ_vox;dirichlet_tags)
  data = progress_map(2π ./ Ts) do ω
    modes = eigenmodes_2d(bc_case,plate.D(ω),plate.Ib,num_modes,geo.model,geo.Γ_vox,mode_cache;dirichlet_tags)
    map(χs) do χ
      r = solve_plate(ω,χ,plate,geo,modes)
      (r.P_nf,r.P_ff)
    end
  end
  P_nf = [data[i][j][1] for i in eachindex(Ts), j in eachindex(χs)]
  P_ff = [data[i][j][2] for i in eachindex(Ts), j in eachindex(χs)]
  return P_nf, P_ff
end

function write_field(path,W,geo)
  writevtk(geo.Γ_vox,"$(path)_vox",cellfields=["re(W)"=>real.(W),"imag(W)"=>imag.(W)])
  IWh = SemiAnalyticWECs.interpolate_from_Γ_vox_to_Γ(W,geo.Γ_vox,Triangulation(geo.model);α=0.0)
  writevtk(Triangulation(geo.model),"$(path)_interp",
    cellfields=["re(W)"=>real(IWh),"imag(W)"=>imag(IWh)])
end

function physical_name_exists(target_name::String, target_dim::Int = -1)
    # Get all physical groups: returns a vector of Tuple{Int32, Int32} -> (dim, tag)
    groups = gmsh.model.getPhysicalGroups(target_dim)

    for (dim, tag) in groups
        name = gmsh.model.getPhysicalName(dim, tag)
        if name == target_name
            return true
        end
    end
    return false
end

function generate_shape(tag_offset,x0,y0,αn,βn,N,θ_b)
  θ1, θ2 = θ_b
  x_pts = zeros(Float64, N)
  y_pts = zeros(Float64, N)

  radius(θ) = exp(sum(αn[n]*cos((n-1)*θ) for n ∈ eachindex(αn);init=0.0) + sum(βn[n]*sin(n*θ) for n ∈ eachindex(βn);init=0.0))

  # Returns nseg+1 angles on [θa,θb] at equal arc-length spacing (endpoints included)
  function arc_angles(θa, θb, nseg; M = 50*N)
    θ_fine = range(θa, θb, length = M + 1)
    r_fine = radius.(θ_fine)
    x_fine = r_fine .* cos.(θ_fine)
    y_fine = r_fine .* sin.(θ_fine)
    s_fine = vcat(0.0, cumsum(hypot.(diff(x_fine), diff(y_fine))))
    s_target = range(0, s_fine[end], length = nseg + 1)
    θs = zeros(nseg + 1)
    j = 1
    for i in 1:nseg+1
      while j < M && s_fine[j+1] < s_target[i]
        j += 1
      end
      t = (s_target[i] - s_fine[j]) / (s_fine[j+1] - s_fine[j])
      θs[i] = θ_fine[j] + t * (θ_fine[j+1] - θ_fine[j])
    end
    θs[1], θs[end] = θa, θb
    return θs, s_fine[end]
  end

  # Split the N segments between the boundary2 arc [θ1,θ2] and the remaining arc
  # in proportion to their lengths
  _, L_b = arc_angles(θ1, θ2, 2)
  _, L_r = arc_angles(θ2, θ1 + 2π, 2)
  nA = clamp(round(Int, N * L_b / (L_b + L_r)), 1, N - 1)
  nB = N - nA
  θ_A, _ = arc_angles(θ1, θ2, nA)
  θ_B, _ = arc_angles(θ2, θ1 + 2π, nB)

  # Points 1..nA+1 lie on boundary2, points nA+1..N (and back to 1) on the remainder
  θ_pts = vcat(θ_A, θ_B[2:end-1])
  pts = collect(1:N) .+ tag_offset
  for i in 1:N
    r = radius(θ_pts[i])
    x_pts[i] = x0 + r * cos(θ_pts[i])
    y_pts[i] = y0 + r * sin(θ_pts[i])
    gmsh.model.occ.addPoint(x_pts[i], y_pts[i], 0.0, 1, pts[i])
  end

  # Two splines: boundary2 and the remainder
  curve_A, curve_B = 1 + tag_offset, 2 + tag_offset
  gmsh.model.occ.addSpline(pts[1:nA+1], curve_A)
  gmsh.model.occ.addSpline(vcat(pts[nA+1:N], pts[1]), curve_B)

  # Remove hanging nodes
  pts_to_remove = [(0, pts[i]) for i in vcat(2:nA, nA+2:N)]
  gmsh.model.occ.remove(pts_to_remove)

  # Curve Loop & Surface
  loop_tag = 1 + tag_offset
  surf_tag = 1 + tag_offset
  gmsh.model.occ.addCurveLoop([curve_A, curve_B], loop_tag)
  gmsh.model.occ.addPlaneSurface([loop_tag], surf_tag)

  gmsh.model.occ.synchronize()

  lc = maximum(norm.(VectorValue.(diff(x_pts), diff(y_pts))))
  gmsh.model.mesh.setSize(gmsh.model.getEntities(0), lc)

  return surf_tag, curve_B, curve_A, minimum(x_pts), maximum(x_pts), minimum(y_pts), maximum(y_pts), lc
end

function generate_multiple_bodies(αns,βns,centers;N=100,θ_b=(11/12*π, 13/12*π))
  gmsh.initialize()
  gmsh.option.setNumber("General.Verbosity", 1)
  data = map(eachindex(αns)) do i
    x0, y0 = centers[i]
    generate_shape((i-1)*N+10, x0, y0, αns[i], βns[i], N, θ_b)
  end

  surf_tags = getindex.(data, 1)
  curve_B_tags = getindex.(data, 2)
  curve_A_tags = getindex.(data, 3)

  gmsh.model.addPhysicalGroup(2, [surf_tags...], 1)
  gmsh.model.setPhysicalName(2, 1, "cells")
  gmsh.model.addPhysicalGroup(1, [curve_B_tags...], 2)
  gmsh.model.setPhysicalName(1, 2, "boundary")
  gmsh.model.addPhysicalGroup(1, [curve_A_tags...], 3)
  gmsh.model.setPhysicalName(1, 3, "boundary2")

  gmsh.model.mesh.generate(2)
  # gmsh.model.occ.synchronize()
  # gmsh.fltk.run()

  model = GmshDiscreteModel(gmsh)
  gmsh.finalize()

  minx = minimum(getindex.(data, 4))
  maxx = maximum(getindex.(data, 5))
  miny = minimum(getindex.(data, 6))
  maxy = maximum(getindex.(data, 7))
  lc = maximum(getindex.(data, 8))
  bbox = (minx, maxx, miny, maxy)

  return model, bbox, lc
end