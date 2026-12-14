using CairoMakie
using DelimitedFiles

const mat_labels = Dict(:PZT => "PZT-5H", :PVDF => "PVDF")

function load_rectangle_power(path)
  first_line = readline(path)
  if occursin(',', first_line)
    data = readdlm(path, ',', Float64)
    return data[:, 1], data[:, 2]
  else
    data = readdlm(path, '\t', ComplexF64)
    P_nf = real.(vec(data[1, :]))
    Ts = collect(range(1, 10, length(P_nf)))
    return Ts, P_nf
  end
end

function angle_to_pi_label(θ)
  iszero(θ) && return "0"
  r = rationalize(θ/π)
  num_str = isone(r.num) ? "" : (r.num == -1 ? "-" : string(r.num))
  den_str = isone(r.den) ? "" : "/$(r.den)"
  return L"%$(num_str)\pi%$(den_str)"
end

function plot_incident_angles(output_dir; mats = (:PZT,))
  chis_file = joinpath(output_dir, "chis_spec.txt")
  result_file(mat) = joinpath(output_dir, "P_vs_T_$(mat).txt")
  if !isfile(chis_file) || !all(isfile(result_file(mat)) for mat in mats)
    @warn "Skipping incident angle figure for $output_dir: missing result files"
    return
  end

  χs_spec = vec(readdlm(chis_file))
  Ts = readdlm(result_file(first(mats)), ',')[:, 1]
  P_spec = Dict(mat => readdlm(result_file(mat), ',')[:, 2:end] for mat in mats)

  fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
    fig = Figure(size = (900, 400))
    axs = [Axis(fig[1, i], aspect=2, xlabel="Period (s)", ylabel="Power (W)", # title=mat_labels[mat],
            xticks=0:1:10) for (i, mat) in enumerate(mats)]
    for (ax, mat) in zip(axs, mats), (j, χ) in enumerate(χs_spec)
      lines!(ax, Ts, P_spec[mat][:, j], label=angle_to_pi_label(χ))
    end
    imax = argmax(P_spec[mats[1]][:, 1])
    tmax = Ts[imax]
    vlines!(axs[1], [tmax], color=:black, linestyle=:dash, linewidth=1.5)
    Legend(fig[1, length(mats)+1], axs[1], L"$\chi$ (rad)")
    fig
  end
  save(joinpath(output_dir, "P_vs_T_angles.png"), fig)
end

# 1. Boundary conditions (boundary_conditions.jl)
let
  output_dir = "results/piezo_boundary_conditions/"
  mats = (:PZT,)
  bcs = [
    (name="clamped_all",  label="Clamped"),
    (name="ss_all",       label="Simply supported"),
    (name="free",         label="Free"),
    (name="clamped_left", label="Clamped left"),
  ]
  result_file(mat, bc) = joinpath(output_dir, "P_vs_T_$(mat)_$(bc.name).txt")

  if all(isfile(result_file(mat, bc)) for mat in mats, bc in bcs)
    Ts = readdlm(result_file(first(mats), first(bcs)), ',')[:, 1]
    P_nf = Dict((mat, bc.name) => readdlm(result_file(mat, bc), ',')[:, 2] for mat in mats, bc in bcs)
    P_ff = Dict((mat, bc.name) => readdlm(result_file(mat, bc), ',')[:, 3] for mat in mats, bc in bcs)

    fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
      fig = Figure(size = (900, 550))
      axs = [Axis(fig[1, i], aspect=2, xlabel="Period (s)", ylabel="Power (W)", # title=mat_labels[mat]
              xticks=0:1:10) for (i, mat) in enumerate(mats)]
      for (ax, mat) in zip(axs, mats), bc in bcs
        imax = argmax(P_nf[(mat, bc.name)])
        tmax = Ts[imax]
        tmax_rnd = round(tmax,sigdigits=3)
        pmax = P_nf[(mat, bc.name)][imax]
        vlines!(axs[1], [tmax], linestyle=:dash, linewidth=1.5)
        lines!(ax, Ts, P_nf[(mat, bc.name)], label=bc.label)
        lines!(ax, Ts, P_ff[(mat, bc.name)], linestyle=:dash, linewidth=2, color=:black)
        # text!(axs[1], tmax, pmax, text=L"$T\approx%$(tmax_rnd)$")
      end
      # map(ax->ylims!(ax, (0, nothing)), axs)
      Legend(fig[2, 1:length(mats)], axs[1], orientation=:horizontal)#, nbanks=2)
      fig
    end
    save(joinpath(output_dir, "P_vs_T_BCs.png"), fig)
  else
    @warn "Skipping boundary conditions figure: missing result files in $output_dir"
  end
end

# 2. Incident angles (incident_angle.jl & incident_angle_all_clamped.jl)
plot_incident_angles("results/piezo_incident_angle/"; mats=(:PZT,))
# plot_incident_angles("results/piezo_incident_angle_all_clamped/"; mats=(:PZT,))

# 3. Shape optimisation spectra (shape_opt_deriv_PZT.jl)
let
  runs = [(5.0, 6), (4.5, 6), (4.0, 6), (5.0, 5), (5.0, 4)]
  for (T_opt, n) in runs
    output_dir = "results/shape_opt_PZT_n=$(n)_T=$(T_opt)/"
    data_file = joinpath(output_dir, "Pf_vs_T.txt")
    if isfile(data_file)
      data = readdlm(data_file, ',')
      Ts, Pfs = data[:, 1], data[:, 2]
      fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
        fig = Figure()
        ax = Axis(fig[1, 1], aspect=2, xlabel="Period (s)", ylabel="Power (W)", xticks=1:10)
        lines!(ax, Ts, Pfs)
        fig
      end
      save(joinpath(output_dir, "T_vs_P_nf.png"), fig)
    else
      @warn "Skipping shape opt figure for T=$T_opt, n=$n: missing $data_file"
    end
  end
end

# 3.5.1. Overlay plots for n = 6 (fixed), T = 4, 4.5, 5 + equal-area square benchmark
let
  n = 6
  T_opts = (4.0, 4.5, 5.0)
  data_file(T_opt) = joinpath("results/shape_opt_PZT_n=$(n)_T=$(T_opt)/", "Pf_vs_T.txt")
  rect_file = "results/rectangle_PZT_clamped_left_EqAreaToOptim_n=6/P_nf_P_ff.txt"
  if all(isfile(data_file(T_opt)) for T_opt in T_opts) && isfile(rect_file)
    Ts_rect, P_rect = load_rectangle_power(rect_file)
    fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
      fig = Figure(size = (980, 400))
      ax = Axis(fig[1, 1], aspect=2, xlabel="Period (s)", ylabel="Power (W)", xticks=0:1:10)
      for T_opt in T_opts
        data = readdlm(data_file(T_opt), ',')
        Ts, Pfs = data[:, 1], data[:, 2]
        T_max = Ts[argmax(Pfs)]
        t_str = isinteger(T_opt) ? "$(Int(T_opt))" : "$T_opt"
        vlines!(ax, [T_max], linestyle=:dash, linewidth=1.5)
        lines!(ax, Ts, Pfs, label=L"$T = %$(t_str)$ s")
      end
      lines!(ax, Ts_rect, P_rect, color=:black, label="Square")
      Ts_max = Ts_rect[argmax(P_rect)]
      vlines!(ax, [Ts_max], color=:black, linestyle=:dash, linewidth=1.5)
      Legend(fig[1, 2], ax)
      fig
    end
    save("results/P_vs_T_shape_opt_n=6_T=4,4.5,5.png", fig)
  else
    @warn "Skipping 3.5.1 overlay figure: missing result files for n=$n or square benchmark"
  end
end

# 3.5.2. Overlay plots for n = 4, 5, 6 , T = 5 (fixed)
let
  T_opt = 5.0
  ns = (4, 5, 6)
  rect_file = "results/rectangle_PZT_clamped_left_EqAreaToOptim_n=6/P_nf_P_ff.txt"
  data_file(n) = joinpath("results/shape_opt_PZT_n=$(n)_T=$(T_opt)/", "Pf_vs_T.txt")
  if all(isfile(data_file(n)) for n in ns)
    Ts_rect, P_rect = load_rectangle_power(rect_file)
    fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
      fig = Figure(size = (900, 400))
      ax = Axis(fig[1, 1], aspect=2, xlabel="Period (s)", ylabel="Power (W)", xticks=0:1:10)
      vlines!(ax, [T_opt], color=:black, linestyle=:dash, linewidth=1.5)
      for n in ns
        data = readdlm(data_file(n), ',')
        Ts, Pfs = data[:, 1], data[:, 2]
        lines!(ax, Ts, Pfs, label="$n")
      end
      lines!(ax, Ts_rect, P_rect, color=:black, label="Square")
      Ts_max = Ts_rect[argmax(P_rect)]
      vlines!(ax, [Ts_max], color=:black, linestyle=:dash, linewidth=1.5)
      Legend(fig[1, 2], ax, L"$n$")
      fig
    end
    save("results/P_vs_T_shape_opt_n=4,5,6_T=5.png", fig)
  else
    @warn "Skipping 3.5.2 overlay figure: missing result files for T=$T_opt"
  end
end

# 4. Equal-area rectangle base case & comparison to optimised shape (compare_rectangle_to_opt.jl)
let
  rect_dir = "results/rectangle_PZT_clamped_left_EqAreaToOptim_n=6/"
  rect_file = joinpath(rect_dir, "P_nf_P_ff.txt")

  if isfile(rect_file)
    Ts_rect, P_rect = load_rectangle_power(rect_file)

    fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
      fig = Figure()
      ax = Axis(fig[1, 1], aspect=2, xlabel="Period (s)", ylabel="Power (W)", xticks=1:10)
      lines!(ax, Ts_rect, P_rect)
      fig
    end
    save(joinpath(rect_dir, "P_nf_P_ff.png"), fig)

    opt_dir = "results/shape_opt_PZT_n=6_T=5.0/"
    opt_file = isfile(joinpath(opt_dir, "Pf_vs_T.txt")) ?
      joinpath(opt_dir, "Pf_vs_T.txt") :
      joinpath(opt_dir, "Pf_vs_T__N=200_Modes=100.txt")
    if isfile(opt_file)
      PT_optim = readdlm(opt_file, ',')
      Ts_opt, P_opt = PT_optim[:, 1], PT_optim[:, 2]

      fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
        fig = Figure()
        ax = Axis(fig[1, 1], aspect=2, xlabel="Period (s)", ylabel="Power (W)", xticks=1:10)
        lines!(ax, Ts_opt, P_opt)
        lines!(ax, Ts_rect, P_rect)
        fig
      end
      save(joinpath(opt_dir, "compare_opt_to_rect.png"), fig)
    else
      @warn "Skipping rectangle-vs-opt comparison figure: missing $opt_file"
    end
  else
    @warn "Skipping rectangle figures: missing $rect_file"
  end
end

# 5. Combined multi-period optimised structures (several_shape_opt_structures.jl)
let
  diroutput = "results/shape_opt_PZT_T=4,4.5,5_combine/"
  N = 200
  _num_modes = 200
  data_file = joinpath(diroutput, "Pf_vs_T__N=$(N)_Modes=$(_num_modes).txt")

  if isfile(data_file)
    data = readdlm(data_file, ',')
    Ts, Pfs = data[:, 1], data[:, 2]

    fig = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
      fig = Figure()
      ax = Axis(fig[1, 1], aspect=2, xlabel="Period (s)", ylabel="Power (W)", xticks=1:10)
      lines!(ax, Ts, Pfs)
      fig
    end
    save(joinpath(diroutput, "T_vs_P_nf__N=$(N)_Modes=$(_num_modes).png"), fig)

    T_opts = (4.0, 4.5, 5.0)
    ind_file(T_opt) = joinpath("results/shape_opt_PZT_n=6_T=$(T_opt)/", "Pf_vs_T.txt")
    if all(isfile(ind_file(T_opt)) for T_opt in T_opts)
      fig_ov = with_theme(theme_latexfonts(), fontsize=28, linewidth=4) do
        fig = Figure(size = (980, 400))
        ax = Axis(fig[1, 1], aspect=2, xlabel="Period (s)", ylabel="Power (W)", xticks=0:1:10)
        palette = Makie.wong_colors()
        ind_plots = Any[]
        ind_labels = Any[]
        for (i, T_opt) in enumerate(T_opts)
          d = readdlm(ind_file(T_opt), ',')
          t_str = isinteger(T_opt) ? "$(Int(T_opt))" : "$T_opt"
          p = lines!(ax, d[:, 1], d[:, 2], color=(palette[i], 0.45), linewidth=2.5)
          push!(ind_plots, p)
          push!(ind_labels, L"$T = %$(t_str)$ s")
        end
        p_comb = lines!(ax, Ts, Pfs, color=:black, linewidth=4.5)
        Legend(fig[1, 2], [p_comb; ind_plots], ["Combined"; ind_labels])
        fig
      end
      save(joinpath(diroutput, "T_vs_P_nf__N=$(N)_Modes=$(_num_modes)_overlay.png"), fig_ov)
    else
      @warn "Skipping combined overlay figure: missing individual T=4,4.5,5 result files"
    end
  else
    @warn "Skipping combined structures figure: missing $data_file"
  end
end
