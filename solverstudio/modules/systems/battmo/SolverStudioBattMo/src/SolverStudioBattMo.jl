"""
SolverStudio's driver of BattMo.jl (SINTEF) for the battery study's second solver (close-out item B7).

One job = one or more constant-current discharges of a P2D (Doyle-Fuller-Newman) cell, each from a given state of
charge to a cut-off voltage, isothermal. The parameter set is BattMo's own `chen_2020` (Chen et al. 2020, LG M50)
with the entries the job overrides - SolverStudio passes PyBaMM's Chen2020 values there, so both solvers compute the
same cell (solverstudio/modules/systems/battmo_jl.py builds the job; docs/research_battmo_b7.md lists every value).

    julia --project=<folder of battmo_run.jl> battmo_run.jl job.json out.json
    julia --project=<...> battmo_run.jl --selftest

The precompile workload below runs exactly this code path once (same model settings, same particle grid - the
particle grid size is part of BattMo's model type), so the solver pack's precompiled image already holds the
compiled simulator and a study run does not wait for Julia's compiler.
"""
module SolverStudioBattMo

using BattMo
using JSON
using PrecompileTools

export run_job, run_case, selftest, main

# the study's grids (solverstudio/modules/systems/domains.batt_grid): 20 cells per electrode and separator, 40 per
# particle up to 1C and 80 above - both are compiled by the precompile workload below
const DEFAULT_GRID = Dict{String, Any}("x_n" => 20, "x_s" => 20, "x_p" => 20, "r_n" => 40, "r_p" => 40)
const PRECOMPILED_PARTICLE_CELLS = (40, 80)

# entries that are counts, kept as integers; every other number of the cell parameters is made Float64 (floatify!)
const INTEGER_KEYS = ("NumberOfElectronsTransfered", "ChargeNumber", "NumberOfLayersInParallel")

"""Set a nested entry of a BattMo input (e.g. ["PositiveElectrode", "ActiveMaterial", "VolumetricSurfaceArea"])."""
function set_path!(input, path, value)
    d = input[String(path[1])]
    for k in path[2:(end - 1)]
        d = d[String(k)]
    end
    key = String(path[end])
    if value isa Real
        d[key] = key in INTEGER_KEYS && isinteger(value) ? Int(value) : Float64(value)
    else
        d[key] = value
    end
    return input
end

"""Every number of the cell parameters as Float64 (counts as Int): number types are part of BattMo's model types,
so whatever the job's values are (3292 or 3291.75), a study run uses the same types as the precompile workload and
finds its code compiled."""
function floatify!(d::AbstractDict)
    for (k, v) in d
        if v isa AbstractDict
            floatify!(v)
        elseif v isa Real && !(v isa Bool)
            d[k] = k in INTEGER_KEYS && isinteger(v) ? Int(v) : Float64(v)
        elseif v isa AbstractVector && all(x -> x isa Real && !(x isa Bool), v)
            d[k] = Float64.(v)
        end
    end
    return d
end

function get_path(input, path)
    d = input[String(path[1])]
    for k in path[2:end]
        d = d[String(k)]
    end
    return d
end

"""Charge passed [Ah] at each output time: trapezoidal integral of the current."""
function cumulative_ah(t, I)
    Q = zeros(length(t))
    for k in 2:length(t)
        Q[k] = Q[k - 1] + 0.5 * (I[k] + I[k - 1]) * (t[k] - t[k - 1])
    end
    return Q ./ 3600.0
end

"""The current the simulation will apply [A] (BattMo derives it from DRate and the cell's capacity)."""
function applied_current(sim)
    try
        return Float64(only(sim.parameters[:Control][:ImaxDischarge]))
    catch
        return nothing
    end
end

tryget(f) = try
    f()
catch
    nothing
end

"""What BattMo actually uses after the overrides - for the parameter identity check of the benchmark."""
function effective_values(sim, cp)
    mm = sim.model.multimodel
    out = Dict{String, Any}()
    for (sym, name) in ((:NegativeElectrodeActiveMaterial, "ne"), (:PositiveElectrodeActiveMaterial, "pe"))
        out["$(name)_volume_fraction"] = tryget(() -> Float64(mm[sym].system.params[:volume_fraction]))
        out["$(name)_volumetric_surface_area"] = tryget(() -> Float64(mm[sym].system.params[:volumetric_surface_area]))
        out["$(name)_maximum_concentration"] = tryget(() -> Float64(mm[sym].system.params[:maximum_concentration]))
        out["$(name)_theta0"] = tryget(() -> Float64(mm[sym].system.params[:theta0]))
        out["$(name)_theta100"] = tryget(() -> Float64(mm[sym].system.params[:theta100]))
        out["$(name)_effective_electronic_conductivity"] = tryget(() -> Float64(first(sim.parameters[sym][:ElectronicConductivity])))
        out["$(name)_charge_transfer_coefficient"] = tryget(() -> Float64(mm[sym].system.params[:charge_transfer_coefficient]))
        out["$(name)_electrons"] = tryget(() -> Float64(mm[sym].system.params[:n_charge_carriers]))
        out["$(name)_capacity_Ah"] = tryget(() -> Float64(BattMo.computeElectrodeCapacity(mm, sym)) / 3600.0)
    end
    out["electrolyte_volume_fractions"] = tryget(() -> collect(Float64, mm[:Electrolyte].domain.representation[:volumeFraction]))
    out["electrolyte_bruggeman"] = tryget(() -> collect(Float64, mm[:Electrolyte].domain.representation[:bruggemanCoefficient]))
    out["transference_number"] = tryget(() -> Float64(mm[:Electrolyte].system.params[:transference]))
    out["faraday_constant"] = tryget(() -> Float64(BattMo.FARADAY_CONSTANT))
    out["gas_constant"] = tryget(() -> Float64(BattMo.GAS_CONSTANT))
    out["cell_capacity_Ah"] = tryget(() -> Float64(BattMo.computeCellCapacity(mm)) / 3600.0)
    for (key, path) in (
            ("ne_reaction_rate_constant", ["NegativeElectrode", "ActiveMaterial", "ReactionRateConstant"]),
            ("pe_reaction_rate_constant", ["PositiveElectrode", "ActiveMaterial", "ReactionRateConstant"]),
            ("ne_diffusion_coefficient", ["NegativeElectrode", "ActiveMaterial", "DiffusionCoefficient"]),
            ("pe_diffusion_coefficient", ["PositiveElectrode", "ActiveMaterial", "DiffusionCoefficient"]),
            ("ne_particle_radius", ["NegativeElectrode", "ActiveMaterial", "ParticleRadius"]),
            ("pe_particle_radius", ["PositiveElectrode", "ActiveMaterial", "ParticleRadius"]),
            ("ne_thickness", ["NegativeElectrode", "Coating", "Thickness"]),
            ("pe_thickness", ["PositiveElectrode", "Coating", "Thickness"]),
            ("separator_thickness", ["Separator", "Thickness"]),
            ("separator_porosity", ["Separator", "Porosity"]),
            ("area", ["Cell", "ElectrodeGeometricSurfaceArea"]),
            ("electrolyte_concentration", ["Electrolyte", "Concentration"]),
            ("ne_ocp", ["NegativeElectrode", "ActiveMaterial", "OpenCircuitPotential"]),
            ("pe_ocp", ["PositiveElectrode", "ActiveMaterial", "OpenCircuitPotential"]),
            ("electrolyte_conductivity", ["Electrolyte", "IonicConductivity"]),
            ("electrolyte_diffusivity", ["Electrolyte", "DiffusionCoefficient"]),
        )
        out[key] = tryget(() -> get_path(cp, path))
    end
    return out
end

"""
One constant-current discharge. case keys: current_A, soc0 (0..1), v_cut, v_max, dt_s, T_K, ramp (Bool),
grid (x_n, x_s, x_p, r_n, r_p), overrides ([[path...], value] pairs), label.
"""
function run_case(case::AbstractDict; quiet = false)
    cp = load_cell_parameters(; from_default_set = String(get(case, "parameter_set", "chen_2020")))
    for ov in get(case, "overrides", [])
        set_path!(cp, ov[1], ov[2])
    end
    floatify!(cp.all)
    T = Float64(get(case, "T_K", 298.15))         # isothermal (BattMo's reference temperature is 298.15 K)
    proto = load_cycling_protocol(; from_default_set = "cc_discharge")
    proto["InitialStateOfCharge"] = Float64(case["soc0"])
    proto["LowerVoltageLimit"] = Float64(case["v_cut"])
    proto["UpperVoltageLimit"] = Float64(get(case, "v_max", 4.2))
    proto["InitialTemperature"] = T
    ms = load_model_settings(; from_default_set = "p2d")
    if !Bool(get(case, "ramp", false)) && haskey(ms, "RampUp")
        delete!(ms, "RampUp")            # the current is applied as a step, as in PyBaMM
    end
    ss = load_simulation_settings(; from_default_set = "p2d")
    g = merge(DEFAULT_GRID, Dict{String, Any}(get(case, "grid", Dict{String, Any}())))
    ss["NegativeElectrodeCoatingGridPoints"] = Int(g["x_n"])
    ss["SeparatorGridPoints"] = Int(g["x_s"])
    ss["PositiveElectrodeCoatingGridPoints"] = Int(g["x_p"])
    ss["NegativeElectrodeParticleGridPoints"] = Int(g["r_n"])
    ss["PositiveElectrodeParticleGridPoints"] = Int(g["r_p"])
    ss["TimeStepDuration"] = Float64(case["dt_s"])
    I = Float64(case["current_A"])
    # BattMo sets the current as DRate x its own cell capacity; the capacity from the parameters is the first guess,
    # the current of the set-up simulation is then checked and DRate corrected so that it is exactly I
    proto["DRate"] = I / compute_cell_theoretical_capacity(cp)
    sim = Simulation(LithiumIonBattery(; model_settings = ms), cp, proto; simulation_settings = ss)
    Iset = applied_current(sim)
    if !isnothing(Iset) && abs(Iset - I) > 1.0e-12 * I
        proto["DRate"] = proto["DRate"] * I / Iset
        sim = Simulation(LithiumIonBattery(; model_settings = ms), cp, proto; simulation_settings = ss)
        Iset = applied_current(sim)
    end
    quiet || println("BattMo: $(get(case, "label", "discharge")): $(round(I, sigdigits = 6)) A from SOC $(case["soc0"]) to $(case["v_cut"]) V, step $(case["dt_s"]) s")
    flush(stdout)
    t0 = time()
    output = solve(sim; info_level = -1, include_initial_state = true)
    secs = time() - t0
    ts = output.time_series
    t = collect(Float64, ts["Time"])
    V = collect(Float64, ts["Voltage"])
    Ic = collect(Float64, ts["Current"])
    res = Dict{String, Any}(
        "label" => get(case, "label", ""),
        "t_s" => t, "V" => V, "I" => Ic, "Q_Ah" => cumulative_ah(t, Ic),
        "I_set" => Iset, "DRate" => Float64(proto["DRate"]), "seconds" => secs,
        "steps" => length(t), "effective" => effective_values(sim, cp),
    )
    if haskey(ts, "CumulativeCapacity")
        res["battmo_cumulative_capacity"] = tryget(() -> collect(Float64, ts["CumulativeCapacity"]))
    end
    quiet || println("BattMo: done in $(round(secs, digits = 2)) s, $(length(t)) states, last V $(round(V[end], digits = 5))")
    flush(stdout)
    return res
end

function run_job(job::AbstractDict; quiet = false)
    cases = [run_case(c; quiet) for c in job["cases"]]
    return Dict{String, Any}(
        "battmo_version" => string(pkgversion(BattMo)),
        "julia_version" => string(VERSION),
        "cases" => cases,
    )
end

"""A 1C (5 A) discharge of BattMo's own chen_2020 set from SOC 1 to 2.5 V: proves the installation works."""
function selftest()
    r = run_case(Dict{String, Any}("label" => "self-test", "current_A" => 5.0, "soc0" => 1.0, "v_cut" => 2.5,
        "v_max" => 4.2, "dt_s" => 30.0); quiet = true)
    q = r["Q_Ah"][end]
    println("BattMo $(pkgversion(BattMo)) on Julia $(VERSION): self-test 5 A discharge of chen_2020 delivered ",
        round(q, digits = 4), " Ah in ", round(r["t_s"][end] / 60, digits = 2), " min (", r["steps"], " states, ",
        round(r["seconds"], digits = 2), " s)")
    (isfinite(q) && 4.0 < q < 5.5) || error("self-test: implausible capacity $q Ah")
    return r
end

"""Non-finite numbers as null (JSON has no NaN / Inf)."""
sanitize(x::AbstractFloat) = isfinite(x) ? x : nothing
sanitize(x::AbstractDict) = Dict{String, Any}(String(k) => sanitize(v) for (k, v) in x)
sanitize(x::AbstractVector) = [sanitize(v) for v in x]
sanitize(x) = x

function main(args)
    if length(args) >= 1 && args[1] == "--selftest"
        selftest()
        return 0
    end
    length(args) >= 2 || error("usage: battmo_run.jl job.json out.json | --selftest")
    job = JSON.parsefile(args[1])
    out = run_job(job)
    open(args[2], "w") do io
        JSON.print(io, sanitize(out))
    end
    return 0
end

# the exact code path of a study run, compiled into the precompiled image (short coarse discharges: the types -
# model settings without ramp-up, 40- and 80-cell particles, a constant-current policy - are what study runs use;
# the particle grid size is part of BattMo's model type)
@setup_workload begin
    cases = [
        Dict{String, Any}(
            "label" => "precompile", "current_A" => 5.0, "soc0" => 1.0, "v_cut" => 2.5, "v_max" => 4.4,
            "dt_s" => 120.0, "grid" => Dict{String, Any}("r_n" => n, "r_p" => n),
            "overrides" => Any[Any[Any["PositiveElectrode", "ActiveMaterial", "VolumetricSurfaceArea"], 382183.908045977]],
        ) for n in PRECOMPILED_PARTICLE_CELLS
    ]
    @compile_workload begin
        for case in cases
            try
                redirect_stdout(devnull) do
                    run_case(case; quiet = true)
                end
            catch e
                @warn "SolverStudioBattMo: precompile workload failed" exception = e
            end
        end
    end
end

end # module
