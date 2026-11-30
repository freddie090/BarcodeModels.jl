# Parameter types for models and simulations

const RESPOP_DRUG_EFFECTS = (:d, :b, :c)
const RESDMG_DRUG_EFFECTS = (:d, :b, :c)
const TRANSITION_COUPLINGS = (:birth_coupled, :independent_rate)

function normalize_R_real(R_real)
    R_real isa AbstractString && R_real in ("b", "d", "l") ||
        error("R_real must be \"b\", \"d\", or \"l\".")
    return String(R_real)
end

"""Check birth-only treatment against the selected resistant fitness-cost formulation."""
function validate_resistant_birth_drug_effect(params, R_real; drug_effect = params.drug_effect)
    normalize_R_real(R_real)
    if drug_effect === :b
        params.Dc <= params.b || error("When drug_effect == :b, Dc must be <= b.")
        bR = R_real == "b" ? params.b - (params.b - params.d) * params.del :
            R_real == "d" ? params.b : params.b * (1 - params.del)
        psi_scale = 1 - params.psi
        if psi_scale > 0.0
            params.Dc <= bR / psi_scale || error("When drug_effect == :b, Dc*(1-psi) must be <= the resistant birth rate for R_real=\"$(R_real)\". Use drug_effect == :c if stronger drug effects are intended.")
        end
    end
    return nothing
end

function normalize_transition_coupling(transition_coupling)
    coupling = transition_coupling isa AbstractString ? Symbol(transition_coupling) : transition_coupling
    coupling in TRANSITION_COUPLINGS || error("transition_coupling must be :birth_coupled or :independent_rate.")
    return coupling
end

function normalize_respop_drug_effect(drug_effect)
    de = drug_effect isa AbstractString ? Symbol(drug_effect) : drug_effect
    de in RESPOP_DRUG_EFFECTS || error("ResPop drug_effect must be :d, :b, or :c")
    return de
end

function normalize_resdmg_drug_effect(drug_effect)
    de = drug_effect isa AbstractString ? Symbol(drug_effect) : drug_effect
    de in RESDMG_DRUG_EFFECTS || error("ResDmg drug_effect must be :d, :b, or :c")
    return de
end

struct ResPopParams
    b::Float64
    d::Float64
    rho::Float64
    mu::Float64
    sig::Float64
    del::Float64
    al::Float64
    Dc::Float64
    k::Float64
    psi::Float64
    drug_effect::Symbol
    transition_coupling::Symbol
end

function ResPopParams(; b, d, rho=0.0, mu, sig, del, al, Dc, k, psi, drug_effect="d",
                      transition_coupling=:birth_coupled)
    de = normalize_respop_drug_effect(drug_effect)
    return ResPopParams(
        Float64(b), Float64(d), Float64(rho), Float64(mu), Float64(sig), Float64(del),
        Float64(al), Float64(Dc), Float64(k), Float64(psi), de,
        normalize_transition_coupling(transition_coupling)
    )
end

ResPopParams(b, d, rho, mu, sig, del, al, Dc, k, psi, drug_effect) =
    ResPopParams(; b, d, rho, mu, sig, del, al, Dc, k, psi, drug_effect)

struct ResDmgParams
    b::Float64
    d::Float64
    rho::Float64
    mu::Float64
    sig::Float64
    del::Float64
    ome::Float64
    zet_S::Float64
    zet_R::Float64
    Dc::Float64
    k::Float64
    psi::Float64
    drug_effect::Symbol
    transition_coupling::Symbol
end

function ResDmgParams(; b, d, rho=0.0, mu, sig, del, ome, zet_S, zet_R, Dc, k, psi, drug_effect="d",
                      transition_coupling=:birth_coupled)
    de = normalize_resdmg_drug_effect(drug_effect)
    return ResDmgParams(
        Float64(b), Float64(d), Float64(rho), Float64(mu), Float64(sig), Float64(del),
        Float64(ome), Float64(zet_S), Float64(zet_R), Float64(Dc), Float64(k), Float64(psi), de,
        normalize_transition_coupling(transition_coupling)
    )
end

ResDmgParams(b, d, rho, mu, sig, del, ome, zet_S, zet_R, Dc, k, psi, drug_effect) =
    ResDmgParams(; b, d, rho, mu, sig, del, ome, zet_S, zet_R, Dc, k, psi, drug_effect)

function validate_model_params(params::ResPopParams)
    for name in (:b, :d, :Dc, :k)
        rate = getproperty(params, name)
        isfinite(rate) && rate >= 0.0 || error("$(name) must be finite and >= 0.")
    end
    params.b > params.d || error("Baseline population growth rate will lead to contraction or no growth; require b > d.")
    0.0 <= params.rho <= 1.0 || error("rho must be between 0 and 1.")
    normalize_transition_coupling(params.transition_coupling)
    if params.transition_coupling === :birth_coupled
        0.0 <= params.mu <= 1.0 || error("mu must be between 0 and 1.")
        0.0 <= params.sig <= 1.0 || error("sig must be between 0 and 1.")
        0.0 <= params.al <= 1.0 || error("al must be between 0 and 1.")
        0.0 <= (params.al + params.sig) <= 1.0 || error("al and sig must not sum to > 1.0")
    else
        for name in (:mu, :sig, :al)
            rate = getproperty(params, name)
            isfinite(rate) && rate >= 0.0 || error("$(name) must be finite and >= 0 in independent_rate mode.")
        end
    end
    0.0 <= params.del <= 1.0 || error("del must be between 0 and 1.")
    isfinite(params.psi) && params.psi <= 1.0 || error("psi must be finite and <= 1.0.")
    params.drug_effect in RESPOP_DRUG_EFFECTS || error("ResPop drug_effect must be :d, :b, or :c")
    if params.drug_effect === :b
        params.Dc <= params.b || error("When drug_effect == :b, Dc must be <= b.")

        # The resistant bound is checked at simulation setup, when R_real is known.
    end
    return params
end

function validate_model_params_strict(params::ResPopParams)
    validate_model_params(params)
    params.psi >= 0.0 || error("psi must be between 0 and 1.")
    return params
end

function validate_model_params(params::ResDmgParams)
    for name in (:b, :d, :Dc, :k, :ome, :zet_S, :zet_R)
        rate = getproperty(params, name)
        isfinite(rate) && rate >= 0.0 || error("$(name) must be finite and >= 0.")
    end
    params.b > params.d || error("Baseline population growth rate will lead to contraction or no growth; require b > d.")
    0.0 <= params.rho <= 1.0 || error("rho must be between 0 and 1.")
    normalize_transition_coupling(params.transition_coupling)
    if params.transition_coupling === :birth_coupled
        0.0 <= params.mu <= 1.0 || error("mu must be between 0 and 1.")
        0.0 <= params.sig <= 1.0 || error("sig must be between 0 and 1.")
    else
        for name in (:mu, :sig)
            rate = getproperty(params, name)
            isfinite(rate) && rate >= 0.0 || error("$(name) must be finite and >= 0 in independent_rate mode.")
        end
    end
    0.0 <= params.del <= 1.0 || error("del must be between 0 and 1.")
    isfinite(params.psi) && params.psi <= 1.0 || error("psi must be finite and <= 1.0.")
    params.drug_effect in RESDMG_DRUG_EFFECTS || error("ResDmg drug_effect must be :d, :b, or :c")
    if params.drug_effect === :b
        params.Dc <= params.b || error("When drug_effect == :b, Dc must be <= b.")

        # The resistant bound is checked at simulation setup, when R_real is known.
    end
    return params
end

function validate_model_params_strict(params::ResDmgParams)
    validate_model_params(params)
    params.psi >= 0.0 || error("psi must be between 0 and 1.")
    if params.zet_R > 0.0
        params.zet_R >= params.zet_S || error("zet_R must be >= zet_S for resistant cells to have at least as high repair propensity as sensitive cells.")
    end
    return params   
end

struct SimParams
    n0::Int64
    t0::Float64
    tmax::Float64
    t_Pass::Union{Float64, Vector{Float64}}
    Nmax::Int64
    Cc::Int64
    treat_ons::Vector{Float64}
    treat_offs::Vector{Float64}
    Nswitch::Int64
    save_at::Float64
    treat::Bool
    Aswitch::Float64
    R_real::String
end

# Preserve the previous positional runtime-settings constructor.
SimParams(n0, t0, tmax, t_Pass, Nmax, Cc, treat_ons, treat_offs, Nswitch,
          save_at, treat, Aswitch) =
    SimParams(; n0, t0, tmax, t_Pass, Nmax, Cc, treat_ons, treat_offs, Nswitch,
              save_at, treat, Aswitch, R_real = "l")

"""Validate the source-population and full event-rate hybrid thresholds."""
function validate_hybrid_switching_thresholds(Nswitch, Aswitch)
    Nswitch isa Integer || error("Nswitch must be an integer.")
    Nswitch > 0 || error("Nswitch must be > 0.")
    Aswitch isa Real || error("Aswitch must be a number.")
    activity_threshold = Float64(Aswitch)
    isfinite(activity_threshold) && activity_threshold > 0 || error("Aswitch must be finite and > 0.")
    return nothing
end

function SimParams(; n0, tmax, Nmax, Cc, Nswitch, treat_ons, treat_offs,
                    t0=0.0, t_Pass=Float64[], save_at=0.5, treat=false,
                    Aswitch=1000.0, R_real="l")
    validate_hybrid_switching_thresholds(Nswitch, Aswitch)
    Int64(Cc) > 0 || error("Cc must be > 0.")

    return SimParams(
        Int64(n0),
        Float64(t0),
        Float64(tmax),
        t_Pass,
        Int64(Nmax),
        Int64(Cc),
        Vector{Float64}(treat_ons),
        Vector{Float64}(treat_offs),
        Int64(Nswitch),
        Float64(save_at),
        Bool(treat),
        Float64(Aswitch),
        normalize_R_real(R_real)
    )
end

function validate_abm_params(; skew_lib::Bool, use_lib_probs::Bool, Nbc::Int64, bc_probs::Vector{Float64})
    skew_lib && use_lib_probs && error("use_lib_probs and skew_lib cannot both be true.")
    if use_lib_probs
        Nbc > 0 || error("Nbc must be > 0 when use_lib_probs is true.")
        length(bc_probs) == Nbc || error("bc_probs must have length Nbc when use_lib_probs is true.")
        all(x -> x >= 0.0, bc_probs) || error("bc_probs must contain nonnegative values.")
        isapprox(sum(bc_probs), 1.0; atol = 1e-8) || error("bc_probs must sum to 1.0.")
    end
    return nothing
end

struct ABMParams
    Nbuff::Int64
    t_frac::Float64
    dt_save_at::Float64
    skew_lib::Bool
    use_lib_probs::Bool
    bc_unif::Float64
    Nbc::Int64
    bc_probs::Vector{Float64}
    sub_sample_cells::Bool
    K::Int64
    split_after_barcoding::Bool
    full_pheno_bc::Bool
    neutral_mut::Bool
    clonal_mut::Int64
    mut_rate::Float64
    insta_kill::Bool
    inst_kill_time::Union{Nothing, Float64}
    inst_kill_mode::String
    inst_drug_kill_prob::Union{Nothing, Float64}
    inst_R_strength::Float64
    neut_mut_res_prop::Union{Nothing, Float64}
    neut_mut_res_prop_tol::Float64
    inst_kill_N::Union{Nothing, Int64}
    save_pre_treatment_mutations::Bool
end

function validate_instant_kill_params(; insta_kill, inst_kill_time, inst_kill_mode,
    inst_drug_kill_prob, inst_R_strength, neut_mut_res_prop, neut_mut_res_prop_tol, neutral_mut,
    inst_kill_N=nothing, save_pre_treatment_mutations=false)
    insta_kill isa Bool || throw(ArgumentError("insta_kill must be Bool."))
    save_pre_treatment_mutations isa Bool || throw(ArgumentError("save_pre_treatment_mutations must be Bool."))
    save_pre_treatment_mutations && !insta_kill &&
        throw(ArgumentError("save_pre_treatment_mutations=true requires insta_kill=true."))
    save_pre_treatment_mutations && !neutral_mut &&
        throw(ArgumentError("save_pre_treatment_mutations=true requires neutral_mut=true."))
    inst_kill_N === nothing || (inst_kill_N isa Integer && !(inst_kill_N isa Bool) &&
        0 <= inst_kill_N <= typemax(Int64)) ||
        throw(ArgumentError("inst_kill_N must be a nonnegative integer that fits Int64, or nothing."))
    population_trigger = inst_kill_N !== nothing && inst_kill_N > 0
    population_trigger && inst_kill_time isa Real && inst_kill_time > 0 &&
        throw(ArgumentError("Only one of inst_kill_time and inst_kill_N may be positive."))
    insta_kill || return nothing
    if !population_trigger || inst_kill_time !== nothing
        inst_kill_time isa Real && isfinite(inst_kill_time) && inst_kill_time >= 0 ||
            throw(ArgumentError("Supply a finite nonnegative inst_kill_time or a positive integer inst_kill_N when insta_kill=true."))
    end
    inst_kill_mode isa AbstractString && inst_kill_mode in ("phenotype", "random", "neutral_mutation") ||
        throw(ArgumentError("inst_kill_mode must be \"phenotype\", \"random\", or \"neutral_mutation\"."))
    for (name, value) in ((:inst_drug_kill_prob, inst_drug_kill_prob),
        (:inst_R_strength, inst_R_strength), (:neut_mut_res_prop_tol, neut_mut_res_prop_tol))
        value isa Real && isfinite(value) && 0 <= value <= 1 ||
            throw(ArgumentError("$(name) must be a finite probability between 0 and 1."))
    end
    inst_kill_mode == "random" && inst_R_strength != 0.0 &&
        throw(ArgumentError("inst_R_strength must be 0.0 in random mode."))
    if inst_kill_mode == "neutral_mutation"
        neutral_mut || throw(ArgumentError("neutral_mutation killing requires neutral_mut=true."))
        neut_mut_res_prop isa Real && isfinite(neut_mut_res_prop) && 0 <= neut_mut_res_prop <= 1 ||
            throw(ArgumentError("neut_mut_res_prop must be a finite fraction between 0 and 1."))
    end
    return nothing
end

"""
ABM simulation settings. `neutral_mut=true` enables neutral mutation tracking in
ResPop/ResDmg standard ABM and EvBC. `Nbuff` reserves dense cell-slot capacity.
Positive `t_frac` records populations on a grid spaced by the effective core
`tmax * t_frac`, anchored at the segment start; zero records accepted events.
Initial, terminal and discontinuity states retain their actual times.
`clonal_mut` (default 0) is shared by all
starting cells; `mut_rate` (default 0.0) is the Poisson mean mutations per division.
`drug_treatment=false` in the simulation disables all treatment. When it is true,
`insta_kill=true` selects one instantaneous killing event in ResPop ABM/EvBC only;
otherwise the simulation uses concentration-based treatment. Supply `inst_kill_time`
or positive integer `inst_kill_N`, plus `inst_drug_kill_prob` for instantaneous killing.
Modes are "phenotype", "random", and "neutral_mutation".
Only one trigger may be positive. `inst_kill_N=nothing` or 0 is inactive; time 0
retains its start-time meaning when no positive population trigger is supplied.
In phenotype and neutral_mutation modes, resistant R/E cells or selected mutation
carriers are killed with probability `inst_drug_kill_prob * (1 - inst_R_strength)`.
Strength 0 (the default) gives no protection; strength 1 gives complete protection.
Random mode requires strength 0 and uses the base probability for every cell.
`save_pre_treatment_mutations=true` adds a bulk mutation snapshot immediately
before killing. It defaults to false and requires `insta_kill=true` and `neutral_mut=true`.
"""
function ABMParams(; Nbuff=100000, t_frac=0.005, dt_save_at=0.1,
                   skew_lib=false, use_lib_probs=false, bc_unif=0.0, Nbc=0,
                   bc_probs=Float64[],
                   sub_sample_cells=false, K=0, split_after_barcoding=false,
                   full_pheno_bc=false, neutral_mut=false, clonal_mut=0, mut_rate=0.0,
                   insta_kill=false, inst_kill_time=nothing, inst_kill_mode="phenotype",
                   inst_drug_kill_prob=nothing, inst_R_strength=0.0,
                   neut_mut_res_prop=nothing, neut_mut_res_prop_tol=0.01, inst_kill_N=nothing,
                   save_pre_treatment_mutations=false)
    neutral_mut isa Bool || throw(ArgumentError("neutral_mut must be Bool."))
    clonal_mut isa Integer && !(clonal_mut isa Bool) && 0 <= clonal_mut < typemax(Int64) ||
        throw(ArgumentError("clonal_mut must be a nonnegative integer below typemax(Int64)."))
    mut_rate isa Real && isfinite(mut_rate) && mut_rate >= 0 && isfinite(Float64(mut_rate)) ||
        throw(ArgumentError("mut_rate must be finite and nonnegative (mean mutations per division)."))
    bc_probs_vec = Vector{Float64}(bc_probs)
    validate_abm_params(skew_lib = Bool(skew_lib), use_lib_probs = Bool(use_lib_probs),
                        Nbc = Int64(Nbc), bc_probs = bc_probs_vec)
    validate_instant_kill_params(; insta_kill, inst_kill_time, inst_kill_mode,
        inst_drug_kill_prob, inst_R_strength, neut_mut_res_prop, neut_mut_res_prop_tol, neutral_mut,
        inst_kill_N, save_pre_treatment_mutations)
    inst_time = inst_kill_time === nothing ? nothing : Float64(inst_kill_time)
    inst_time === nothing || isfinite(inst_time) || throw(ArgumentError("inst_kill_time must fit Float64."))

    return ABMParams(
        Int64(Nbuff),
        Float64(t_frac),
        Float64(dt_save_at),
        Bool(skew_lib),
        Bool(use_lib_probs),
        Float64(bc_unif),
        Int64(Nbc),
        bc_probs_vec,
        Bool(sub_sample_cells),
        Int64(K),
        Bool(split_after_barcoding),
        Bool(full_pheno_bc),
        neutral_mut,
        Int64(clonal_mut),
        Float64(mut_rate),
        insta_kill,
        inst_time,
        String(inst_kill_mode),
        inst_drug_kill_prob === nothing ? nothing : Float64(inst_drug_kill_prob),
        Float64(inst_R_strength),
        neut_mut_res_prop === nothing ? nothing : Float64(neut_mut_res_prop),
        Float64(neut_mut_res_prop_tol),
        inst_kill_N === nothing ? nothing : Int64(inst_kill_N),
        save_pre_treatment_mutations
    )
end

"""Optional barcode trajectory recorder, shared across experiment segments."""
mutable struct LinTrackRecorder
    rec_t::Float64
    top_x::Int64
    counts::DataFrame
    cond::String
    rep::Int64
    offset::Float64
    next_tick::Int64
    snapshot::Int64
end

function validate_lin_track_params(lin_track, lin_track_rec_t, top_x)
    lin_track isa Bool || error("lin_track must be Bool.")
    lin_track_rec_t isa Real && isfinite(lin_track_rec_t) && lin_track_rec_t > 0 ||
        error("lin_track_rec_t must be finite and > 0.")
    top_x isa Integer && !(top_x isa Bool) && top_x > 0 || error("top_x must be a positive integer.")
    return nothing
end

"""Shared runtime settings for standard and lineage-aware ABM simulations."""
struct ABMSimParams
    t0::Float64
    tmax::Float64
    Nmax::Int64
    Cc::Int64
    treat_ons::Vector{Float64}
    treat_offs::Vector{Float64}
    dt_save_at::Float64
    R_real::String
    t_frac::Float64
    Passage::Int64
    drug_effect::Symbol
    lin_tracker::Union{Nothing, LinTrackRecorder}
end

function ABMSimParams(; t0 = 0.0, tmax, Nmax, Cc, treat_ons, treat_offs,
    dt_save_at = 0.1, R_real = "l", t_frac = 0.05, Passage = 1, drug_effect = :d,
    lin_tracker::Union{Nothing, LinTrackRecorder} = nothing)

    return ABMSimParams(
        Float64(t0),
        Float64(tmax),
        Int64(Nmax),
        Int64(Cc),
        Vector{Float64}(treat_ons),
        Vector{Float64}(treat_offs),
        Float64(dt_save_at),
        normalize_R_real(R_real),
        Float64(t_frac),
        Int64(Passage),
        normalize_respop_drug_effect(drug_effect),
        lin_tracker
    )
end

"""
Experiment design settings. For ABMs, `lin_track=true` adds `lin_track_df` with
POT and replicate barcode trajectories at `lin_track_rec_t` intervals (default
0.1), retaining the largest `top_x` barcodes per snapshot (default 100).
Tracking includes initial/final states and both sides of bottlenecks/treatment,
independently of `inc_pot`, `full_sol` and the population recording cadence.
"""
struct ExperimentParams
    n0::Int64
    t_exp::Union{Float64, Vector{Float64}}
    tmax::Union{Float64, Vector{Float64}}
    t_Pass::Union{Float64, Vector{Float64}}
    Nseed::Union{Int64, Vector{Int64}}
    Nmax::Int64
    Nmax_exp::Int64
    Cc::Int64
    treat_ons::Vector{Float64}
    treat_offs::Vector{Float64}
    t_keep::Vector{Float64}
    Nswitch::Int64
    Aswitch::Float64
    save_at::Float64
    n_rep::Int64
    drug_treatment::Bool
    full_sol::Bool
    inc_control::Bool
    inc_pot::Bool
    lin_track::Bool
    lin_track_rec_t::Float64
    top_x::Int64
end

"""
Single-population simulation settings. ABM barcode trajectories are enabled by
`lin_track=true`, with `lin_track_rec_t=0.1` and `top_x=100` by default.
The same options can be overridden as keywords to `simulate_simple`.
"""
struct SimpleSimParams
    n0::Int64
    tmax::Float64
    Nmax::Int64
    Cc::Int64
    treat_ons::Vector{Float64}
    treat_offs::Vector{Float64}
    Nswitch::Int64
    Aswitch::Float64
    save_at::Float64
    drug_treatment::Bool
    lin_track::Bool
    lin_track_rec_t::Float64
    top_x::Int64
end

function validate_simple_params(; n0, tmax, Nmax, Cc,
                                treat_ons, treat_offs,
                                Nswitch, Aswitch,
                                save_at, drug_treatment)
    n0 isa Integer || error("n0 must be an integer.")
    n0 > 0 || error("n0 must be > 0.")

    tmax isa Real || error("tmax must be a number.")
    tmax > 0 || error("tmax must be > 0.")

    Nmax isa Integer || error("Nmax must be an integer.")
    Nmax > 0 || error("Nmax must be > 0.")

    Cc isa Integer || error("Cc must be an integer.")
    Cc > 0 || error("Cc must be > 0.")
    Nmax <= Cc || error("Nmax must be <= Cc.")

    treat_ons isa AbstractVector{<:Real} || error("treat_ons must be a vector of numbers.")
    treat_offs isa AbstractVector{<:Real} || error("treat_offs must be a vector of numbers.")
    length(treat_ons) == length(treat_offs) || error("treat_ons and treat_offs must have matching lengths.")

    validate_hybrid_switching_thresholds(Nswitch, Aswitch)

    save_at isa Real || error("save_at must be a number.")
    save_at > 0 || error("save_at must be > 0.")

    drug_treatment isa Bool || error("drug_treatment must be Bool.")

    return nothing
end

function SimpleSimParams(; n0, tmax, Nmax, Cc,
                         treat_ons=Float64[], treat_offs=Float64[],
                         Nswitch=100, Aswitch=1000.0,
                         save_at=0.5, drug_treatment=true,
                         lin_track=false, lin_track_rec_t=0.1, top_x=100)
    validate_lin_track_params(lin_track, lin_track_rec_t, top_x)
    validate_simple_params(
        n0 = n0,
        tmax = tmax,
        Nmax = Nmax,
        Cc = Cc,
        treat_ons = treat_ons,
        treat_offs = treat_offs,
        Nswitch = Nswitch,
        Aswitch = Aswitch,
        save_at = save_at,
        drug_treatment = drug_treatment
    )

    return SimpleSimParams(
        Int64(n0),
        Float64(tmax),
        Int64(Nmax),
        Int64(Cc),
        Vector{Float64}(treat_ons),
        Vector{Float64}(treat_offs),
        Int64(Nswitch),
        Float64(Aswitch),
        Float64(save_at),
        Bool(drug_treatment),
        lin_track,
        Float64(lin_track_rec_t),
        Int64(top_x)
    )
end

function validate_experiment_params(; n0, t_exp, tmax, t_Pass, Nseed, Nmax, Cc, Nmax_exp=Nmax,
                                    treat_ons, treat_offs, t_keep, Nswitch,
                                    Aswitch, save_at, n_rep, drug_treatment,
                                    full_sol)
    n0 isa Integer || error("n0 must be an integer.")
    n0 > 0 || error("n0 must be > 0.")

    (t_exp isa Real || t_exp isa AbstractVector{<:Real}) || error("t_exp must be a number or a vector of numbers.")

    (tmax isa Real || tmax isa AbstractVector{<:Real}) || error("tmax must be a number or a vector of numbers.")
    if tmax isa AbstractVector
        all(x -> x > 0.0, tmax) || error("All tmax values must be > 0.0.")
    else
        tmax > 0 || error("tmax must be > 0.")
    end

    (t_Pass isa Real || t_Pass isa AbstractVector{<:Real}) || error("t_Pass must be a number or a vector of numbers.")
    if t_Pass isa AbstractVector
        all(x -> x > 0.0, t_Pass) || error("All t_Pass values must be > 0.0. Use Float64[] for no passage events.")
    else
        t_Pass > 0.0 || error("t_Pass must be > 0.0. Use Float64[] for no passage events.")
    end

    (Nseed isa Integer || Nseed isa AbstractVector{<:Integer}) || error("Nseed must be an integer or a vector of integers.")
    if Nseed isa Integer
        Nseed > 0 || error("Nseed must be > 0.")
    else
        all(x -> x > 0, Nseed) || error("All Nseed values must be > 0.")
    end

    Nmax isa Integer || error("Nmax must be an integer.")
    Nmax > 0 || error("Nmax must be > 0.")

    Cc isa Integer || error("Cc must be an integer.")
    Cc > 0 || error("Cc must be > 0.")
    Nmax <= Cc || error("Nmax must be <= Cc.")

    Nmax_exp isa Integer || error("Nmax_exp must be an integer.")
    Nmax_exp > 0 || error("Nmax_exp must be > 0.")
    Nmax_exp <= Cc || error("Nmax_exp must be <= Cc.")

    treat_ons isa AbstractVector{<:Real} || error("treat_ons must be a vector of numbers.")
    treat_offs isa AbstractVector{<:Real} || error("treat_offs must be a vector of numbers.")
    t_keep isa AbstractVector{<:Real} || error("t_keep must be a vector of numbers.")

    validate_hybrid_switching_thresholds(Nswitch, Aswitch)

    save_at isa Real || error("save_at must be a number.")
    save_at > 0 || error("save_at must be > 0.")

    n_rep isa Integer || error("n_rep must be an integer.")
    n_rep > 0 || error("n_rep must be > 0.")

    drug_treatment isa Bool || error("drug_treatment must be Bool.")
    full_sol isa Bool || error("full_sol must be Bool.")

    return nothing
end

function ExperimentParams(; n0, t_exp, tmax, t_Pass, Nseed, Nmax, Cc, Nmax_exp=Nmax,
                          treat_ons, treat_offs, t_keep, Nswitch,
                          Aswitch=1000.0,
                          save_at=0.5, n_rep=4, drug_treatment=true,
                          full_sol=false, inc_control=false, inc_pot=false,
                          lin_track=false, lin_track_rec_t=0.1, top_x=100)
    validate_lin_track_params(lin_track, lin_track_rec_t, top_x)
    validate_experiment_params(
        n0 = n0,
        t_exp = t_exp,
        tmax = tmax,
        t_Pass = t_Pass,
        Nseed = Nseed,
        Nmax = Nmax,
        Nmax_exp = Nmax_exp,
        Cc = Cc,
        treat_ons = treat_ons,
        treat_offs = treat_offs,
        t_keep = t_keep,
        Nswitch = Nswitch,
        Aswitch = Aswitch,
        save_at = save_at,
        n_rep = n_rep,
        drug_treatment = drug_treatment,
        full_sol = full_sol
    )

    if (tmax isa AbstractVector) && !(t_Pass isa AbstractVector && isempty(t_Pass))
        error("Vector tmax is only supported when t_Pass is an empty vector (no passage events).")
    end

    tmax_out = tmax isa AbstractVector ? Vector{Float64}(tmax) : Float64(tmax)

    return ExperimentParams(
        Int64(n0),
        t_exp,
        tmax_out,
        t_Pass,
        Nseed,
        Int64(Nmax),
        Int64(Nmax_exp),
        Int64(Cc),
        Vector{Float64}(treat_ons),
        Vector{Float64}(treat_offs),
        Vector{Float64}(t_keep),
        Int64(Nswitch),
        Float64(Aswitch),
        Float64(save_at),
        Int64(n_rep),
        Bool(drug_treatment),
        Bool(full_sol),
        Bool(inc_control),
        Bool(inc_pot),
        lin_track,
        Float64(lin_track_rec_t),
        Int64(top_x)
    )
end

# Preserve positional constructors without barcode trajectory settings.
ABMSimParams(t0, tmax, Nmax, Cc, treat_ons, treat_offs, dt_save_at, R_real, t_frac, Passage, drug_effect) =
    ABMSimParams(t0, tmax, Nmax, Cc, treat_ons, treat_offs, dt_save_at, R_real, t_frac, Passage, drug_effect, nothing)

SimpleSimParams(n0, tmax, Nmax, Cc, treat_ons, treat_offs, Nswitch, Aswitch, save_at, drug_treatment) =
    SimpleSimParams(n0, tmax, Nmax, Cc, treat_ons, treat_offs, Nswitch, Aswitch, save_at, drug_treatment,
        false, 0.1, 100)

ExperimentParams(n0, t_exp, tmax, t_Pass, Nseed, Nmax, Nmax_exp, Cc, treat_ons, treat_offs,
    t_keep, Nswitch, Aswitch, save_at, n_rep, drug_treatment, full_sol, inc_control, inc_pot) =
    ExperimentParams(n0, t_exp, tmax, t_Pass, Nseed, Nmax, Nmax_exp, Cc, treat_ons, treat_offs,
        t_keep, Nswitch, Aswitch, save_at, n_rep, drug_treatment, full_sol, inc_control, inc_pot,
        false, 0.1, 100)

# Preserve the pre-InVivo positional constructors, including their conversions.
ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
    bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc,
    neutral_mut, clonal_mut, mut_rate, insta_kill, inst_kill_time, inst_kill_mode,
    inst_drug_kill_prob, inst_R_strength, neut_mut_res_prop, neut_mut_res_prop_tol, inst_kill_N) =
    ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
        bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc,
        neutral_mut, clonal_mut, mut_rate, insta_kill, inst_kill_time, inst_kill_mode,
        inst_drug_kill_prob, inst_R_strength, neut_mut_res_prop, neut_mut_res_prop_tol, inst_kill_N, false)

ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
    bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc,
    neutral_mut, clonal_mut, mut_rate, insta_kill, inst_kill_time, inst_kill_mode,
    inst_drug_kill_prob, inst_R_strength, neut_mut_res_prop, neut_mut_res_prop_tol) =
    ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
        bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc,
        neutral_mut, clonal_mut, mut_rate, insta_kill, inst_kill_time, inst_kill_mode,
        inst_drug_kill_prob, inst_R_strength, neut_mut_res_prop, neut_mut_res_prop_tol, nothing)

ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
    bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc,
    neutral_mut, clonal_mut, mut_rate) =
    ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
        bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc,
        neutral_mut, clonal_mut, mut_rate, false, nothing, "phenotype", nothing, 0.0, nothing, 0.01)

ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
    bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc) =
    ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
        bc_probs, sub_sample_cells, K, split_after_barcoding, full_pheno_bc, false, 0, 0.0)

ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
    bc_probs, sub_sample_cells, K) =
    ABMParams(Nbuff, t_frac, dt_save_at, skew_lib, use_lib_probs, bc_unif, Nbc,
        bc_probs, sub_sample_cells, K, false, false)

# Preserve the positional constructor with a shared threshold.
ExperimentParams(n0, t_exp, tmax, t_Pass, Nseed, Nmax, Cc, treat_ons, treat_offs,
    t_keep, Nswitch, Aswitch, save_at, n_rep, drug_treatment, full_sol, inc_control, inc_pot) =
    ExperimentParams(n0, t_exp, tmax, t_Pass, Nseed, Nmax, Nmax, Cc, treat_ons, treat_offs,
        t_keep, Nswitch, Aswitch, save_at, n_rep, drug_treatment, full_sol, inc_control, inc_pot)

ExperimentParams(n0, t_exp, tmax, t_Pass, Nseed, Nmax, Cc, treat_ons, treat_offs,
    t_keep, Nswitch, Aswitch, save_at, n_rep, drug_treatment, full_sol) =
    ExperimentParams(n0, t_exp, tmax, t_Pass, Nseed, Nmax, Cc, treat_ons, treat_offs,
        t_keep, Nswitch, Aswitch, save_at, n_rep, drug_treatment, full_sol, false, false)

"""ResPop biology with a fixed heritable engraftment phenotype."""
struct ResPopInVivoParams
    b::Float64
    d::Float64
    rho::Float64
    mu::Float64
    sig::Float64
    del::Float64
    al::Float64
    Dc::Float64
    k::Float64
    psi::Float64
    drug_effect::Symbol
    fEG1::Float64
    pEG::Float64
    sEG::Float64
    transition_coupling::Symbol
end

function ResPopInVivoParams(; b, d, rho = 0.0, mu, sig, del, al, Dc, k, psi,
    drug_effect = "d", fEG1, pEG, sEG, transition_coupling = :birth_coupled)
    return ResPopInVivoParams(Float64(b), Float64(d), Float64(rho), Float64(mu),
        Float64(sig), Float64(del), Float64(al), Float64(Dc), Float64(k), Float64(psi),
        normalize_respop_drug_effect(drug_effect), Float64(fEG1), Float64(pEG),
        Float64(sEG), normalize_transition_coupling(transition_coupling))
end

# The original branch's positional parameter constructor defaults to birth coupling.
ResPopInVivoParams(b, d, rho, mu, sig, del, al, Dc, k, psi, drug_effect, fEG1, pEG, sEG) =
    ResPopInVivoParams(; b, d, rho, mu, sig, del, al, Dc, k, psi, drug_effect, fEG1, pEG, sEG)

function _respop_params_from_invivo(params::ResPopInVivoParams)
    return ResPopParams(b = params.b, d = params.d, rho = params.rho, mu = params.mu,
        sig = params.sig, del = params.del, al = params.al, Dc = params.Dc, k = params.k,
        psi = params.psi, drug_effect = params.drug_effect,
        transition_coupling = params.transition_coupling)
end

function validate_model_params(params::ResPopInVivoParams)
    validate_model_params(_respop_params_from_invivo(params))
    for name in (:fEG1, :pEG, :sEG)
        value = getproperty(params, name)
        isfinite(value) && 0.0 <= value <= 1.0 || error("$(name) must be finite and between 0 and 1.")
    end
    return params
end

function validate_model_params_strict(params::ResPopInVivoParams)
    validate_model_params(params)
    params.psi >= 0.0 || error("psi must be between 0 and 1.")
    return params
end
