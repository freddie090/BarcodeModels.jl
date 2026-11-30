"""Resistance + damage population agent-based (ABM) model."""
struct ResDmg_ABM <: ABMModel
    params::ResDmgParams
    abm::ABMParams
    function ResDmg_ABM(params::ResDmgParams, abm::ABMParams)
        validate_model_params_strict(params)
        abm.insta_kill && throw(ArgumentError("Instantaneous killing is supported only by ResPop ABM and EvBC."))
        new(params, abm)
    end
end

"""Construct a `ResDmg_ABM` from parameters and ABM settings."""
ResDmg_ABM(params::ResDmgParams; abm::ABMParams = ABMParams()) = ResDmg_ABM(params, abm)

"""Construct a `ResDmg_ABM` from keyword arguments forwarded to `ResDmgParams`."""
ResDmg_ABM(; abm::ABMParams = ABMParams(), kwargs...) = ResDmg_ABM(ResDmgParams(; kwargs...), abm)

function _core_grow_kill_abm!(
    cells::DenseCells{4},
    params::ResDmgParams,
    sim::ABMSimParams;
    treat::Bool = false,
    neutral_tracker::Union{Nothing, NeutralMutationTracker} = nothing
)
    @assert 0.0 <= sim.t_frac <= 1.0 "t_frac must be between 0 and 1."
    @assert sim.R_real in ["b", "d", "l"] "R_real can only take 'b', 'd' or 'l' as a value."
    @assert sim.drug_effect in RESDMG_DRUG_EFFECTS "Invalid drug effect."
    independent = params.transition_coupling === :independent_rate
    de = sim.drug_effect
    validate_resistant_birth_drug_effect(params, sim.R_real; drug_effect = de)

    t = sim.t0
    phen_counts = cells.counts
    Nt = length(cells)
    _lin_track_start!(sim, cells)
    Nvec = Int64[Nt]
    tvec = Float64[t]
    Svec = Int64[phen_counts.Scount]
    DSvec = Int64[phen_counts.DScount]
    DRvec = Int64[phen_counts.DRcount]
    Rvec = Int64[phen_counts.Rcount]
    Pvec = Int64[sim.Passage]

    # Population observations use the unchanged pre-event state on a fixed grid.
    # Mandatory endpoint and cap records retain the exact stopping time.
    function record_population!(time)
        if tvec[end] == time && Nvec[end] == length(cells) && Svec[end] == phen_counts.Scount && DSvec[end] == phen_counts.DScount && DRvec[end] == phen_counts.DRcount && Rvec[end] == phen_counts.Rcount
            return nothing
        end
        push!(Nvec, length(cells))
        push!(tvec, time)
        push!(Svec, phen_counts.Scount)
        push!(DSvec, phen_counts.DScount)
        push!(DRvec, phen_counts.DRcount)
        push!(Rvec, phen_counts.Rcount)
        push!(Pvec, sim.Passage)
        nothing
    end

    if Nt == 0 || Nt >= sim.Nmax || t >= sim.tmax
        return _lin_track_end!(sim, cells, t, ResDmgGrowOut(Nvec, tvec, Svec, DSvec, DRvec, Rvec, Pvec, t))
    end

    # Undamaged S/R keep their explicit fitness and drug equations. Damaged
    # cells cannot divide, and their d + Dc mortality persists after withdrawal.
    function phenotype_rates(drug, gamma)
        lam = params.b - params.d
        bS, dS = params.b, params.d
        bR, dR = if params.del > 0.0
            sim.R_real == "b" ? (max(params.b - lam * params.del, 0.0), params.d) :
            sim.R_real == "d" ? (params.b, max(params.d + lam * params.del, 0.0)) :
            (max(params.b * (1 - params.del), 0.0), max(params.d * (1 - params.del), 0.0))
        else
            (params.b, params.d)
        end
        if treat
            protected = drug * (1 - params.psi)
            if de == :d
                dS += drug
                dR += protected
            elseif de == :b
                bS -= drug
                bR -= protected
            else
                bS -= drug
                bR -= protected
                if bS < 0.0
                    dS -= bS
                    bS = 0.0
                end
                if bR < 0.0
                    dR -= bR
                    bR = 0.0
                end
            end
        end
        omeS = treat ? params.ome * gamma : 0.0
        omeR = treat ? params.ome * (1 - params.psi) * gamma : 0.0
        return bS, dS, bR, dR, params.d + params.Dc, omeS, omeR
    end

    exposure = _abm_exposure(sim, params, treat)
    level = 1
    rates = phenotype_rates(exposure.drug[level], exposure.resistance[level])
    cadence = sim.tmax * sim.t_frac
    next_record = sim.t_frac > 0.0 ? t + cadence : Inf

    while t < sim.tmax && Nt > 0
        # Total activities combine current phenotype counts with per-cell rates.
        # Independent conversions, damage and repair have no density multiplier.
        density_factor = max(1 - Nt / sim.Cc, 0.0)
        gamma = exposure.resistance[level]
        bS, dS, bR, dR, dD, omeS, omeR = rates
        activities = (phen_counts.Scount * bS * density_factor,
            phen_counts.Scount * dS * density_factor,
            phen_counts.Rcount * bR * density_factor,
            phen_counts.Rcount * dR * density_factor,
            phen_counts.DScount * dD * density_factor,
            phen_counts.DRcount * dD * density_factor,
            phen_counts.DScount * params.zet_S,
            phen_counts.DRcount * params.zet_R,
            phen_counts.Scount * omeS,
            phen_counts.Rcount * omeR,
            independent ? phen_counts.Scount * params.mu : 0.0,
            independent ? phen_counts.Rcount * params.sig : 0.0)
        total = sum(activities)
        isfinite(total) && all(a -> isfinite(a) && a >= 0.0, activities) || error("Invalid ABM event activity.")
        proposed = total > 0.0 ? t - log(rand()) / total : Inf
        boundary = exposure.stops[level]
        stop = min(proposed, boundary, sim.tmax)
        _lin_track_until!(sim.lin_tracker, cells, stop, sim.Passage)
        while next_record <= stop
            record_population!(next_record)
            next_record += cadence
        end
        t = stop
        t >= sim.tmax && break
        if proposed >= boundary
            level += 1
            rates = phenotype_rates(exposure.drug[level], exposure.resistance[level])
            continue
        end

        # Select one accepted event, then a uniform cell from its source block.
        event = _abm_choose_event(activities, total)
        group = event in (1, 2, 9, 11) ? 1 : event in (3, 4, 10, 12) ? 4 : event in (5, 7) ? 2 : 3
        cell_pos = rand(_dense_start(cells, group):_dense_end(cells, group))
        if event in (1, 3)
            resdmg_birth_mutate_event!(cells, cell_pos,
                independent ? 0.0 : params.mu, independent ? 0.0 : params.sig, phen_counts; neutral_tracker)
        elseif event in (2, 4, 5, 6)
            resdmg_death_event!(cells, cell_pos, phen_counts)
        elseif event in (7, 8)
            resdmg_repair_event!(cells, cell_pos, phen_counts)
        elseif event in (9, 10)
            resdmg_damage_event!(cells, cell_pos, phen_counts)
        elseif event == 11
            resdmg_S_to_R_transition_event!(cells, cell_pos, phen_counts)
        else
            resdmg_R_to_S_transition_event!(cells, cell_pos, phen_counts)
        end
        Nt = length(cells)
        if sim.t_frac == 0.0 || Nt == 0 || Nt >= sim.Nmax
            record_population!(t)
        end
        Nt >= sim.Nmax && break
    end
    record_population!(t)
    return _lin_track_end!(sim, cells, t, ResDmgGrowOut(Nvec, tvec, Svec, DSvec, DRvec, Rvec, Pvec, t))
end

function run_model_core_abm(model::ResDmg_ABM, state::ResDmgABMState, sim::ABMSimParams;
    treat::Bool = false, neutral_tracker = _neutral_tracker(model.abm, state.cells))
    return _core_grow_kill_abm!(state.cells, model.params, sim; treat = treat, neutral_tracker = neutral_tracker)
end

function grow_kill_lin_kmc!(cells::DenseCells{4},
    b::Float64, d::Float64,
    mu::Float64, sig::Float64, del::Float64,
    ome::Float64, zet_S::Float64, zet_R::Float64,
    Dc::Float64, k::Float64, psi::Float64,
    t0::Float64, tmax::Float64, Nmax::Int64, Cc::Int64,
    treat_ons::Vector{Float64}, treat_offs::Vector{Float64}, dt_save_at::Float64;
    R_real::String = "l", t_frac::Float64 = 0.050, treat::Bool = false,
    Passage::Int64 = 1,
    drug_effect::Union{String, Symbol} = :d,
    transition_coupling::Union{String, Symbol} = :birth_coupled)

    model = ResDmg_ABM(ResDmgParams(
        b = b, d = d, mu = mu, sig = sig, del = del,
        ome = ome, zet_S = zet_S, zet_R = zet_R,
        Dc = Dc, k = k, psi = psi, drug_effect = drug_effect,
        transition_coupling = transition_coupling
    ))

    sim = ABMSimParams(
        t0 = t0, tmax = tmax, Nmax = Nmax, Cc = Cc,
        treat_ons = treat_ons, treat_offs = treat_offs, dt_save_at = dt_save_at,
        R_real = R_real, t_frac = t_frac, Passage = Passage, drug_effect = drug_effect
    )

    state = ResDmgABMState(cells)
    return run_model_core_abm(model, state, sim; treat = treat)
end
