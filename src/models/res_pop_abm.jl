"""Resistance population agent-based (ABM) model (validates parameters on construction)."""
struct ResPop_ABM <: ABMModel
    params::ResPopParams
    abm::ABMParams
    function ResPop_ABM(params::ResPopParams, abm::ABMParams)
        validate_model_params_strict(params)
        new(params, abm)
    end
end

"""Construct a `ResPop_ABM` from parameters and ABM settings."""
ResPop_ABM(params::ResPopParams; abm::ABMParams = ABMParams()) = ResPop_ABM(params, abm)

"""Construct a `ResPop_ABM` from keyword arguments forwarded to `ResPopParams`."""
ResPop_ABM(; abm::ABMParams = ABMParams(), kwargs...) = ResPop_ABM(ResPopParams(; kwargs...), abm)

function _core_grow_kill_abm!(
    cells::DenseCells{3},
    params::ResPopParams,
    sim::ABMSimParams;
    treat::Bool = false,
    neutral_tracker::Union{Nothing, NeutralMutationTracker} = nothing,
    instant_kill::Union{Nothing, InstantKillState} = nothing
)
    @assert 0.0 <= sim.t_frac <= 1.0 "t_frac must be between 0 and 1."
    @assert sim.R_real in ["b", "d", "l"] "R_real can only take 'b', 'd' or 'l' as a value."
    @assert sim.drug_effect in RESPOP_DRUG_EFFECTS "Invalid drug effect."
    instant_kill !== nothing && treat && throw(ArgumentError("Instantaneous and concentration treatment cannot both be enabled."))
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
    Rvec = Int64[phen_counts.Rcount]
    Evec = Int64[phen_counts.Ecount]
    Pvec = Int64[sim.Passage]

    # Population observations use the unchanged pre-event state on a fixed grid.
    # Mandatory endpoint and cap records retain the exact stopping time.
    function record_population!(time)
        if tvec[end] == time && Nvec[end] == length(cells) && Svec[end] == phen_counts.Scount && Rvec[end] == phen_counts.Rcount && Evec[end] == phen_counts.Ecount
            return nothing
        end
        push!(Nvec, length(cells))
        push!(tvec, time)
        push!(Svec, phen_counts.Scount)
        push!(Rvec, phen_counts.Rcount)
        push!(Evec, phen_counts.Ecount)
        push!(Pvec, sim.Passage)
        nothing
    end

    if Nt > 0 && (_instant_kill_due(instant_kill, t, t) || _instant_population_due(instant_kill, Nt))
        Nt = _record_instant_kill!(cells, phen_counts, instant_kill, sim, Nvec, tvec, Svec, Rvec, Evec, Pvec; time = t)
    end
    if Nt == 0 || Nt >= sim.Nmax || t >= sim.tmax
        return _lin_track_end!(sim, cells, t, GrowOut(Nvec, tvec, Svec, Rvec, Evec, Pvec, t))
    end

    # Phenotype birth/death coefficients retain the original fitness and drug
    # equations. They change only at exposure boundaries; density changes per event.
    function phenotype_rates(drug, gamma)
        lam = params.b - params.d
        bS, dS = params.b, params.d
        bE, dE = params.b, params.d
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
                dE += protected
            elseif de == :b
                bS -= drug
                bR -= protected
                bE -= protected
            else
                bS -= drug
                bR -= protected
                bE -= protected
                if bS < 0.0
                    dS -= bS
                    bS = 0.0
                end
                if bR < 0.0
                    dR -= bR
                    bR = 0.0
                end
                if bE < 0.0
                    dE -= bE
                    bE = 0.0
                end
            end
        end
        return bS, dS, bR, dR, bE, dE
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
        bS, dS, bR, dR, bE, dE = rates
        activities = (phen_counts.Scount * bS * density_factor,
            phen_counts.Scount * dS * density_factor,
            phen_counts.Rcount * bR * density_factor,
            phen_counts.Rcount * dR * density_factor,
            phen_counts.Ecount * bE * density_factor,
            phen_counts.Ecount * dE * density_factor,
            independent ? phen_counts.Scount * params.mu : 0.0,
            independent ? phen_counts.Rcount * params.sig : 0.0,
            independent && treat ? phen_counts.Rcount * params.al * clamp(gamma, 0.0, 1.0) : 0.0)
        total = sum(activities)
        isfinite(total) && all(a -> isfinite(a) && a >= 0.0, activities) || error("Invalid ABM event activity.")
        proposed = total > 0.0 ? t - log(rand()) / total : Inf
        boundary = exposure.stops[level]
        kill_time = _instant_kill_due(instant_kill, t, sim.tmax) ? instant_kill.settings.inst_kill_time : Inf
        stop = min(proposed, boundary, kill_time, sim.tmax)
        _lin_track_until!(sim.lin_tracker, cells, stop, sim.Passage)
        while next_record <= stop
            record_population!(next_record)
            next_record += cadence
        end
        t = stop
        if t == kill_time
            Nt = _record_instant_kill!(cells, phen_counts, instant_kill, sim, Nvec, tvec, Svec, Rvec, Evec, Pvec; time = t)
            continue
        end
        t >= sim.tmax && break
        if proposed >= boundary
            level += 1
            rates = phenotype_rates(exposure.drug[level], exposure.resistance[level])
            continue
        end

        # Select one accepted event, then a uniform cell from its source block.
        event = _abm_choose_event(activities, total)
        if event <= 6
            group = div(event + 1, 2)
            cell_pos = rand(_dense_start(cells, group):_dense_end(cells, group))
            if isodd(event)
                birth_mutate_event!(cells, cell_pos,
                    independent ? 0.0 : params.mu, independent ? 0.0 : params.sig,
                    independent || !treat ? 0.0 : params.al * gamma, phen_counts; neutral_tracker)
            else
                death_event!(cells, cell_pos, phen_counts)
            end
        else
            group = event == 7 ? 1 : 2
            cell_pos = rand(_dense_start(cells, group):_dense_end(cells, group))
            if event == 7
                respop_S_to_R_transition_event!(cells, cell_pos, phen_counts)
            elseif event == 8
                respop_R_to_S_transition_event!(cells, cell_pos, phen_counts)
            else
                respop_R_to_E_transition_event!(cells, cell_pos, phen_counts)
            end
        end
        Nt = length(cells)
        if _instant_population_due(instant_kill, Nt)
            Nt = _record_instant_kill!(cells, phen_counts, instant_kill, sim, Nvec, tvec, Svec, Rvec, Evec, Pvec; time = t)
        end
        if sim.t_frac == 0.0 || Nt == 0 || Nt >= sim.Nmax
            record_population!(t)
        end
        Nt >= sim.Nmax && break
    end
    record_population!(t)
    return _lin_track_end!(sim, cells, t, GrowOut(Nvec, tvec, Svec, Rvec, Evec, Pvec, t))
end

function run_model_core_abm(model::ResPop_ABM, state::ResPopABMState, sim::ABMSimParams;
    treat::Bool = false, neutral_tracker = _neutral_tracker(model.abm, state.cells),
    instant_kill::Union{Nothing, InstantKillState} = nothing)
    return _core_grow_kill_abm!(state.cells, model.params, sim; treat = treat, neutral_tracker = neutral_tracker, instant_kill = instant_kill)
end

function grow_kill_lin_kmc!(cells::DenseCells{3},
    b::Float64, d::Float64,
    mu::Float64, sig::Float64, del::Float64, al::Float64,
    Dc::Float64, k::Float64, psi::Float64,
    t0::Float64, tmax::Float64, Nmax::Int64, Cc::Int64,
    treat_ons::Vector{Float64}, treat_offs::Vector{Float64}, dt_save_at::Float64;
    R_real::String = "l", t_frac::Float64 = 0.050, treat::Bool = false,
    Passage::Int64 = 1,
    drug_effect::Union{String, Symbol} = :d,
    transition_coupling::Union{String, Symbol} = :birth_coupled)

    model = ResPop_ABM(ResPopParams(
        b = b, d = d, mu = mu, sig = sig, del = del, al = al,
        Dc = Dc, k = k, psi = psi, drug_effect = drug_effect,
        transition_coupling = transition_coupling
    ))

    sim = ABMSimParams(
        t0 = t0, tmax = tmax, Nmax = Nmax, Cc = Cc,
        treat_ons = treat_ons, treat_offs = treat_offs, dt_save_at = dt_save_at,
        R_real = R_real, t_frac = t_frac, Passage = Passage, drug_effect = drug_effect
    )

    state = ResPopABMState(cells)
    return run_model_core_abm(model, state, sim; treat = treat)
end


