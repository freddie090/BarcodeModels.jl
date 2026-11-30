"""Resistance population in vivo ABM model with engraftment phenotype parameters."""
struct ResPopInVivo_ABM <: ABMModel
    params::ResPopInVivoParams
    abm::ABMParams
    function ResPopInVivo_ABM(params::ResPopInVivoParams, abm::ABMParams)
        abm.neutral_mut && throw(ArgumentError("neutral_mut is not supported by InVivo simulations."))
        validate_model_params_strict(params)
        abm.insta_kill && throw(ArgumentError("Instantaneous killing is supported only by ResPop ABM and EvBC."))
        new(params, abm)
    end
end

ResPopInVivo_ABM(params::ResPopInVivoParams; abm::ABMParams = ABMParams()) = ResPopInVivo_ABM(params, abm)
ResPopInVivo_ABM(; abm::ABMParams = ABMParams(), kwargs...) = ResPopInVivo_ABM(ResPopInVivoParams(; kwargs...), abm)

# The six named blocks encode both phenotype and inherited EG membership.
const InVivoCancerCell = DenseCell{6}

mutable struct ResPopInVivoCounts
    S_EG0::Int64
    S_EG1::Int64
    R_EG0::Int64
    R_EG1::Int64
    E_EG0::Int64
    E_EG1::Int64
end

mutable struct ResPopInVivoABMState{C<:DenseCells{6}}
    cells::C
end

make_dead_cell_invivo() = nothing

@inline function _phenotype_count(counts::ResPopInVivoCounts, g::Int)
    g == 1 && return counts.S_EG0
    g == 2 && return counts.S_EG1
    g == 3 && return counts.R_EG0
    g == 4 && return counts.R_EG1
    g == 5 && return counts.E_EG0
    g == 6 && return counts.E_EG1
    throw(BoundsError(counts, g))
end

@inline function _set_phenotype_count!(counts::ResPopInVivoCounts, g::Int, n::Int)
    g == 1 && return (counts.S_EG0 = n)
    g == 2 && return (counts.S_EG1 = n)
    g == 3 && return (counts.R_EG0 = n)
    g == 4 && return (counts.R_EG1 = n)
    g == 5 && return (counts.E_EG0 = n)
    g == 6 && return (counts.E_EG1 = n)
    throw(BoundsError(counts, g))
end

mutable struct ResPopInVivoGrowOut
    Nvec::Vector{Int64}
    tvec::Vector{Float64}
    Svec::Vector{Int64}
    Rvec::Vector{Int64}
    Evec::Vector{Int64}
    Pvec::Vector{Int64}
    fin_t::Float64
    S_EG0_vec::Vector{Int64}
    S_EG1_vec::Vector{Int64}
    R_EG0_vec::Vector{Int64}
    R_EG1_vec::Vector{Int64}
    E_EG0_vec::Vector{Int64}
    E_EG1_vec::Vector{Int64}
end

function _invivo_abm_pheno_eg_counts(cells::DenseCells{6})
    c = cells.counts
    return c.S_EG0, c.S_EG1, c.R_EG0, c.R_EG1, c.E_EG0, c.E_EG1
end

function seed_invivo_cells(N::Int64, rho::Float64, fEG1::Float64, Nbuff::Int64;
    skew_lib::Bool = false, use_lib_probs::Bool = false, bc_unif::Float64 = 0.0,
    Nbc::Int64 = 0, bc_probs = Float64[])
    nR = round(Int, rho * N)
    nEG1 = clamp(round(Int, fEG1 * N), 0, N)
    # Independently choosing fixed-size R and EG sets gives this hypergeometric
    # intersection, preserving the original joint initial-state distribution.
    nR_EG1 = N == 0 ? 0 : rand(Hypergeometric(nR, N - nR, nEG1))
    nS_EG1 = nEG1 - nR_EG1
    counts = ResPopInVivoCounts(N - nR - nS_EG1, nS_EG1, nR - nR_EG1, nR_EG1, 0, 0)
    cells = DenseCells{6, ResPopInVivoCounts}(Vector{Float64}(undef, max(N, Nbuff)), counts, nothing, nothing)
    barcodes = _sample_initial_barcodes(N; skew_lib, use_lib_probs, bc_unif, Nbc, bc_probs)
    copyto!(cells.barcode, 1, barcodes, 1, N)
    for i in N:-1:2
        j = rand(1:i)
        cells.barcode[i], cells.barcode[j] = cells.barcode[j], cells.barcode[i]
    end
    return cells
end

function birth_mutate_event_invivo!(cells::DenseCells{6}, cell_pos::Int64,
    mu::Float64, sig::Float64, al::Float64, phen_counts)
    length(cells) < length(cells.barcode) || error("ABM core loop has no available birth slots; increase Nbuff.")
    mother = cells[cell_pos]
    phenotype = div(mother.group + 1, 2)
    outcome = rand()
    daughter = phenotype
    if phenotype == 1 && outcome < mu
        daughter = 2
    elseif phenotype == 2
        daughter = outcome < sig ? 1 : outcome < sig + al ? 3 : 2
    end
    # A daughter keeps its mother's EG state even when its phenotype changes.
    group = 2 * (daughter - 1) + (mother.EG ? 2 : 1)
    _dense_insert!(cells, group, DenseCell{6}(mother.barcode, group, nothing, 0))
    nothing
end

function _core_grow_kill_abm_invivo!(
    cells::DenseCells{6}, params::ResPopInVivoParams, sim::ABMSimParams;
    treat::Bool = false)
    @assert 0.0 <= sim.t_frac <= 1.0 "t_frac must be between 0 and 1."
    @assert sim.drug_effect in RESPOP_DRUG_EFFECTS "Invalid drug effect."
    @assert sim.R_real in ["b", "d", "l"] "Invalid R_real."
    independent = params.transition_coupling === :independent_rate
    de = sim.drug_effect
    validate_resistant_birth_drug_effect(params, sim.R_real; drug_effect = de)

    t = sim.t0
    c = cells.counts
    Nt = length(cells)
    _lin_track_start!(sim, cells)
    Nvec, tvec = Int64[Nt], Float64[t]
    Svec = Int64[c.S_EG0 + c.S_EG1]
    Rvec = Int64[c.R_EG0 + c.R_EG1]
    Evec = Int64[c.E_EG0 + c.E_EG1]
    Pvec = Int64[sim.Passage]
    S_EG0_vec = Int64[c.S_EG0]
    S_EG1_vec = Int64[c.S_EG1]
    R_EG0_vec = Int64[c.R_EG0]
    R_EG1_vec = Int64[c.R_EG1]
    E_EG0_vec = Int64[c.E_EG0]
    E_EG1_vec = Int64[c.E_EG1]

    function record_population!(time)
        tvec[end] == time && Nvec[end] == length(cells) && return nothing
        push!(Nvec, length(cells))
        push!(tvec, time)
        push!(Svec, c.S_EG0 + c.S_EG1)
        push!(Rvec, c.R_EG0 + c.R_EG1)
        push!(Evec, c.E_EG0 + c.E_EG1)
        push!(Pvec, sim.Passage)
        push!(S_EG0_vec, c.S_EG0)
        push!(S_EG1_vec, c.S_EG1)
        push!(R_EG0_vec, c.R_EG0)
        push!(R_EG1_vec, c.R_EG1)
        push!(E_EG0_vec, c.E_EG0)
        push!(E_EG1_vec, c.E_EG1)
        nothing
    end

    function output(time)
        ResPopInVivoGrowOut(Nvec, tvec, Svec, Rvec, Evec, Pvec, time,
            S_EG0_vec, S_EG1_vec, R_EG0_vec, R_EG1_vec, E_EG0_vec, E_EG1_vec)
    end
    if Nt == 0 || Nt >= sim.Nmax || t >= sim.tmax
        return _lin_track_end!(sim, cells, t, output(t))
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
        density_factor = max(1 - Nt / sim.Cc, 0.0)
        gamma = exposure.resistance[level]
        bS, dS, bR, dR, bE, dE = rates
        # EG affects engraftment, not these within-host phenotype coefficients.
        # Each EG block has its own source count and preserves inherited EG.
        activities = (
            c.S_EG0 * bS * density_factor,
            c.S_EG0 * dS * density_factor,
            c.R_EG0 * bR * density_factor,
            c.R_EG0 * dR * density_factor,
            c.E_EG0 * bE * density_factor,
            c.E_EG0 * dE * density_factor,
            independent ? c.S_EG0 * params.mu : 0.0,
            independent ? c.R_EG0 * params.sig : 0.0,
            independent && treat ? c.R_EG0 * params.al * clamp(gamma, 0.0, 1.0) : 0.0,
            c.S_EG1 * bS * density_factor,
            c.S_EG1 * dS * density_factor,
            c.R_EG1 * bR * density_factor,
            c.R_EG1 * dR * density_factor,
            c.E_EG1 * bE * density_factor,
            c.E_EG1 * dE * density_factor,
            independent ? c.S_EG1 * params.mu : 0.0,
            independent ? c.R_EG1 * params.sig : 0.0,
            independent && treat ? c.R_EG1 * params.al * clamp(gamma, 0.0, 1.0) : 0.0,
        )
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

        # Each EG stratum has S/R/E birth and death channels, followed by the
        # three independent conversions. Paired block indices retain EG identity.
        event = _abm_choose_event(activities, total)
        eg = event > 9 ? 1 : 0
        channel = event - 9 * eg
        phenotype = channel <= 6 ? div(channel + 1, 2) : channel == 7 ? 1 : 2
        group = 2 * (phenotype - 1) + eg + 1
        cell_pos = rand(_dense_start(cells, group):_dense_end(cells, group))
        if channel <= 6
            if isodd(channel)
                birth_mutate_event_invivo!(cells, cell_pos,
                    independent ? 0.0 : params.mu, independent ? 0.0 : params.sig,
                    independent || !treat ? 0.0 : params.al * gamma, c)
            else
                _dense_delete!(cells, group, cell_pos)
            end
        else
            target = channel == 7 ? 3 + eg : channel == 8 ? 1 + eg : 5 + eg
            _dense_convert!(cells, group, target, cell_pos)
        end
        Nt = length(cells)
        if sim.t_frac == 0.0 || Nt == 0 || Nt >= sim.Nmax
            record_population!(t)
        end
        Nt >= sim.Nmax && break
    end
    record_population!(t)
    return _lin_track_end!(sim, cells, t, output(t))
end

function run_model_core_abm(model::ResPopInVivo_ABM, state::ResPopInVivoABMState, sim::ABMSimParams; treat::Bool = false)
    return _core_grow_kill_abm_invivo!(state.cells, model.params, sim; treat = treat)
end

"""Assign an InVivo cell phenotype by uniformly sampled observed barcode identities."""
function _assign_invivo_phenotype_by_barcode!(cells::DenseCells{6}, field::Symbol, fraction::Float64)
    field in (:R, :EG) || error("Only R and EG can be assigned by barcode.")
    barcodes = unique(view(cells.barcode, 1:length(cells)))
    n = round(Int, fraction * length(barcodes))
    selected = Set(n == 0 ? Float64[] : sample(barcodes, n, replace = false))
    # Barcode-level reassignment is a one-off setup operation. Rebuild groups
    # while keeping the other inherited phenotype property unchanged.
    result = _empty_dense_like(cells, length(cells.barcode))
    for cell in cells
        resistant = field == :R ? cell.barcode in selected : cell.R
        eg = field == :EG ? cell.barcode in selected : cell.EG
        phenotype = cell.E ? 3 : resistant ? 2 : 1
        group = 2 * (phenotype - 1) + (eg ? 2 : 1)
        _dense_insert!(result, group, DenseCell{6}(cell.barcode, group, nothing, 0))
    end
    cells.barcode = result.barcode
    cells.counts = result.counts
    nothing
end

"""Thin living EG-tagged cells independently, preserving all six phenotype blocks."""
function engraftment_selection(cells::DenseCells{6}, pEG::Real, sEG::Real)
    _validate_engraftment_probabilities(pEG, sEG)
    selected = copy(cells)
    _dense_filter!(selected) do cell
        rand() < (cell.EG ? pEG : pEG * (1 - sEG))
    end
    c = selected.counts
    nEG1 = c.S_EG1 + c.R_EG1 + c.E_EG1
    return selected, Dict("N_engraft" => length(selected),
        "nEG0_engraft" => length(selected) - nEG1, "nEG1_engraft" => nEG1)
end
