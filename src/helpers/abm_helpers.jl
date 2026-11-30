function drug_treat_concs(tmax::Float64, k::Float64, Dc::Float64,
    treat_ons::Vector{Float64}, treat_offs::Vector{Float64}, dt_save_at::Float64)

    # Discrete callbacks do not apply the initial-time onset; initialise its slope.
    p = [Dc, (0.0 in treat_ons && !(0.0 in treat_offs)) ? k : 0.0]
    u0 = [0.0, 0.0]
    tspan = (0.0, tmax)

    function ode_fxn!(du, u, p, t)
        Dc_local, kp = p
        du[1] = kp
        du[2] = kp * Dc_local
    end

    prob = ODEProblem(ode_fxn!, u0, tspan, p)

    condition1(u, t, integrator) = any(ton -> isapprox(t, ton; atol = 1e-10), treat_ons)
    affect1!(integrator) = (integrator.p[2] = k)

    condition2(u, t, integrator) = any(toff -> isapprox(t, toff; atol = 1e-10), treat_offs)
    affect2!(integrator) = (integrator.p[2] = -k)

    condition3a(u, t, integrator) = integrator.p[2] > 0.0 ? (u[1] - 1.0) : 1.0
    function affect3a!(integrator)
        integrator.u[1] = 1.0
        integrator.u[2] = integrator.p[1]
        integrator.p[2] = 0.0
    end

    condition3b(u, t, integrator) = integrator.p[2] < 0.0 ? u[1] : 1.0
    function affect3b!(integrator)
        integrator.u[1] = 0.0
        integrator.u[2] = 0.0
        integrator.p[2] = 0.0
    end

    cb1 = DiscreteCallback(condition1, affect1!, save_positions = (false, true))
    cb2 = DiscreteCallback(condition2, affect2!, save_positions = (false, true))
    cb3a = ContinuousCallback(condition3a, affect3a!, save_positions = (false, true))
    cb3b = ContinuousCallback(condition3b, affect3b!, save_positions = (false, true))

    cbs = CallbackSet(cb1, cb2, cb3a, cb3b)

    save_times = collect(0.0:dt_save_at:tmax)
    filter_times_in_span(times) = sort(unique(filter(t -> (t >= 0.0 && t <= tmax), times)))
    event_times = vcat(filter_times_in_span(treat_ons), filter_times_in_span(treat_offs))
    tstops = isempty(event_times) ? save_times : sort(unique(vcat(save_times, event_times)))

    sol = solve(prob, OrdinaryDiffEqRosenbrock.Rodas5(), callback = cbs, tstops = tstops)

    return Dict(
        "t" => sol.t,
        "dconc" => map(x -> x[1] * Dc, sol.u),
        "rconc" => map(x -> x[1], sol.u)
    )
end

curr_dc(curr_t::Float64, drug_concs::Dict) = drug_concs["dconc"][find_closest(curr_t, drug_concs["t"])]
curr_rc(curr_t::Float64, drug_concs::Dict) = drug_concs["rconc"][find_closest(curr_t, drug_concs["t"])]

function generate_probabilities(X::Vector, prob_unif::Float64)
    n = length(X)
    if prob_unif == 0.0
        return vcat([1.0], zeros(n - 1))
    end
    prob_unif_vector = fill(prob_unif, n)
    return rand(Dirichlet(prob_unif_vector))
end

"""Sample initial ABM barcode identities using the selected library settings."""
function _sample_initial_barcodes(N::Int64;
    skew_lib::Bool = false, use_lib_probs::Bool = false, bc_unif::Float64 = 0.0,
    Nbc::Int64 = 0, bc_probs = Float64[])

    if use_lib_probs
        bc_probs_vec = Vector{Float64}(bc_probs)
        samp_bcs = rand(Categorical(bc_probs_vec), N)
    elseif skew_lib
        bcs = collect(1:Nbc)
        bc_probs = generate_probabilities(bcs, bc_unif)
        samp_bcs = bcs[rand(Categorical(bc_probs), N)]
    else
        samp_bcs = collect(1:N)
    end

    return samp_bcs
end

function find_first_dead_index(cell_arr)::Int
    for i in 1:length(cell_arr)
        if !cell_arr[i].alive
            return i
        end
    end
    return 0
end

function order_cells!(cell_arr, make_dead_cell::Function)
    alive_index = 1
    dead_index = length(cell_arr)

    while alive_index < dead_index
        if cell_arr[alive_index].alive
            alive_index += 1
        else
            cell_arr[alive_index], cell_arr[dead_index] = cell_arr[dead_index], cell_arr[alive_index]
            dead_index -= 1
        end
    end

    for i in alive_index:dead_index
        if !cell_arr[i].alive
            cell_arr[i] = make_dead_cell()
        end
    end
end

function n_alive(cell_arr)::Int
    count = 0
    for cell in cell_arr
        count += cell.alive ? 1 : 0
    end
    return count
end

live_positions(cells) = UInt8[cell.alive ? 1 : 0 for cell in cells]
dead_positions(cells) = UInt8[cell.alive ? 0 : 1 for cell in cells]
alive_cells(cells) = filter(cell -> cell.alive, cells)

"""One main-replicate instantaneous treatment and its observed outcome."""
mutable struct InstantKillState
    settings::ABMParams
    applied::Bool
    mutation_id::Union{Missing, Int64}
    carrier_fraction::Union{Missing, Float64}
    N_before::Union{Missing, Int64}
    N_killed::Union{Missing, Int64}
    N_after::Union{Missing, Int64}
    alive_at_Tx::Union{Nothing, Set{Int64}}
    alive_post_Tx::Union{Nothing, Set{Int64}}
    time::Union{Missing, Float64}
    pre_treatment_mutations::Union{Nothing, DataFrame}
    pheno_at_Tx::Union{Nothing, Dict{Int64, String}}
end

InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after,
    alive_at_Tx, alive_post_Tx, time, pre_treatment_mutations) =
    InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after,
        alive_at_Tx, alive_post_Tx, time, pre_treatment_mutations, nothing)

InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after,
    alive_at_Tx, alive_post_Tx, time) =
    InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after,
        alive_at_Tx, alive_post_Tx, time, nothing)

InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after,
    alive_at_Tx, alive_post_Tx) =
    InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after,
        alive_at_Tx, alive_post_Tx, missing)

InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after) =
    InstantKillState(settings, applied, mutation_id, carrier_fraction, N_before, N_killed, N_after,
        nothing, nothing)

# Standard ABM cells carry no lineage IDs and allocate no snapshot sets.
_instant_kill_lineage_ids(cells) = nothing
_lineage_phenotypes(cells) = nothing

_instant_kill_state(abm::ABMParams, drug_treatment::Bool = true) = drug_treatment && abm.insta_kill ?
    InstantKillState(abm, false, missing, missing, missing, missing, missing) : nothing

_instant_kill_due(::Nothing, start_t, end_t) = false
function _instant_kill_due(event::InstantKillState, start_t, end_t)
    event.applied && return false
    _instant_population_trigger(event.settings) && return false
    time = event.settings.inst_kill_time
    time < start_t && error("Instantaneous killing time $(time) was missed before core restart at $(start_t).")
    return time <= end_t
end

_instant_population_trigger(abm::ABMParams) = abm.inst_kill_N !== nothing && abm.inst_kill_N > 0
_instant_population_due(::Nothing, N) = false
_instant_population_due(event::InstantKillState, N) =
    !event.applied && _instant_population_trigger(event.settings) && N >= event.settings.inst_kill_N

function _validate_instant_kill_run(abm::ABMParams, drug_treatment::Bool, horizons)
    drug_treatment && abm.insta_kill || return nothing
    _instant_population_trigger(abm) && return nothing
    all(t -> abm.inst_kill_time <= t, horizons) ||
        throw(ArgumentError("inst_kill_time must lie within every main replicate's simulation horizon."))
    return nothing
end

"""Select the closest eligible live-cell carrier fraction, with random ties."""
function _instant_resistance_mutation(cells, abm::ABMParams)
    counts = Dict{Int64, Int64}()
    N = 0
    for cell in cells
        cell.alive || continue
        N += 1
        cell.muts === nothing && error("Mutation-based killing requires neutral mutations on every live cell.")
        for id in cell.muts
            counts[id] = get(counts, id, Int64(0)) + 1
        end
    end
    ids = sort!(collect(keys(counts)))
    fractions = [counts[id] / N for id in ids]
    distances = abs.(fractions .- abm.neut_mut_res_prop)
    # Allow floating-point roundoff at inclusive boundaries and equal-distance ties.
    roundoff = 4eps(Float64)
    eligible = findall(d -> d <= abm.neut_mut_res_prop_tol ||
        isapprox(d, abm.neut_mut_res_prop_tol; atol = roundoff, rtol = 0), distances)
    if isempty(eligible)
        available = isempty(fractions) ? "no observed mutations" : "$(minimum(fractions)) to $(maximum(fractions))"
        throw(ArgumentError("No mutation matches target $(abm.neut_mut_res_prop) +/- $(abm.neut_mut_res_prop_tol); available carrier fractions: $(available)."))
    end
    closest = minimum(distances[eligible])
    ties = filter(i -> isapprox(distances[i], closest; atol = roundoff, rtol = 0), eligible)
    chosen = length(ties) == 1 ? only(ties) : rand(ties)
    return ids[chosen], fractions[chosen]
end

"""Simulation-local neutral mutation IDs and bulk observation tables."""
mutable struct NeutralMutationTracker
    next_id::Int64
    poisson::Poisson{Float64}
    counts::Vector{DataFrame}
    sample_counts::Vector{DataFrame}
end

function _neutral_tracker(abm::ABMParams)
    abm.neutral_mut || return nothing
    return NeutralMutationTracker(abm.clonal_mut + 1, Poisson(abm.mut_rate), DataFrame[], DataFrame[])
end

"""Assign shared clonal IDs once, before any expansion or replicate splitting."""
function _seed_neutral_mutations!(cells, abm::ABMParams)
    abm.neutral_mut || return nothing
    for cell in cells
        cell.muts = cell.alive ? collect(Int64, 1:abm.clonal_mut) : nothing
    end
    return nothing
end

# A standalone core call can initialise fresh cells or resume an existing population.
# Experiment workflows instead share one tracker across all cores and replicates.
function _neutral_tracker(abm::ABMParams, cells)
    tracker = _neutral_tracker(abm)
    tracker === nothing && return nothing
    for cell in cells
        cell.alive || continue
        if cell.muts === nothing
            cell.muts = collect(Int64, 1:abm.clonal_mut)
        elseif !isempty(cell.muts)
            tracker.next_id = max(tracker.next_id, maximum(cell.muts) + 1)
        end
    end
    return tracker
end

_inherit_neutral_mutations!(parent, daughter, ::Nothing) = nothing

function _inherit_neutral_mutations!(parent, daughter, tracker::NeutralMutationTracker)
    inherited = parent.muts
    inherited === nothing && error("Neutral mutation tracking requires initialised live cells.")
    daughter.muts = copy(inherited)
    n_new = rand(tracker.poisson)
    n_new <= typemax(Int64) - tracker.next_id || error("Neutral mutation IDs exhausted Int64 capacity.")
    append!(daughter.muts, tracker.next_id:(tracker.next_id + n_new - 1))
    tracker.next_id += n_new
    return nothing
end

function extend_with_dead_cells!(cells, Nbuff::Int64, make_dead_cell::Function)
    initial_length = length(cells)
    if Nbuff > initial_length
        append!(cells, [make_dead_cell() for _ in 1:(Nbuff - initial_length)])
    end
end

# Dense ABM storage and mechanical block operations
# A cell's phenotype is its block position, not a separately stored flag. Only
# enabled histories have slot-aligned arrays; ordinary runs store barcodes alone.
struct DenseCell{K}
    barcode::Float64
    group::Int
    muts::Union{Nothing, Vector{Int64}}
    id::Int64
end

function Base.getproperty(cell::DenseCell{K}, name::Symbol) where {K}
    g = getfield(cell, :group)
    name === :alive && return true
    name === :R && return K == 3 ? g == 2 : K == 4 ? g == 4 : g in (3, 4)
    name === :E && K != 4 && return K == 3 ? g == 3 : g in (5, 6)
    name === :DS && K == 4 && return g == 2
    name === :DR && K == 4 && return g == 3
    name === :EG && K == 6 && return iseven(g)
    return getfield(cell, name)
end

Base.propertynames(::DenseCell{3}) = (:barcode, :group, :muts, :id, :alive, :R, :E)
Base.propertynames(::DenseCell{4}) = (:barcode, :group, :muts, :id, :alive, :R, :DS, :DR)
Base.propertynames(::DenseCell{6}) = (:barcode, :group, :muts, :id, :alive, :R, :E, :EG)

mutable struct DenseCells{K, C} <: AbstractVector{DenseCell{K}}
    barcode::Vector{Float64}
    counts::C
    mutations::Union{Nothing, Vector{Union{Nothing, Vector{Int64}}}}
    ids::Union{Nothing, Vector{Int64}}
end

# Named phenotype counts and their group order are defined in each model family.
@inline _dense_count(c::DenseCells, g) = _phenotype_count(c.counts, g)
@inline _dense_end(c::DenseCells, g) = sum((_dense_count(c, k) for k in 1:g); init = 0)
@inline _dense_start(c::DenseCells, g) = _dense_end(c, g - 1) + 1
@inline _dense_population(c::DenseCells{K}) where {K} = _dense_end(c, K)
@inline _dense_increment!(c, g, n) = _set_phenotype_count!(c.counts, g, _dense_count(c, g) + n)
Base.IndexStyle(::Type{<:DenseCells}) = IndexLinear()
Base.size(c::DenseCells) = (_dense_population(c),)
Base.length(c::DenseCells) = _dense_population(c)

@inline function _dense_group(c::DenseCells{K}, i) where {K}
    stop = 0
    for g in 1:K
        stop += _dense_count(c, g)
        i <= stop && return g
    end
    throw(BoundsError(c, i))
end

@inline function _dense_payload(c::DenseCells{K}, i, g) where {K}
    DenseCell{K}(c.barcode[i], g,
        c.mutations === nothing ? nothing : c.mutations[i],
        c.ids === nothing ? 0 : c.ids[i])
end

@inline function Base.getindex(c::DenseCells, i::Int)
    @boundscheck checkbounds(c, i)
    _dense_payload(c, i, _dense_group(c, i))
end

@inline function _dense_store!(c::DenseCells, i, cell::DenseCell)
    c.barcode[i] = cell.barcode
    c.mutations === nothing || (c.mutations[i] = cell.muts)
    c.ids === nothing || (c.ids[i] = cell.id)
    nothing
end

@inline function _dense_move!(c::DenseCells, to, from)
    c.barcode[to] = c.barcode[from]
    c.mutations === nothing || (c.mutations[to] = c.mutations[from])
    c.ids === nothing || (c.ids[to] = c.ids[from])
    nothing
end

@inline function _dense_clear!(c::DenseCells, i)
    c.mutations === nothing || (c.mutations[i] = nothing)
    c.ids === nothing || (c.ids[i] = 0)
    nothing
end

function _empty_dense_like(c::DenseCells{K}, capacity::Int = 0) where {K}
    counts = deepcopy(c.counts)
    for g in 1:K
        _set_phenotype_count!(counts, g, 0)
    end
    muts = c.mutations === nothing ? nothing : fill!(Vector{Union{Nothing, Vector{Int64}}}(undef, capacity), nothing)
    ids = c.ids === nothing ? nothing : zeros(Int64, capacity)
    DenseCells{K, typeof(counts)}(Vector{Float64}(undef, capacity), counts, muts, ids)
end

@inline function _dense_insert!(c::DenseCells{K}, g, cell::DenseCell) where {K}
    length(c) < length(c.barcode) || error("ABM core loop has no available birth slots; increase Nbuff.")
    # Move one cell from each later block, rather than shifting whole blocks.
    for k in K:-1:(g + 1)
        _dense_count(c, k) > 0 && _dense_move!(c, _dense_end(c, k) + 1, _dense_start(c, k))
    end
    _dense_store!(c, _dense_end(c, g) + 1, cell)
    _dense_increment!(c, g, 1)
    nothing
end

@inline function _dense_delete!(c::DenseCells{K}, g, i) where {K}
    old_N = length(c)
    _dense_move!(c, i, _dense_end(c, g))
    for k in (g + 1):K
        _dense_count(c, k) > 0 && _dense_move!(c, _dense_end(c, k - 1), _dense_end(c, k))
    end
    _dense_increment!(c, g, -1)
    _dense_clear!(c, old_N)
    nothing
end

@inline function _dense_convert!(c::DenseCells{K}, from, to, i) where {K}
    cell = _dense_payload(c, i, from)
    _dense_delete!(c, from, i)
    _dense_insert!(c, to, cell)
    nothing
end

function _dense_select(c::DenseCells, indices)
    result = _empty_dense_like(c, length(indices))
    for i in indices
        checkbounds(c, i)
        g = _dense_group(c, i)
        _dense_insert!(result, g, _dense_payload(c, i, g))
    end
    result
end
Base.getindex(c::DenseCells, indices::AbstractVector{<:Integer}) = _dense_select(c, indices)
Base.getindex(c::DenseCells, mask::AbstractVector{Bool}) = _dense_select(c, findall(mask))
Base.copy(c::DenseCells) = _dense_select(c, 1:length(c))
alive_cells(c::DenseCells) = c
n_alive(c::DenseCells) = length(c)
order_cells!(c::DenseCells, make_dead_cell::Function) = c

function extend_with_dead_cells!(c::DenseCells, capacity::Int64, make_dead_cell::Function)
    old = length(c.barcode)
    capacity <= old && return nothing
    resize!(c.barcode, capacity)
    if c.mutations !== nothing
        resize!(c.mutations, capacity)
        fill!(view(c.mutations, old + 1:capacity), nothing)
    end
    if c.ids !== nothing
        resize!(c.ids, capacity)
        fill!(view(c.ids, old + 1:capacity), 0)
    end
    nothing
end

function StatsBase.sample(c::DenseCells{K}, n::Integer; replace::Bool = false) where {K}
    replace && throw(ArgumentError("Dense ABM cell sampling requires replace=false."))
    0 <= n <= length(c) || throw(ArgumentError("Requested sample exceeds the live population."))
    draws = multivariate_hypergeometric_draw([_dense_count(c, g) for g in 1:K], n)
    result = _empty_dense_like(c, Int(n))
    for g in 1:K
        first = _dense_start(c, g)
        # Partial Fisher-Yates sampling keeps phenotype membership unchanged and
        # avoids constructing a population-sized index/permutation vector.
        for j in 1:draws[g]
            target = first + j - 1
            source = rand(target:_dense_end(c, g))
            payload = _dense_payload(c, target, g)
            _dense_move!(c, target, source)
            _dense_store!(c, source, payload)
            _dense_insert!(result, g, _dense_payload(c, target, g))
        end
    end
    result
end

function _dense_split!(c::DenseCells{K}, seed::Int, n_rep::Int) where {K}
    n_rep * seed <= length(c) || error("Not enough cells for $n_rep replicate batches of size $seed.")
    batches = Vector{typeof(c)}(undef, n_rep)
    for rep in 1:n_rep
        batch = _empty_dense_like(c, seed)
        draws = multivariate_hypergeometric_draw([_dense_count(c, g) for g in 1:K], seed)
        for g in 1:K, j in 1:draws[g]
            i = rand(_dense_start(c, g):_dense_end(c, g))
            _dense_insert!(batch, g, _dense_payload(c, i, g))
            _dense_delete!(c, g, i)
        end
        batches[rep] = batch
    end
    batches
end

function _dense_filter!(keep::F, c::DenseCells{K}) where {F, K}
    original_counts = ntuple(g -> _dense_count(c, g), K)
    read_offset = 0
    write_pos = 1
    for g in 1:K
        survivors = 0
        for i in (read_offset + 1):(read_offset + original_counts[g])
            cell = _dense_payload(c, i, g)
            if keep(cell)
                _dense_store!(c, write_pos, cell)
                write_pos += 1
                survivors += 1
            end
        end
        read_offset += original_counts[g]
        _set_phenotype_count!(c.counts, g, survivors)
    end
    for i in write_pos:sum(original_counts)
        _dense_clear!(c, i)
    end
    c
end

function _seed_neutral_mutations!(c::DenseCells, abm::ABMParams)
    abm.neutral_mut || return nothing
    c.mutations = fill!(Vector{Union{Nothing, Vector{Int64}}}(undef, length(c.barcode)), nothing)
    for i in 1:length(c)
        c.mutations[i] = collect(Int64, 1:abm.clonal_mut)
    end
    nothing
end

function _neutral_tracker(abm::ABMParams, c::DenseCells)
    tracker = _neutral_tracker(abm)
    tracker === nothing && return nothing
    c.mutations === nothing && _seed_neutral_mutations!(c, abm)
    for i in 1:length(c)
        muts = c.mutations[i]
        muts === nothing && error("Neutral mutation tracking requires initialized live histories.")
        isempty(muts) || (tracker.next_id = max(tracker.next_id, maximum(muts) + 1))
    end
    tracker
end

_dense_daughter_mutations(muts, ::Nothing) = nothing
function _dense_daughter_mutations(muts, tracker::NeutralMutationTracker)
    muts === nothing && error("Neutral mutation tracking requires initialized live histories.")
    inherited = copy(muts)
    n_new = rand(tracker.poisson)
    n_new <= typemax(Int64) - tracker.next_id || error("Neutral mutation IDs exhausted Int64 capacity.")
    append!(inherited, tracker.next_id:(tracker.next_id + n_new - 1))
    tracker.next_id += n_new
    inherited
end

# Piecewise-constant exposure preserves the existing nearest-table selection,
# including duplicate samples and final-bin behavior. Observation marks never
# split an exponential draw; only a change in biological activity restarts it.
struct ABMExposure
    stops::Vector{Float64}
    drug::Vector{Float64}
    resistance::Vector{Float64}
end

function _abm_exposure(sim, params, treat)
    !treat && return ABMExposure([sim.tmax], [0.0], [0.0])
    table = drug_treat_concs(sim.tmax, params.k, params.Dc, sim.treat_ons, sim.treat_offs, sim.dt_save_at)
    times = table["t"]
    bounds = Float64[sim.t0, sim.tmax]
    for i in eachindex(times)
        sim.t0 < times[i] < sim.tmax && push!(bounds, times[i])
        if i < length(times)
            midpoint = times[i] + (times[i + 1] - times[i]) / 2
            sim.t0 < midpoint < sim.tmax && push!(bounds, midpoint)
        end
    end
    sort!(unique!(bounds))
    stops, drugs, resistance = Float64[], Float64[], Float64[]
    for i in 1:(length(bounds) - 1)
        index = find_closest((bounds[i] + bounds[i + 1]) / 2, times)
        drug, gamma = table["dconc"][index], table["rconc"][index]
        if !isempty(drugs) && drugs[end] == drug && resistance[end] == gamma
            stops[end] = bounds[i + 1]
        else
            push!(stops, bounds[i + 1])
            push!(drugs, drug)
            push!(resistance, gamma)
        end
    end
    ABMExposure(stops, drugs, resistance)
end

@inline function _abm_choose_event(activities, total)
    threshold = rand() * total
    for i in eachindex(activities)
        threshold < activities[i] && return i
        threshold -= activities[i]
    end
    for i in reverse(eachindex(activities))
        activities[i] > 0 && return i
    end
    error("No positive ABM event activity.")
end
