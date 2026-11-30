# Standard ABM birth and shared events
# Group order is 1=S, 2=R, 3=E. A coupled birth changes the additional
# daughter's phenotype; independent conversion moves the existing cell.

function birth_mutate_event!(cells::DenseCells{3}, cell_pos::Int64,
    mu::Float64, sig::Float64, al::Float64, phen_counts::PhenoCounts;
    neutral_tracker = nothing)
    length(cells) < length(cells.barcode) || error("ABM core loop has no available birth slots; increase Nbuff.")
    mother = cells[cell_pos]
    g = mother.group
    daughter = g
    outcome = rand()
    if g == 1 && outcome < mu
        daughter = 2
    elseif g == 2
        daughter = outcome < sig ? 1 : outcome < sig + al ? 3 : 2
    end
    mutations = _dense_daughter_mutations(mother.muts, neutral_tracker)
    _dense_insert!(cells, daughter, DenseCell{3}(mother.barcode, daughter, mutations, 0))
    nothing
end

# Independent conversions preserve barcode, history and lineage identity.
function respop_S_to_R_transition_event!(cells::DenseCells{3}, cell_pos::Int64, phen_counts)
    _dense_convert!(cells, 1, 2, cell_pos)
end
function respop_R_to_S_transition_event!(cells::DenseCells{3}, cell_pos::Int64, phen_counts)
    _dense_convert!(cells, 2, 1, cell_pos)
end
function respop_R_to_E_transition_event!(cells::DenseCells{3}, cell_pos::Int64, phen_counts)
    _dense_convert!(cells, 2, 3, cell_pos)
end

function death_event!(cells::DenseCells, cell_pos::Int64, phen_counts)
    _dense_delete!(cells, _dense_group(cells, cell_pos), cell_pos)
end

"""Apply one instantaneous kill, preserving survivor metadata and lineage records."""
function _instant_kill_event!(cells::DenseCells{3}, phen_counts::PhenoCounts,
    event::InstantKillState)
    event.applied && error("Instantaneous killing event has already been applied.")
    abm = event.settings
    if abm.inst_kill_mode == "neutral_mutation"
        event.mutation_id, event.carrier_fraction = _instant_resistance_mutation(cells, abm)
    end
    if abm.save_pre_treatment_mutations
        event.pre_treatment_mutations = neutral_mutation_counts(cells)
    end
    event.N_before = n_alive(cells)
    event.alive_at_Tx = _instant_kill_lineage_ids(cells)
    event.pheno_at_Tx = _lineage_phenotypes(cells)
    _dense_filter!(cells) do cell
        resistant = abm.inst_kill_mode == "phenotype" ? cell.R || cell.E :
            abm.inst_kill_mode == "neutral_mutation" ? event.mutation_id in cell.muts : false
        probability = abm.inst_drug_kill_prob * (resistant ? 1.0 - abm.inst_R_strength : 1.0)
        !(probability == 1.0 || (probability > 0.0 && rand() < probability))
    end
    killed = event.N_before - length(cells)
    event.N_killed = killed
    event.N_after = event.N_before - killed
    event.alive_post_Tx = _instant_kill_lineage_ids(cells)
    event.applied = true
    return event.N_after
end

"""Record both sides of the instantaneous discontinuity at its exact time."""
function _record_instant_kill!(cells, phen_counts, event,
    sim, Nvec, tvec, Svec, Rvec, Evec, Pvec; time::Float64 = event.settings.inst_kill_time)
    _lin_track_until!(sim.lin_tracker, cells, time, sim.Passage)
    tracker = sim.lin_tracker
    tracker === nothing || _lin_track_snapshot!(tracker, cells, tracker.offset + time, sim.Passage, "pre_treatment")
    push!(Nvec, n_alive(cells))
    push!(tvec, time)
    push!(Svec, phen_counts.Scount)
    push!(Rvec, phen_counts.Rcount)
    push!(Evec, phen_counts.Ecount)
    push!(Pvec, sim.Passage)
    Nt = _instant_kill_event!(cells, phen_counts, event)
    tracker === nothing || _lin_track_snapshot!(tracker, cells, tracker.offset + time, sim.Passage, "post_treatment")
    event.time = time
    push!(Nvec, Nt)
    push!(tvec, time)
    push!(Svec, phen_counts.Scount)
    push!(Rvec, phen_counts.Rcount)
    push!(Evec, phen_counts.Ecount)
    push!(Pvec, sim.Passage)
    return Nt
end

# EvBC birth event

function _birth_mutate_event_evbc!(state::ResPopABMEvBCState,
    cell_pos::Int64, mu::Float64, sig::Float64, al::Float64,
    phen_counts::PhenoCounts, curr_t::Float64; neutral_tracker = nothing)
    cells = state.cells
    length(cells) < length(cells.barcode) || error("ABM core loop has no available birth slots; increase Nbuff.")
    mother = cells[cell_pos]
    mother_pheno = _respop_pheno_label(mother)
    outcome = rand()
    daughter = mother.group
    if daughter == 1 && outcome < mu
        daughter = 2
    elseif daughter == 2
        daughter = outcome < sig ? 1 : outcome < sig + al ? 3 : 2
    end
    daughter_a_id = state.next_cell_id
    daughter_b_id = daughter_a_id + 1
    mutations = _dense_daughter_mutations(mother.muts, neutral_tracker)
    # Replace the mother with daughter A before any block moves. Daughter B's
    # captured payload remains valid even when its block precedes the mother.
    _dense_store!(cells, cell_pos, DenseCell{3}(mother.barcode, mother.group, mother.muts, daughter_a_id))
    child = DenseCell{3}(mother.barcode, daughter, mutations, daughter_b_id)
    _dense_insert!(cells, daughter, child)
    push!(state.lineage_records, LineageRecord(daughter_a_id, mother.id, curr_t, mother_pheno, mother_pheno, mother.barcode))
    push!(state.lineage_records, LineageRecord(daughter_b_id, mother.id, curr_t, mother_pheno, _respop_pheno_label(child), mother.barcode))
    state.next_cell_id += 2
    nothing
end
