# Standard ABM birth and shared events
# Group order is 1=S, 2=DS, 3=DR, 4=R. Only undamaged S/R divide or convert;
# damage and repair move between S/DS and R/DR without changing cell identity.

function resdmg_birth_mutate_event!(cells::DenseCells{4}, cell_pos::Int64,
    mu::Float64, sig::Float64, phen_counts::ResDmgPhenoCounts; neutral_tracker = nothing)
    length(cells) < length(cells.barcode) || error("ABM core loop has no available birth slots; increase Nbuff.")
    mother = cells[cell_pos]
    mother.group in (1, 4) || throw(ArgumentError("Cannot perform birth on a damaged cell."))
    outcome = rand()
    daughter = mother.group == 1 ? (outcome < mu ? 4 : 1) : (outcome < sig ? 1 : 4)
    mutations = _dense_daughter_mutations(mother.muts, neutral_tracker)
    _dense_insert!(cells, daughter, DenseCell{4}(mother.barcode, daughter, mutations, 0))
    nothing
end

# Independent conversion excludes damaged cells and preserves lineage identity.
function resdmg_S_to_R_transition_event!(cells::DenseCells{4}, cell_pos::Int64, phen_counts)
    _dense_convert!(cells, 1, 4, cell_pos)
end
function resdmg_R_to_S_transition_event!(cells::DenseCells{4}, cell_pos::Int64, phen_counts)
    _dense_convert!(cells, 4, 1, cell_pos)
end

function resdmg_damage_event!(cells::DenseCells{4}, cell_pos::Int64, phen_counts)
    g = _dense_group(cells, cell_pos)
    g in (1, 4) || throw(ArgumentError("Cell is already damaged."))
    _dense_convert!(cells, g, g == 1 ? 2 : 3, cell_pos)
end

function resdmg_repair_event!(cells::DenseCells{4}, cell_pos::Int64, phen_counts)
    g = _dense_group(cells, cell_pos)
    g in (2, 3) || return nothing
    _dense_convert!(cells, g, g == 2 ? 1 : 4, cell_pos)
end

function resdmg_death_event!(cells::DenseCells{4}, cell_pos::Int64, phen_counts)
    _dense_delete!(cells, _dense_group(cells, cell_pos), cell_pos)
end

# EvBC birth event

function resdmg_birth_mutate_event_evbc!(state::ResDmgABMEvBCState,
    cell_pos::Int64, mu::Float64, sig::Float64,
    phen_counts::ResDmgPhenoCounts, curr_t::Float64; neutral_tracker = nothing)
    cells = state.cells
    length(cells) < length(cells.barcode) || error("ABM core loop has no available birth slots; increase Nbuff.")
    mother = cells[cell_pos]
    mother.group in (1, 4) || throw(ArgumentError("Cannot perform birth on a damaged cell."))
    mother_pheno = _resdmg_pheno_label(mother)
    outcome = rand()
    daughter = mother.group == 1 ? (outcome < mu ? 4 : 1) : (outcome < sig ? 1 : 4)
    daughter_a_id = state.next_cell_id
    daughter_b_id = daughter_a_id + 1
    mutations = _dense_daughter_mutations(mother.muts, neutral_tracker)
    _dense_store!(cells, cell_pos, DenseCell{4}(mother.barcode, mother.group, mother.muts, daughter_a_id))
    child = DenseCell{4}(mother.barcode, daughter, mutations, daughter_b_id)
    _dense_insert!(cells, daughter, child)
    push!(state.lineage_records, LineageRecord(daughter_a_id, mother.id, curr_t, mother_pheno, mother_pheno, mother.barcode))
    push!(state.lineage_records, LineageRecord(daughter_b_id, mother.id, curr_t, mother_pheno, _resdmg_pheno_label(child), mother.barcode))
    state.next_cell_id += 2
    nothing
end
