# Standard ABM types and setup

# Read-only cell summaries; the population itself uses dense phenotype blocks.
const CancerCell = DenseCell{3}

mutable struct PhenoCounts
    Scount::Int64
    Rcount::Int64
    Ecount::Int64
end

mutable struct GrowOut
    Nvec::Vector{Int64}
    tvec::Vector{Float64}
    Svec::Vector{Int64}
    Rvec::Vector{Int64}
    Evec::Vector{Int64}
    Pvec::Vector{Int64}
    fin_t::Float64
end

mutable struct ResPopABMState{C<:DenseCells{3}}
    cells::C
end

make_dead_cell() = nothing

@inline function _phenotype_count(counts::PhenoCounts, g::Int)
    g == 1 && return counts.Scount
    g == 2 && return counts.Rcount
    g == 3 && return counts.Ecount
    throw(BoundsError(counts, g))
end

@inline function _set_phenotype_count!(counts::PhenoCounts, g::Int, n::Int)
    g == 1 && return (counts.Scount = n)
    g == 2 && return (counts.Rcount = n)
    g == 3 && return (counts.Ecount = n)
    throw(BoundsError(counts, g))
end

function seed_cells(N::Int64, rho::Float64, Nbuff::Int64;
    skew_lib::Bool = false, use_lib_probs::Bool = false, bc_unif::Float64 = 0.0,
    Nbc::Int64 = 0, bc_probs = Float64[])
    nR = round(Int, rho * N)
    counts = PhenoCounts(N - nR, nR, 0)
    cells = DenseCells{3, PhenoCounts}(Vector{Float64}(undef, max(N, Nbuff)), counts, nothing, nothing)
    barcodes = _sample_initial_barcodes(N; skew_lib, use_lib_probs, bc_unif, Nbc, bc_probs)
    copyto!(cells.barcode, 1, barcodes, 1, N)
    # Uniform barcode assignment to fixed-size phenotype blocks preserves the
    # original random resistant-cell assignment, including repeated barcodes.
    for i in N:-1:2
        j = rand(1:i)
        cells.barcode[i], cells.barcode[j] = cells.barcode[j], cells.barcode[i]
    end
    return cells
end

# EvBC types and setup

const CancerCellEvBC = DenseCell{3}

mutable struct ResPopABMEvBCState{C<:DenseCells{3}}
    cells::C
    next_cell_id::Int64
    lineage_records::Vector{LineageRecord}
end

make_dead_cell_evbc() = nothing

_respop_pheno_label(cell::CancerCellEvBC) = cell.E ? "E" : (cell.R ? "R" : "S")

_lineage_phenotypes(cells::DenseCells{3}) = cells.ids === nothing ? nothing :
    Dict{Int64, String}(cell.id => _respop_pheno_label(cell) for cell in cells)

"""Initialise root lineage records using the model phenotype labels."""
function _init_lineage_state!(cells::DenseCells{3}, t0::Float64 = 0.0;
    start_id::Int64 = 1)
    return _init_dense_lineage_state!(cells, _respop_pheno_label, t0; start_id)
end

function _to_evbc_cells(cells::DenseCells{3}; t0::Float64 = 0.0, start_id::Int64 = 1)
    # Ownership transfers from the standard expansion population. No second
    # population-sized barcode or mutation-history copy is needed.
    next_cell_id, lineage_records = _init_lineage_state!(cells, t0; start_id)
    return cells, next_cell_id, lineage_records
end

_instant_kill_lineage_ids(cells::DenseCells{3}) = cells.ids === nothing ? nothing : Set(cells.ids[1:length(cells)])
