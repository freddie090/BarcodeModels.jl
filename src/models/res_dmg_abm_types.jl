# Standard ABM types and setup

# Read-only cell summaries; the population itself uses dense phenotype blocks.
const ResDmgCell = DenseCell{4}

mutable struct ResDmgPhenoCounts
    Scount::Int64
    DScount::Int64
    DRcount::Int64
    Rcount::Int64
end

mutable struct ResDmgGrowOut
    Nvec::Vector{Int64}
    tvec::Vector{Float64}
    Svec::Vector{Int64}
    DSvec::Vector{Int64}
    DRvec::Vector{Int64}
    Rvec::Vector{Int64}
    Pvec::Vector{Int64}
    fin_t::Float64
end

mutable struct ResDmgABMState{C<:DenseCells{4}}
    cells::C
end

make_dead_resdmg_cell() = nothing

@inline function _phenotype_count(counts::ResDmgPhenoCounts, g::Int)
    g == 1 && return counts.Scount
    g == 2 && return counts.DScount
    g == 3 && return counts.DRcount
    g == 4 && return counts.Rcount
    throw(BoundsError(counts, g))
end

@inline function _set_phenotype_count!(counts::ResDmgPhenoCounts, g::Int, n::Int)
    g == 1 && return (counts.Scount = n)
    g == 2 && return (counts.DScount = n)
    g == 3 && return (counts.DRcount = n)
    g == 4 && return (counts.Rcount = n)
    throw(BoundsError(counts, g))
end

function seed_resdmg_cells(N::Int64, rho::Float64, Nbuff::Int64;
    skew_lib::Bool = false, use_lib_probs::Bool = false, bc_unif::Float64 = 0.0,
    Nbc::Int64 = 0, bc_probs = Float64[])
    nR = round(Int, rho * N)
    counts = ResDmgPhenoCounts(N - nR, 0, 0, nR)
    cells = DenseCells{4, ResDmgPhenoCounts}(Vector{Float64}(undef, max(N, Nbuff)), counts, nothing, nothing)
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

const ResDmgCellEvBC = DenseCell{4}

mutable struct ResDmgABMEvBCState{C<:DenseCells{4}}
    cells::C
    next_cell_id::Int64
    lineage_records::Vector{LineageRecord}
end

make_dead_resdmg_cell_evbc() = nothing

function _resdmg_pheno_label(cell::ResDmgCellEvBC)
    if cell.DS
        return "DS"
    elseif cell.DR
        return "DR"
    elseif cell.R
        return "R"
    end
    return "S"
end

_lineage_phenotypes(cells::DenseCells{4}) = cells.ids === nothing ? nothing :
    Dict{Int64, String}(cell.id => _resdmg_pheno_label(cell) for cell in cells)

"""Initialise root lineage records using the model phenotype labels."""
function _init_lineage_state!(cells::DenseCells{4}, t0::Float64 = 0.0;
    start_id::Int64 = 1)
    return _init_dense_lineage_state!(cells, _resdmg_pheno_label, t0; start_id)
end

function _to_evbc_cells(cells::DenseCells{4}; t0::Float64 = 0.0, start_id::Int64 = 1)
    # Ownership transfers from the standard expansion population. No second
    # population-sized barcode or mutation-history copy is needed.
    next_cell_id, lineage_records = _init_lineage_state!(cells, t0; start_id)
    return cells, next_cell_id, lineage_records
end
