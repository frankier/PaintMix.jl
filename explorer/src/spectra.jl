# Spectral quantity accessors and the `/spectra` readout: K, S, K/S, R∞, R′
# per pigment over the wavelength grid.
#
# Core container and derivation live in `colorimetry.jl`.

# --- spectral quantity accessors ------------------------------------------

"""
    SpectraReadoutRow

One pigment at one layer, with `values` aligned to `SpectraReadout.quantities`
and `cells` listing the source spreadsheet cells of the underlying K and S
samples. A `missing` entry means the fitted curve is not available.
"""
struct SpectraReadoutRow
    pigment::String
    layer::Symbol
    cells::String
    values::Vector{Union{Float64, Missing}}
end

"""
    SpectraReadout

The values of a [`spectra_readout`](@ref) at one grid wavelength: the column
keys, and one row per pigment and layer (measured, and fitted when present).
"""
struct SpectraReadout
    wavelength::Float64
    quantities::Vector{Symbol}
    rows::Vector{SpectraReadoutRow}
end

"""
    SPECTRA_QUANTITY_KEYS

The five spectral quantities the viewer plots, in display order. The names are
symbols so a readout can carry them without a type parameter; each is wrapped
in `Val` at the dispatch site.
"""
const SPECTRA_QUANTITY_KEYS = (:K, :S, :KS, :Rinf, :Rprime)

quantity_label(::Val{:K}) = "K"
quantity_label(::Val{:S}) = "S"
quantity_label(::Val{:KS}) = "K/S"
quantity_label(::Val{:Rinf}) = "R∞"
quantity_label(::Val{:Rprime}) = "R′"

"""
    quantity_label(q) -> String

The short axis/table label of a spectral quantity, e.g. `"K/S"` or `"R∞"`.
"""
quantity_label(q::Symbol) = quantity_label(Val(q))

quantity_log(::Val{:K}) = true
quantity_log(::Val{:S}) = true
quantity_log(::Val{:KS}) = true
quantity_log(::Val{:Rinf}) = false
quantity_log(::Val{:Rprime}) = false

"""
    quantity_log(q) -> Bool

Whether the quantity spans enough orders of magnitude to default to a log
axis.
"""
quantity_log(q::Symbol) = quantity_log(Val(q))

quantity_matrix(d::DerivedCurves, ::Val{:K}) = d.K
quantity_matrix(d::DerivedCurves, ::Val{:S}) = d.S
quantity_matrix(d::DerivedCurves, ::Val{:KS}) = d.KS
quantity_matrix(d::DerivedCurves, ::Val{:Rinf}) = d.Rinf
quantity_matrix(d::DerivedCurves, ::Val{:Rprime}) = d.Rprime

"""
    quantity_matrix(d, q) -> Matrix{Float64}

The measured `4 x W` curve of quantity `q`, pigment-major.
"""
quantity_matrix(d::DerivedCurves, q::Symbol) = quantity_matrix(d, Val(q))

fitted_matrix(d::DerivedCurves, ::Val{:K}) = d.fitted_K
fitted_matrix(d::DerivedCurves, ::Val{:S}) = d.fitted_S
fitted_matrix(d::DerivedCurves, ::Val{:KS}) = d.fitted_KS
fitted_matrix(d::DerivedCurves, ::Val{:Rinf}) = d.fitted_Rinf
fitted_matrix(d::DerivedCurves, ::Val{:Rprime}) = d.fitted_Rprime

"""
    fitted_matrix(d, q) -> Union{Nothing, Matrix{Float64}}

The fitted `4 x W` curve of quantity `q`, or `nothing` when no sidecar supplied
surrogate parameters.
"""
fitted_matrix(d::DerivedCurves, q::Symbol) = fitted_matrix(d, Val(q))

quantity_cell(d::DerivedCurves, i::Integer, j::Integer, ::Val{:K}) = d.K_cells[i, j]
quantity_cell(d::DerivedCurves, i::Integer, j::Integer, ::Val{:S}) = d.S_cells[i, j]
function quantity_cell(d::DerivedCurves, i::Integer, j::Integer, ::Val)
    # K/S, R∞, and R′ all consume both source curves.
    return "$(d.K_cells[i, j]) / $(d.S_cells[i, j])"
end
quantity_cell(d::DerivedCurves, i::Integer, j::Integer, q::Symbol) =
    quantity_cell(d, i, j, Val(q))

"""
    wavelength_index(d, λ) -> Int

The index of the grid sample nearest `λ`, or `0` when the grid is empty.
"""
function wavelength_index(d::DerivedCurves, λ::Real)
    w = d.wavelength
    isempty(w) && return 0
    j = searchsortedfirst(w, Float64(λ))
    j = clamp(j, 1, length(w))
    if j > 1 && abs(w[j] - λ) > abs(w[j - 1] - λ)
        j -= 1
    end
    return j
end

"""
    spectra_readout(d, λ; pigments, quantities, fitted) -> SpectraReadout

Sample every enabled pigment/quantity pair at the grid wavelength nearest `λ`,
carrying the source spreadsheet cell of each value.
"""
function spectra_readout(
        d::DerivedCurves, λ::Real;
        pigments = ntuple(_ -> true, 4),
        quantities = ntuple(_ -> true, length(SPECTRA_QUANTITY_KEYS)),
        fitted::Bool = d.fitted_K !== nothing,
    )
    keys = Symbol[q for (qi, q) in enumerate(SPECTRA_QUANTITY_KEYS) if quantities[qi]]
    j = wavelength_index(d, λ)
    rows = SpectraReadoutRow[]
    if j != 0 && !isempty(keys)
        for i in 1:4
            pigments[i] || continue
            for layer in (:measured, :fitted)
                layer == :fitted && !fitted && continue
                values = Vector{Union{Float64, Missing}}(undef, length(keys))
                for (ci, q) in enumerate(keys)
                    m = layer == :fitted ? fitted_matrix(d, q) : quantity_matrix(d, q)
                    values[ci] = m === nothing ? missing : m[i, j]
                end
                push!(
                    rows, SpectraReadoutRow(
                        d.codes[i], layer,
                        join((quantity_cell(d, i, j, q) for q in (:K, :S)), " / "),
                        values,
                    )
                )
            end
        end
    end
    wavelength = j == 0 ? NaN : d.wavelength[j]
    return SpectraReadout(wavelength, keys, rows)
end
