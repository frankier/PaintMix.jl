# ExplorerData assembly.
#
# One value is assembled at startup and cached for the process. Every source
# degrades rather than throwing: a missing database, payload, or provenance file adds a
# note and the pages show a "not available" state. `ExplorerData` also has an
# injectable keyword constructor, so tests can swap in a synthetic model
# without touching disk.

# The repository root, resolved from this file rather than the working
# directory, exactly as `precompute/scripts/generate.jl` does.
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))

const TEMPLATES = normpath(joinpath(@__DIR__, "..", "templates"))
const STATIC = normpath(joinpath(@__DIR__, "..", "static"))
const OUTPUT = joinpath(ROOT, "precompute", "output")

"""
    ExplorerData

Everything the viewer reads, loaded once.

`cfg`, `db`, `spectra`, `quad`, `spectral`, `fitted`, and `sidecar` are
optional so the viewer can run against synthetic tables in tests and against a
partial checkout. `notes` records every degradation for the provenance banner.

Construct directly for tests:

    ExplorerData(; model = synthetic_model(), source = "synthetic")
"""
struct ExplorerData
    cfg::Dict{String, Any}
    db::Union{Nothing, InputDatabase}
    spectra::Union{Nothing, PigmentSpectra{Float64}}
    quad::Union{Nothing, Quadrature{Float64}}
    spectral::Union{Nothing, SpectralModel{Float64}}
    fitted::Union{Nothing, SpectralModel{Float64}}
    model::PigmentModel
    source::String
    sidecar::Union{Nothing, Dict{String, Any}}
    derived::DerivedCurves
    notes::Vector{String}
    comparisons::Vector{Dict{String, Any}}
    traces::Dict{String, Any}
end

function ExplorerData(;
        cfg::Dict{String, Any} = Dict{String, Any}(),
        db::Union{Nothing, InputDatabase} = nothing,
        spectra::Union{Nothing, PigmentSpectra{Float64}} = nothing,
        quad::Union{Nothing, Quadrature{Float64}} = nothing,
        spectral::Union{Nothing, SpectralModel{Float64}} = nothing,
        fitted::Union{Nothing, SpectralModel{Float64}} = nothing,
        model::PigmentModel,
        source::AbstractString = "synthetic",
        sidecar::Union{Nothing, Dict{String, Any}} = nothing,
        derived::DerivedCurves = DerivedCurves(),
        notes::Vector{String} = String[],
        comparisons::Vector{Dict{String, Any}} = Dict{String, Any}[],
        traces::Dict{String, Any} = Dict{String, Any}(),
    )
    return ExplorerData(
        cfg, db, spectra, quad, spectral, fitted, model, String(source),
        sidecar, derived, notes, comparisons, traces
    )
end

"""
    synthetic_model(; n = 2) -> PigmentModel

A tiny valid payload used only when no `.pmx` exists. The forward table samples
the identity on the cube; the inverse table projects to the simplex and
quantizes with largest-remainder rounding. It carries the all-zero id, so it
cannot be mistaken for a generated model.
"""
function synthetic_model(; n::Integer = 2)
    m = Int(n)
    payload = 3 * m^3
    fwd = Vector{UInt8}(undef, payload)
    inv = Vector{UInt8}(undef, payload)
    for k in 0:(m - 1), j in 0:(m - 1), i in 0:(m - 1)
        base = 3 * (i + m * (j + m * k))
        rgb = m == 1 ? (0.0, 0.0, 0.0) : (i / (m - 1), j / (m - 1), k / (m - 1))
        for ch in 1:3
            fwd[base + ch] = UInt8(clamp(round(Int, 255 * rgb[ch]), 0, 255))
        end
        q = _simplex_bytes(rgb)
        inv[base + 1] = UInt8(q[1])
        inv[base + 2] = UInt8(q[2])
        inv[base + 3] = UInt8(q[3])
    end
    model = PigmentModel(
        ntuple(_ -> 0x00, Val(16)), ByteLUT(m, inv), ByteLUT(m, fwd), FORMAT_VERSION,
        FLAG_FORWARD_SIMPLEX_PROJECTED | FLAG_INVERSE_LARGEST_REMAINDER,
    )
    return validate_model(model)
end

# Project to the concentration simplex and quantize the first three slots so
# that `b1 + b2 + b3 <= 255` holds.
function _simplex_bytes(rgb::NTuple{3, Float64})
    s = rgb[1] + rgb[2] + rgb[3]
    q = s > 1 ? rgb ./ s : rgb
    b = [round(Int, 255 * q[i]) for i in 1:3]
    while sum(b) > 255
        b[argmax(b)] -= 1
    end
    return (b[1], b[2], b[3])
end

# Payload candidates, first found wins. The release payload is a 96 MiB
# untracked artifact, so its absence is normal.
function payload_candidates()
    return (
        (joinpath(ROOT, "data", "default", "default.pmx"), "release (data/default)"),
        (joinpath(OUTPUT, "release", "default.pmx"), "release (output/release)"),
        (joinpath(OUTPUT, "dev", "default.pmx"), "dev (output/dev)"),
        (joinpath(ROOT, "build", "data", "payload.pmx"), "build dummy payload"),
    )
end

function load_payload(override::Union{Nothing, AbstractString}, notes::Vector{String})
    candidates = override === nothing ? payload_candidates() :
        ((abspath(override), "explicit ($override)"),)
    for (path, label) in candidates
        isfile(path) || continue
        try
            return read_model(path), label, path
        catch err
            push!(notes, "payload at $path unreadable: $(sprint(showerror, err))")
        end
    end
    push!(notes, "no payload found; using synthetic in-memory tables")
    return synthetic_model(), "synthetic", nothing
end

# The provenance file sits next to the payload or in the release artifact directory.
function find_sidecar(model::PigmentModel, payload_path::Union{Nothing, AbstractString})
    id = PaintMix.model_id(model)
    if payload_path !== nothing
        path = joinpath(dirname(payload_path), "$id.toml")
        isfile(path) && return TOML.parsefile(path), dirname(path)
    end
    path = joinpath(OUTPUT, "release", "$id.toml")
    isfile(path) && return TOML.parsefile(path), dirname(path)
    return nothing, nothing
end

function build_fitted(sidecar::Dict{String, Any}, spectral::SpectralModel)
    parameters = Base.get(sidecar, "parameters", nothing)
    W = length(spectral.quad.wavelength)
    if parameters isa AbstractDict
        K = permutedims(hcat((Float64.(row) for row in parameters["absorption"])...))
        S = permutedims(hcat((Float64.(row) for row in parameters["scattering"])...))
        size(K) == size(S) == (4, W) || error("fitted coefficient dimensions do not match spectra")
        all(x -> isfinite(x) && x > 0, K) && all(x -> isfinite(x) && x > 0, S) || error("invalid physical coefficients")
        return SpectralModel(spectral; K, S)
    end
    Base.get(sidecar, "schema_version", 1) == 1 || error("versioned sidecar is missing physical coefficients")
    surrogate = Base.get(sidecar, "surrogate", nothing)
    theta = surrogate isa AbstractDict ? Base.get(surrogate, "theta", nothing) : nothing
    theta === nothing && return nothing
    epsilon = Base.get(surrogate, "epsilon", 1.0e-6)
    K, S = theta_parameters(Float64.(theta), W, epsilon)
    return SpectralModel(spectral; K, S)
end

"""
    load_explorer_data(; with_sidecar = true, payload_path = nothing) -> ExplorerData

Assemble the viewer's data from the repository, degrading at every step. Pass
`with_sidecar = false` to exercise the missing-provenance-file path; pass
`payload_path` to pin a specific `.pmx`.
"""
function load_explorer_data(;
        with_sidecar::Bool = true, payload_path::Union{Nothing, AbstractString} = nothing,
        comparison_path::Union{Nothing, AbstractString} = nothing
    )
    notes = String[]

    cfg = try
        load_config()
    catch err
        push!(notes, "configuration unavailable: $(sprint(showerror, err))")
        Dict{String, Any}()
    end

    db = nothing
    if !isempty(cfg)
        db_path = joinpath(ROOT, cfg["inputs"]["database"])
        if isfile(db_path)
            db = try
                open_database(db_path)
            catch err
                push!(notes, "input database unreadable: $(sprint(showerror, err))")
                nothing
            end
        else
            push!(notes, "input database absent at $db_path")
        end
    end

    spectra = quad = spectral = nothing
    if db !== nothing
        try
            spectra = PigmentSpectra(cfg, db)
            quad = Quadrature(cfg, db)
            spectral = SpectralModel(spectra, quad)
        catch err
            push!(notes, "spectral reference unavailable: $(sprint(showerror, err))")
            spectra = quad = spectral = nothing
        end
    end

    model, source, used_path = load_payload(payload_path, notes)

    sidecar = nothing
    traces = Dict{String, Any}()
    if with_sidecar
        sidecar, sidecar_dir = find_sidecar(model, used_path)
        if sidecar === nothing
            push!(notes, "provenance file absent; fitted curves unavailable")
        else
            traces = load_traces(sidecar, sidecar_dir, model, notes; payload_path = used_path)
        end
    else
        push!(notes, "provenance file disabled (--no-sidecar)")
    end

    fitted = nothing
    if sidecar !== nothing && spectral !== nothing
        try
            fitted = build_fitted(sidecar, spectral)
        catch err
            push!(notes, "surrogate fit unavailable: $(sprint(showerror, err))")
            fitted = nothing
        end
    end

    derived = if spectra !== nothing && quad !== nothing && spectral !== nothing
        derive_curves(spectra, quad, spectral, fitted, model, db)
    else
        DerivedCurves()
    end

    comparisons = if comparison_path === nothing
        Dict{String, Any}[]
    else
        load_comparison(comparison_path)
    end
    return ExplorerData(;
        cfg = cfg, db = db, spectra = spectra, quad = quad, spectral = spectral,
        fitted = fitted, model = model, source = source, sidecar = sidecar,
        derived = derived, notes = notes, comparisons = comparisons, traces = traces,
    )
end

"""Load a versioned comparison with a common validation corpus for all candidates."""
function load_comparison(path::AbstractString)
    doc = TOML.parsefile(path)
    Base.get(doc, "schema_version", 0) == 2 || error("unsupported comparison schema")
    rows = Dict{String, Any}[Dict{String, Any}(r) for r in doc["runs"]]
    for r in rows
        r["validation"]["quality"]["corpus_sha256"] == doc["corpus_sha256"] || error("comparison corpus mismatch")
    end
    return rows
end

function load_traces(sidecar, dir, model, notes; payload_path = nothing)
    traces = Dict{String, Any}()
    refs = Base.get(sidecar, "traces", Dict())
    isempty(refs) && return traces
    if payload_path !== nothing && PaintMixPrecompute.payload_digest(payload_path) != Base.get(sidecar, "payload_sha256", nothing)
        push!(notes, "solver traces unavailable: payload digest mismatch")
        return traces
    end
    for kind in ("fit", "inverse")
        haskey(refs, kind) || continue
        try
            trace = PaintMixPrecompute.read_trace(dir, refs[kind], kind)
            trace["model_id"] == PaintMix.model_id(model) || error("trace model id mismatch")
            keys = kind == "fit" ? ("payload_sha256", "surrogate_sha256", "fit_job_id") :
                ("payload_sha256", "surrogate_sha256", "fit_job_id", "table_job_id")
            all(k -> Base.get(trace, k, nothing) == Base.get(sidecar, k, nothing), keys) || error("trace identity mismatch")
            traces[kind] = trace
        catch err
            push!(notes, "$kind trace unavailable: $(sprint(showerror, err))")
        end
    end
    return traces
end
