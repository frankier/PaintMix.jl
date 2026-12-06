module PaintMixRBindings

using JLBind
using PaintMix
using StaticArrays: SVector

# compile.jl validates the payload before staging this binding package.
const PAYLOAD_PATH = joinpath(@__DIR__, "..", "data", "payload.pmx")
include_dependency(PAYLOAD_PATH)
const MODEL = PigmentModel(read(PAYLOAD_PATH); validate = false)
const Result = NamedTuple{(:code, :value), Tuple{Int32, Vector{Float64}}}
const Info = NamedTuple{
    (:abi_version, :format_version, :grid_n, :channel_count, :flags, :model_id),
    Tuple{Int32, Int32, Int32, Int32, Int32, Vector{UInt8}},
}

result(code, value = Float64[]) = (code = Int32(code), value = Vector{Float64}(value))

pmx_abi_version() = Int32(1)
pmx_model_info() = (
    abi_version = pmx_abi_version(), format_version = Int32(MODEL.format_version),
    grid_n = Int32(grid_n(MODEL)), channel_count = Int32(3),
    flags = Int32(MODEL.flags), model_id = collect(MODEL.id),
)

function encode_rgb(rgb::Vector{T}) where {T}
    length(rgb) == 3 || return result(PM_ERR_LENGTH)
    all(isfinite, rgb) || return result(PM_ERR_NONFINITE)
    z = PaintMix.encode(MODEL, SVector{3, T}(rgb))
    return result(PM_OK, vcat(z.c, z.r))
end

function decode_latent(latent::Vector{T}) where {T}
    length(latent) == 7 || return result(PM_ERR_LENGTH)
    all(isfinite, latent) || return result(PM_ERR_NONFINITE)
    z = Latent(
        SVector(latent[1], latent[2], latent[3], latent[4]),
        SVector(latent[5], latent[6], latent[7]),
    )
    return result(PM_OK, PaintMix.decode(MODEL, z))
end

function mix_colors(a::Vector{T}, b::Vector{T}, t::Vector{T}) where {T}
    n = length(t)
    (length(a) == 3n && length(b) == 3n) || return result(PM_ERR_LENGTH)
    out = Vector{T}(undef, 3n)
    code = PaintMix.bulk_mix_kernel!(out, MODEL, a, b, t, n)
    return code == PM_OK ? result(code, out) : result(code)
end

function mix_weighted(colors::Vector{T}, weights::Vector{T}) where {T}
    n = length(weights)
    length(colors) == 3n || return result(PM_ERR_LENGTH)
    out = Vector{T}(undef, 3)
    code = PaintMix.weighted_mix_kernel!(out, MODEL, colors, weights, n)
    return code == PM_OK ? result(code, out) : result(code)
end

pmx_encode(rgb, single) = single ? encode_rgb(Float32.(rgb)) : encode_rgb(rgb)
pmx_decode(latent, single) = single ? decode_latent(Float32.(latent)) : decode_latent(latent)
pmx_bulk_mix(a, b, t, single) = single ?
    mix_colors(Float32.(a), Float32.(b), Float32.(t)) : mix_colors(a, b, t)
pmx_weighted_mix(colors, weights, single) = single ?
    mix_weighted(Float32.(colors), Float32.(weights)) : mix_weighted(colors, weights)

@rcall pmx_abi_version()::Int32
@rcall pmx_model_info()::Info
@rcall pmx_encode(rgb::Vector{Float64}, single::Bool)::Result
@rcall pmx_decode(latent::Vector{Float64}, single::Bool)::Result
@rcall pmx_bulk_mix(a::Vector{Float64}, b::Vector{Float64}, t::Vector{Float64}, single::Bool)::Result
@rcall pmx_weighted_mix(colors::Vector{Float64}, weights::Vector{Float64}, single::Bool)::Result

end
