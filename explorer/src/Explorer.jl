"""
    Explorer

Interactive, server-rendered viewer for the PaintMix input database, the
precompute intermediates, and the runtime payload.

This is a development tool. It is a standalone project, not a member of the
root workspace, and it is the only place in the repository that depends on a
web server, a browser toolkit, or a template engine. The dependency direction
is one way: `Explorer -> PaintMixPrecompute -> PaintMix`.

Phase 0 exposes the data layer and the server skeleton (`/`, `/provenance`);
phase 1 adds the `/spectra` figure, phase 2 the `/cie`
chromaticity diagram, phase 3 the `/palette` cube and mixer, phase 4 the
`/paint` canvas, phase 5 the `/tables` slices and the `/fit` history, and
phase 6 the opt-in Playwright browser lane.
"""
module Explorer

using Bonnie
using Bonito
using HTTP
using OteraEngine
using Oxygen
using PaintMix
using PaintMixPrecompute
using Printf: @sprintf
using StaticArrays: SVector
using TOML
using WGLMakie
using WGLMakie: Makie

# Module-local Oxygen state. `@oxidize` binds the route table to this module
# instead of Oxygen's global context, so several viewers (and the test suite)
# can run in one process without sharing routes.
@oxidize

include("colorimetry.jl")
include("spectra.jl")
include("cie.jl")
include("data.jl")
include("palette.jl")
include("paint.jl")
include("tables.jl")
include("fit.jl")
include("narrative.jl")
include("templates.jl")
include("pages.jl")
include("learn.jl")
include("apps/interactions.jl")
include("apps/spectra.jl")
include("apps/cie.jl")
include("apps/palette.jl")
include("apps/paint.jl")
include("apps/tables.jl")
include("apps/fit.jl")
include("apps/traces.jl")
include("routes.jl")

# Public API: the server entry points, the data container, and the names the
# test suite exercises unqualified. Everything else stays module-internal and
# is reached as `Explorer.name`.
export ExplorerData,
    DerivedCurves,
    EXPLORER_DATA,
    load_explorer_data,
    serve_explorer,
    close_explorer,
    register_routes!,
    linear,
    xy_of_linear,
    hex_from_linear,
    convex_hull,
    clip_convex,
    mix_curve,
    paint_pixel,
    canvas_image,
    number,
    push_tolerance,
    wavelength_index

end # module Explorer
