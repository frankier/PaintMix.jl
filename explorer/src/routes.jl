# Oxygen routes and JSON endpoints.
#
# The route table lives in this module's `CONTEXT` (see `@oxidize` in
# `Explorer.jl`), so the viewer is isolated from other Oxygen users in the
# same process. Registration is explicit and idempotent, which keeps it out of
# precompilation and lets tests start several viewers.

"""
    EXPLORER_DATA

The process-wide [`ExplorerData`](@ref) the route handlers read. Set it with
[`serve_explorer`](@ref); tests may set it directly.
"""
const EXPLORER_DATA = Ref{Union{Nothing, ExplorerData}}(nothing)

const ROUTES_REGISTERED = Ref(false)
const BONNIE = Ref{Any}(nothing)

"""
    explorer_data() -> ExplorerData

The loaded data, or an error naming the missing setup call.
"""
function explorer_data()
    d = EXPLORER_DATA[]
    d === nothing && error(
        "Explorer data is not loaded; call `serve_explorer` or set `EXPLORER_DATA[]`"
    )
    return d
end

# The Bonnie integration handle, built once per process. Kept lazy so its
# session registry and timers are never captured by precompilation.
function bonnie()
    handle = BONNIE[]
    handle === nothing || return handle
    handle = Bonnie.setup!(Val(:oxygen); app = @__MODULE__)
    BONNIE[] = handle
    return handle
end

# One page route: load the data, then render the page template around the body
# the app builds. `body_fn(d, req)`; `head = false` skips the Bonito head,
# `head = "<script>…"` replaces it with a custom head fragment. Pages get
# MathJax by default because the evidence panels inline paper equations.
function page_route(
        path::AbstractString, name::AbstractString, title::AbstractString, body_fn;
        head = true,
    )
    @get path function (req::HTTP.Request)
        d = explorer_data()
        h = head isa AbstractString ? head : (head ? head_content() * MATHJAX_HEAD : "")
        return Oxygen.html(
            render_page(name; title = title, head = h, body = body_fn(d, req))
        )
    end
    return
end

# Standalone figure pages for debugging and iframes, one per app.
const FIG_PAGES = (
    ("spectra", spectra_app, "spectra figure"),
    ("cie", cie_app, "CIE 1931 figure"),
    ("palette", palette_cube_app, "palette figure"),
    ("paint", paint_app, "paint figure"),
    ("tables", tables_app, "tables figure"),
    ("fit", fit_app, "fit figure"),
)

"""
    register_routes!()

Register the viewer's routes on this module's Oxygen context. Idempotent.
"""
function register_routes!()
    ROUTES_REGISTERED[] && return
    ROUTES_REGISTERED[] = true

    # Re-read static files on each request: the CSS is edited during development.
    dynamicfiles(STATIC, "/static")

    page_route("/", "index", "PaintMix explorer", (d, req) -> index_body(d); head = false)
    page_route(
        "/provenance", "provenance", "PaintMix explorer — provenance",
        (d, req) -> provenance_body(d); head = false
    )
    page_route(
        "/learn", "learn", "PaintMix explorer — background",
        (d, req) -> learn_body(d)
    )
    page_route(
        "/spectra", "spectra", "PaintMix explorer — spectra",
        (d, req) -> app_html(spectra_app(d)) * diagnostic_details(spectra_caption(d))
    )
    page_route(
        "/cie", "cie", "PaintMix explorer — CIE 1931",
        (d, req) -> app_html(cie_app(d)) * diagnostic_details(cie_caption(d))
    )
    page_route(
        "/palette", "palette", "PaintMix explorer — palette",
        (d, req) -> app_html(palette_cube_app(d)) * app_html(palette_mixer_app(d)) *
            diagnostic_details(palette_ramp_matrix(d) * palette_caption(d))
    )
    page_route(
        "/paint", "paint", "PaintMix explorer — paint",
        (d, req) -> app_html(paint_app(d)) * diagnostic_details(paint_caption(d))
    )
    page_route(
        "/tables", "tables", "PaintMix explorer — tables",
        (d, req) -> inverse_trace_panel(d, HTTP.URIs.queryparams(HTTP.URI(req.target))) *
            app_html(tables_app(d)) * diagnostic_details(tables_caption(d))
    )
    page_route(
        "/fit", "fit", "PaintMix explorer — surrogate fit",
        (d, req) -> app_html(fit_app(d)) * diagnostic_details(fit_caption(d))
    )

    for (name, app_fn, label) in FIG_PAGES
        @get "/fig/$name" function (req::HTTP.Request)
            return Bonnie.app_page(
                app_fn(explorer_data()); title = "PaintMix explorer — $label"
            )
        end
    end

    return
end

"""
    serve_explorer(data; host = "127.0.0.1", port = 8080, async = true)

Install `data`, register the routes, and start the server. Returns
`(; server, handle, data)`. Stop it with [`close_explorer`](@ref).
"""
function serve_explorer(
        data::ExplorerData;
        host::AbstractString = "127.0.0.1", port::Integer = 8080, async::Bool = true
    )
    EXPLORER_DATA[] = data
    register_routes!()
    handle = bonnie()
    server = serve(;
        host = host, port = port, middleware = [handle.middleware], async = async,
        show_banner = false, docs = false, metrics = false,
    )
    return (; server, handle, data)
end

"""
    close_explorer(viewer)

Stop the server and close every remaining Bonito session.
"""
function close_explorer(viewer)
    close(viewer.handle.context.sessions)
    isopen(viewer.server) && close(viewer.server)
    return
end
