# OteraEngine template loading and the server-side HTML helpers.
#
# Templates are constructed once at startup. Fragments produced by Bonnie
# (`head_content`, `app_html`) and every pre-rendered HTML table are passed
# through `safe_html`, because OteraEngine autoescapes by default and a
# forgotten `|> safe` renders the Bonito bootstrap as visible text with no
# error. The page templates use OteraEngine's `|>` filter syntax, not Jinja's
# `|`.

const PAGE_NAMES = (
    "index", "provenance", "learn", "spectra", "cie", "palette", "paint", "tables", "fit",
)

const TPL = Dict{String, Template}()

"""
    load_templates!() -> TPL

Parse every page template once. `base.html` is only extended, never rendered
on its own, so it is not in [`PAGE_NAMES`](@ref).
"""
function load_templates!()
    isempty(TPL) || return TPL
    for name in PAGE_NAMES
        TPL[name] = Template(joinpath(TEMPLATES, "$name.html"))
    end
    return TPL
end

"""
    safe_html(s) -> OteraEngine.SafeString

Mark a server-rendered fragment as trusted markup for the template engine.
"""
safe_html(s::AbstractString) = OteraEngine.safe(String(s))

function _esc(s::AbstractString)
    return replace(s, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;")
end

# Already-trusted markup passes through unescaped.
_cell(s::OteraEngine.SafeString) = s.str
_cell(s) = _esc(string(s))

"""
    info_icon(tip) -> String

A round "i" icon whose tooltip explains the term next to it.
"""
info_icon(tip::AbstractString) = tag("span", "i"; class = "info-icon", title = tip)

"""
    render_page(name; title, body, head = "", extra = Dict()) -> String

Render one page template. `head` and `body` are trusted fragments. `extra`
supplies page-specific variables; extra keys a template does not use are
ignored.
"""
function render_page(
        name::AbstractString;
        title::AbstractString, body::AbstractString, head::AbstractString = "",
        extra::AbstractDict = Dict{Symbol, Any}(),
    )
    load_templates!()
    init = Dict{Symbol, Any}(
        :title => title,
        :head => safe_html(head),
        :body => safe_html(body),
        :banner => safe_html(provenance_banner(explorer_data())),
        :intro => safe_html(page_intro(name)),
        :evidence => safe_html(evidence_panel(name)),
        :next => safe_html(next_step(name)),
    )
    for (k, v) in extra
        init[Symbol(k)] = v
    end
    return TPL[name](; init = init)
end

# --- server-rendered fragments --------------------------------------------

"""
    html_table(rows; headers = nothing) -> String

A minimal two-column table for flat metadata, or a header row plus rows when
`headers` is given. Every cell is escaped.
"""
function html_table(rows::AbstractVector; headers::Union{Nothing, AbstractVector} = nothing)
    io = IOBuffer()
    print(io, "<table class=\"data\">")
    if headers !== nothing
        print(io, "<thead><tr>")
        for h in headers
            print(io, "<th>", _cell(h), "</th>")
        end
        print(io, "</tr></thead>")
    end
    print(io, "<tbody>")
    for row in rows
        print(io, "<tr>")
        for cell in row
            print(io, "<td>", _cell(cell), "</td>")
        end
        print(io, "</tr>")
    end
    print(io, "</tbody></table>")
    return String(take!(io))
end

function flat_rows(dict::AbstractDict)
    return [(k, string(v)) for (k, v) in sort(collect(dict); by = first)]
end

"""
    tag(name, content; attrs...) -> String

Render one HTML element. Attribute values are escaped; `content` is trusted
markup — escape plain text with `_esc` first.
"""
function tag(name::AbstractString, content::AbstractString; attrs...)
    io = IOBuffer()
    print(io, '<', name)
    for (k, v) in attrs
        print(io, ' ', string(k), "=\"", _esc(string(v)), '"')
    end
    print(io, '>', content, "</$name>")
    return String(take!(io))
end

"""
    card(title, body) -> String

One diagnostics card: `<article class="card">` with an `<h2>` heading.
"""
card(title::AbstractString, body::AbstractString) =
    tag("article", tag("h2", _esc(title)) * body; class = "card")

"""
    cards_section(cards) -> String

A `<section class="cards">` wrapping card fragments.
"""
cards_section(cards) = tag("section", join(cards); class = "cards")

"""
    muted_note(msg) -> String

The grey fallback line shown when optional data is absent.
"""
muted_note(msg::AbstractString) = tag("p", _esc(msg); class = "muted")

# A sidecar section, or `nothing` when the sidecar is absent.
sidecar_section(d::ExplorerData, key::AbstractString) =
    d.sidecar === nothing ? nothing : Base.get(d.sidecar, key, nothing)

"""
    provenance_banner(d) -> String

The one-line banner every page carries: which payload loaded, its grid, and
whether the sidecar is present.
"""
function provenance_banner(d::ExplorerData)
    id = PaintMix.model_id(d.model)
    sidecar = d.sidecar === nothing ? "no provenance file" : "provenance file present"
    return """
    <details class="banner">
      <summary>Loaded: $(_esc(d.source)) · $(PaintMix.grid_n(d.model))³ grid · $(sidecar)</summary>
      <p>Model <code>$(id)</code> · <a href="/provenance">Sources, acceptance gates &amp; caveats →</a></p>
    </details>
    """
end
