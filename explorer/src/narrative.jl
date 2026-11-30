# The same stage map drives the landing page and each figure's context.
const PAPER_URL = "https://dcgi.fel.cvut.cz/wp-content/wpallimport-dist/publications/pdf/publications-2021-sochorova-tog-pigments-paper.pdf"
const CODE_URL = "https://github.com/frankier/PaintMix.jl/blob/main/"

const PIPELINE = (
    (
        title = "Measure the pigments", route = "spectra", label = "Spectra",
        question = "Where does a paint's colour come from?",
        description = "Measured absorption and scattering predict the colour of a pigment mixture.",
        output = "K, S → spectral reference", reference = "§2 · Eqs. (1–7)", page = 3,
        passage = "absorption and scattering coefficients",
        path = "precompute/src/kubelka_munk.jl",
        first = "        k = c1 * K[l, 1]", last = "        rc = saunderson",
        learn = "/learn#spectral-data",
        eqs = (
            raw"""\[ K_{\text{mix}}(c,\lambda) = \sum_{i=1}^{N} c_i\, K_i(\lambda), \quad S_{\text{mix}}(c,\lambda) = \sum_{i=1}^{N} c_i\, S_i(\lambda) \tag{1} \]""",
            raw"""\[ R_{\text{mix}}(c,\lambda) = 1 + \frac{K_{\text{mix}}}{S_{\text{mix}}} - \sqrt{\left(\frac{K_{\text{mix}}}{S_{\text{mix}}}\right)^2 + 2\,\frac{K_{\text{mix}}}{S_{\text{mix}}}} \tag{2} \]""",
            raw"""\[ R'_{\text{mix}}(c,\lambda) = \frac{(1-k_1)(1-k_2)\,R_{\text{mix}}(c,\lambda)}{1 - k_2\,R_{\text{mix}}(c,\lambda)} \tag{6} \]""",
            raw"""\[ \begin{bmatrix}R\\G\\B\end{bmatrix}_{\text{mix}}(c) = \frac{1}{Y_{D65}} \begin{bmatrix} +3.2406 & -1.5372 & -0.4986\\ -0.9689 & +1.8758 & +0.0415\\ +0.0557 & -0.2040 & +1.0570 \end{bmatrix} \begin{bmatrix}X\\Y\\Z\end{bmatrix}(c) \tag{7} \]""",
        ),
    ),
    (
        title = "Fit a displayable palette", route = "fit", label = "Fit",
        question = "How can pigment mixtures fit inside sRGB?",
        description = "Adjust the spectra to reduce out-of-gamut colours while preserving the original mixing behaviour.",
        output = "Spectral reference → surrogate pigments", reference = "§3.1 · Eqs. (15–17)", page = 6,
        passage = "inside the RGB cube",
        path = "precompute/src/surrogates.jl",
        first = "    for (step, alpha) in enumerate(alpha_schedule(st))", last = "        push!(history, entry)",
        caveat = "This implementation defaults to L-BFGS in softplus coordinates. Recorded fit traces replay the physical pigments at each continuation step.",
        learn = "/learn#spectrum-to-colour",
        eqs = (
            raw"""\[ \arg\min_{Q}\ E_{\text{push}}(Q) + \alpha\, E_{\text{pull}}(Q, P^*) \quad \text{s.t. } K(\lambda) > 0 \wedge S(\lambda) > 0 \ \forall (K,S) \in Q \tag{15} \]""",
            raw"""\[ E_{\text{push}}(Q) = \int_{\partial\Omega} \max\bigl(0, \varphi(\text{mix}(c))\bigr)^2\, ds \tag{16} \]""",
            raw"""\[ E_{\text{pull}}(Q, P^*) = \int_{\partial\Omega} \bigl\|\psi(\text{mix}_Q(c)) - \psi(\text{mix}_{P^*}(c))\bigr\|_2^2\, ds \tag{17} \]""",
        ),
    ),
    (
        title = "Bake the lookup tables", route = "tables", label = "Tables",
        question = "How does the expensive model become fast?",
        description = "Solve RGB-to-concentration inverses, sample concentrations back to RGB, then quantize and validate both tables.",
        output = "Surrogate pigments → inverse + forward tables", reference = "§3.2 · Eq. (9)", page = 7,
        passage = "precompute the expensive operations",
        path = "precompute/src/solvers.jl",
        first = "            rgb = SVector(T(i) / (n - 1)", last = "            _record!(summary, r)",
        caveat = "Simplex padding and joint concentration rounding are implementation choices. The validation reports below measure their effects.",
        learn = "/learn#lookup-tables",
        eqs = (
            raw"""\[ \text{unmix}(\text{RGB}) = \arg\min_{c}\ \bigl\|\text{mix}_{P^*}(c) - \text{RGB}\bigr\|_2^2 \quad \text{s.t. } c_i \ge 0,\ \sum_{i=1}^{N} c_i = 1 \tag{9} \]""",
        ),
    ),
    (
        title = "Mix and paint", route = "palette", label = "Palette",
        question = "How do arbitrary RGB colours mix like paint?",
        description = "Encode colours as concentrations plus a residual, blend those latents, then decode to RGB.",
        output = "RGB → latents → blend → RGB", reference = "§3 · Eqs. (12–14), Fig. 7", page = 5,
        passage = "additive residual term",
        path = "src/mixing.jl",
        first = "    x, y, z = rgb", last = "    return Latent(SVector(c[1]",
        learn = "/learn#eq-latent",
        eqs = (
            raw"""\[ F(\text{RGB}) = \begin{bmatrix}c\\r\end{bmatrix} = \begin{bmatrix}\text{unmix}(\text{RGB})\\ \text{RGB} - \text{mix}(c)\end{bmatrix} \tag{12} \]""",
            raw"""\[ G\left(\begin{bmatrix}c\\r\end{bmatrix}\right) = \text{mix}(c) + r \tag{13} \]""",
            raw"""\[ \text{kmerp}(\text{RGB}_1, \text{RGB}_2, t) = G\bigl((1-t)\,F(\text{RGB}_1) + t\,F(\text{RGB}_2)\bigr) \tag{14} \]""",
        ),
    ),
)

# Per-page copy that is not derivable from a pipeline stage, keyed by page
# name. `stage` attaches the page to a stage for the intro, evidence panel, and
# navigation; `nav = false` leaves the pipeline nav unhighlighted.
const PAGE_OVERRIDES = (
    cie = (
        stage = 2, nav = false,
        eyebrow = "Across the pipeline",
        heading = "Compare the colour gamuts",
        description = "Compare measured pigments, fitted surrogates, and runtime tables in one chromaticity diagram. Follow the colours across stages 01–04.",
    ),
    paint = (
        stage = 4, nav = false, subnav = false,
        eyebrow = "Stage 04 · Runtime",
        heading = "Try the mixing model",
        description = "Paint with the table-based model and compare it with linear RGB blending.",
        next = ("", "Back to the pipeline"),
    ),
    palette = (next = ("paint", "Try painting"),),
    fit = (related = ("/cie", "Compare gamuts in CIE 1931"),),
)

page_override(name::AbstractString) = Base.get(PAGE_OVERRIDES, Symbol(name), (;))

function stage_index(name)
    over = page_override(name)
    haskey(over, :stage) && return over.stage
    return findfirst(s -> s.route == name, PIPELINE)
end

function pipeline_nav(name)
    over = page_override(name)
    highlight = Base.get(over, :nav, true) && stage_index(name) !== nothing
    learn_current = name == "learn" ? " aria-current=\"step\"" : ""
    io = IOBuffer()
    print(io, "<nav class=\"pipeline-nav\" aria-label=\"Pipeline stages\">")
    print(io, "<a href=\"/learn\"$learn_current><span>00</span> Background</a>")
    for (i, stage) in enumerate(PIPELINE)
        current = highlight && stage_index(name) == i ? " aria-current=\"step\"" : ""
        print(io, "<a href=\"/$(stage.route)\"$current><span>0$i</span> $(stage.label)</a>")
    end
    print(io, "</nav>")
    return String(take!(io))
end

function page_intro(name)
    name == "provenance" && return """
    <div class="page-intro">
      <p class="eyebrow">Supporting evidence</p>
      <h1>Know what you are looking at.</h1>
      <p class="lede">Sources, model identity, and acceptance gates for the loaded data.</p>
      <a href="/">Back to the pipeline →</a>
    </div>
    """
    name == "learn" && return """
    $(pipeline_nav(name))
    <div class="page-intro">
      <p class="eyebrow">Background</p>
      <h1>The physics and maths, from the ground up.</h1>
      <p class="lede">What spectral data is, how a paint layer works, and how that becomes a fast mixing model. Then continue to <a href="/spectra">the measured spectra →</a>.</p>
    </div>
    """
    i = stage_index(name)
    i === nothing && return ""
    stage = PIPELINE[i]
    over = page_override(name)
    heading = Base.get(over, :heading, stage.question)
    description = Base.get(over, :description, stage.description)
    eyebrow = Base.get(over, :eyebrow, "Stage 0$i · $(i == 4 ? "Runtime" : "Precompute")")
    subnav = Base.get(over, :subnav, true) ? pipeline_nav(name) : ""
    return """
    $subnav
    <div class="page-intro">
      <p class="eyebrow">$eyebrow</p>
      <h1>$heading</h1><p class="lede">$description</p>
    </div>
    """
end

# Read small, allow-listed excerpts from this checkout, so displayed code
# cannot silently diverge from the evaluator being explored.
function source_excerpt(stage)
    lines = readlines(joinpath(ROOT, stage.path))
    a = findfirst(line -> startswith(line, stage.first), lines)
    a === nothing && return nothing
    b = findnext(line -> startswith(line, stage.last), lines, a)
    (b === nothing || b - a > 16) && return nothing
    return (; code = join(lines[a:b], '\n'), first = a, last = b)
end

function evidence_panel(name)
    i = stage_index(name)
    i === nothing && return ""
    stage = PIPELINE[i]
    excerpt = source_excerpt(stage)
    code = excerpt === nothing ? "<p>Source excerpt unavailable in this checkout.</p>" : """
        <pre><code>$(_esc(excerpt.code))</code></pre>
        <a href="$(CODE_URL)$(stage.path)#L$(excerpt.first)-L$(excerpt.last)">$(stage.path):$(excerpt.first)–$(excerpt.last) ↗</a>
        """
    caveat_text = Base.get(stage, :caveat, "")
    caveat = isempty(caveat_text) ? "" : tag("p", caveat_text; class = "muted")
    learn = Base.get(stage, :learn, nothing)
    learn_link = learn === nothing ? "" : "<a href=\"$learn\">Background notes →</a>"
    eqs = Base.get(stage, :eqs, ())
    eqs_html = isempty(eqs) ? "" :
        "<div class=\"paper-eqs\">" * join([tag("div", e; class = "eq") for e in eqs]) * "</div>"
    return """
    <details class="explanation">
      <summary>Why this works · paper &amp; code</summary>
      <div class="evidence-grid">
        <div><p class="eyebrow">From the paper</p>
          <blockquote>“$(stage.passage)”</blockquote>
          $eqs_html
          <a href="$(PAPER_URL)#page=$(stage.page)">$(stage.reference) · PDF p. $(stage.page) ↗</a>
          $learn_link
          $caveat
        </div>
        <div><p class="eyebrow">In this implementation</p>$code</div>
      </div>
    </details>
    """
end

function next_step(name)
    name == "learn" &&
        return "<nav class=\"next-step\" aria-label=\"Continue exploring\"><a href=\"/spectra\">See the measured spectra →</a></nav>"
    i = stage_index(name)
    i === nothing && return ""
    over = page_override(name)
    route, label = Base.get(
        over, :next, i == 4 ? ("", "Back to the pipeline") : (PIPELINE[i + 1].route, PIPELINE[i + 1].title)
    )
    related = Base.get(over, :related, nothing)
    related_html = related === nothing ? "" : "<a href=\"$(related[1])\">$(related[2]) →</a>"
    return "<nav class=\"next-step\" aria-label=\"Continue exploring\">$related_html<a href=\"/$route\">$label →</a></nav>"
end

function diagnostic_details(
        body; label = "Readouts, conventions &amp; validation · <a href=\"/learn#glossary\">glossary</a>"
    )
    return "<details class=\"diagnostics\"><summary>$label</summary>$body</details>"
end
