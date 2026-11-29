# Server-rendered page bodies: the landing page and the provenance page.
# Template machinery and the HTML helpers live in `templates.jl`; the pipeline
# stage copy lives in `narrative.jl`.

function state_word(ok::Bool)
    return ok ? "available" : "not available"
end

"""
    index_body(d) -> String

The pipeline landing page, with data availability separated from the story.
"""
# A table label with a round info icon whose tooltip explains the term.
labeled(label, tip) = safe_html(label * " " * info_icon(tip))

function index_body(d::ExplorerData)
    id = PaintMix.model_id(d.model)
    rows = [
        (labeled("Model id", "Content hash of the loaded lookup-table payload; identifies the exact tables in use."), id),
        (labeled("Grid", "Lookup-table resolution: each of R, G, B is sampled on a grid of this many points per channel."), "$(PaintMix.grid_n(d.model))^3 ($(PaintMix.grid_n(d.model)^3) vertices)"),
        (labeled("Source", "Where the loaded payload came from: the release artifact, or synthetic demo tables."), d.source),
        (labeled("Format version", "Version of the .pmx payload format; the reader accepts only this version."), string(d.model.format_version)),
        (labeled("Flags", "Bit flags recorded in the payload header, e.g. which tables are present."), "0x" * string(d.model.flags, base = 16, pad = 8)),
        (labeled("Provenance file", "The JSON build record written next to the payload: input hashes, configuration, acceptance gates, validation reports."), state_word(d.sidecar !== nothing)),
        (labeled("Input database", "The measured pigment database the payload was built from."), state_word(d.db !== nothing)),
        (labeled("Spectral reference", "Per-pigment absorption/scattering spectra derived from the input database."), state_word(d.spectral !== nothing)),
        (labeled("Fitted surrogate", "Adjusted pigment spectra whose mixtures stay inside the sRGB gamut."), state_word(d.fitted !== nothing)),
    ]
    steps = IOBuffer()
    print(
        steps, """
        <li class="pipeline-stage">
          <span class="step-number">00</span>
          <h3><a href="/learn">Background <span aria-hidden="true">↗</span></a></h3>
          <p>What spectral data is, how a paint layer works, and the maths behind the model.</p>
          <p class="stage-output">Spectra, K–M, CIE → equations</p>
          <span class="stage-status">Start here</span>
        </li>
        """
    )
    for (i, stage) in enumerate(PIPELINE)
        available = i == 1 ? d.spectral !== nothing : i == 2 ? d.fitted !== nothing : true
        status = available ? (i >= 3 ? "Loaded tables" : "Data available") : "Data unavailable"
        print(
            steps, """
            <li class="pipeline-stage">
              <span class="step-number">0$i</span>
              <h3><a href="/$(stage.route)">$(stage.title) <span aria-hidden="true">↗</span></a></h3>
              <p>$(stage.description)</p>
              <p class="stage-output">$(stage.output)</p>
              <span class="stage-status">$status</span>
              $(i == 4 ? "<a class=\"text-link\" href=\"/paint\">Open the paint canvas →</a>" : "")
            </li>
            """
        )
    end
    synthetic = d.source == "synthetic" ? "<p class=\"data-notice\">You are viewing synthetic demonstration tables. Measured pigment behaviour requires the input database and a generated payload.</p>" : ""
    curve = mix_curve(d.model, nominal_rgb(1), nominal_rgb(3); n = 32)
    paint_ramp = ramp_gradient([hex_from_linear(curve.paint[:, j]) for j in 1:32])
    rgb_ramp = ramp_gradient([hex_from_linear(curve.naive[:, j]) for j in 1:32])
    return """
    <section class="hero">
      <div>
      <p class="eyebrow">Inside PaintMix</p>
      <h1>From pigment spectra<br>to paint on screen.</h1>
      <p class="lede">Follow how measured pigments become a fast RGB mixing model.</p>
      <a class="button" href="/spectra">Start with the pigments →</a>
      <a class="text-link" href="/learn">New here? Read the background first</a>
      <a class="text-link" href="/paint">Try painting first</a>
      </div>
      <figure class="hero-comparison">
        <figcaption>Blue + yellow · loaded model</figcaption>
        <span>PaintMix</span><div class="hero-ramp" role="img" aria-label="Blue to yellow mixed with the loaded PaintMix tables" style="background:$paint_ramp"></div>
        <span>Linear RGB</span><div class="hero-ramp" role="img" aria-label="The same blue to yellow mixed in linear RGB" style="background:$rgb_ramp"></div>
        <a class="text-link" href="/palette">Explore the difference →</a>
      </figure>
    </section>
    $synthetic
    <section aria-labelledby="pipeline-title">
      <div class="section-heading"><h2 id="pipeline-title">The pipeline</h2><span>Background plus four stages, from measurement to mixing</span></div>
      <div class="pipeline-phases"><span>Precompute · build once</span><span>Runtime · every mix</span></div>
      <ol class="pipeline">$(String(take!(steps)))</ol>
    </section>
    <aside class="cross-stage">
      <div><p class="eyebrow">Compare across stages</p>
        <h2><a href="/cie">Where do the colours move?</a></h2>
        <p>The CIE 1931 view connects measured pigments, fitted surrogates, and runtime colours.</p>
      </div><a class="text-link" href="/cie">Open the gamut comparison →</a>
    </aside>
    <details class="diagnostics"><summary>Loaded data &amp; validation</summary>
      $(html_table(rows))
      <p><a href="/provenance">Inspect provenance, acceptance gates &amp; caveats →</a></p>
      $(provenance_gates(d))
    </details>
    <p class="paper-credit">Based on Sochorová &amp; Jamriška (2021),
      <a href="$(PAPER_URL)">Practical Pigment Mixing for Digital Painting</a>.
      Expand “paper &amp; code” beside each stage for the relevant passage and implementation.</p>
    """
end

function provenance_gates(d::ExplorerData)
    gates = sidecar_section(d, "acceptance_gates")
    gates isa AbstractDict || return muted_note("Acceptance gates not available: no provenance file.")
    return html_table([(k, v ? "pass" : "FAIL") for (k, v) in sort(collect(gates); by = first)])
end

# A provenance-file-backed table card body, or the standard fallback line.
function sidecar_table(
        d::ExplorerData, key::AbstractString, rows_fn = flat_rows;
        missing_msg = "Not available: no provenance file.",
    )
    section = sidecar_section(d, key)
    return section isa AbstractDict ? html_table(rows_fn(section)) : muted_note(missing_msg)
end

"""
    provenance_body(d) -> String

Full metadata: configuration, inputs and hashes, environment, payload header,
acceptance gates, and the degradation notes.
"""
function provenance_body(d::ExplorerData)
    payload = card(
        "Payload",
        html_table(
            [
                ("Source", d.source),
                ("Model id", PaintMix.model_id(d.model)),
                ("Grid edge", string(PaintMix.grid_n(d.model))),
                ("Format version", string(d.model.format_version)),
                ("Flags", "0x" * string(d.model.flags, base = 16, pad = 8)),
            ]
        ),
    )
    if isempty(d.cfg)
        config = card("Configuration", muted_note("No precompute configuration was found."))
    else
        color = Base.get(d.cfg, "color", Dict())
        grid = Base.get(d.cfg, "grid", Dict())
        spectra = Base.get(d.cfg, "spectra", Dict())
        rows = [
            ("schema_version", Base.get(d.cfg, "schema_version", "?")),
            ("color_space", Base.get(color, "color_space", "?")),
            ("storage_transfer", Base.get(color, "storage_transfer", "?")),
            ("release_n", Base.get(grid, "release_n", "?")),
            ("dev_n", Base.get(grid, "dev_n", "?")),
            ("integration", Base.get(spectra, "integration", "?")),
        ]
        config = card("Configuration", html_table(rows))
    end
    env = card("Environment (provenance file)", sidecar_table(d, "environment"))
    inputs = card(
        "Inputs and hashes",
        sidecar_table(
            d, "inputs",
            ins -> [(k, first(string(v), 16) * "…") for (k, v) in sort(collect(ins); by = first)],
        ),
    )
    gates_body = sidecar_table(
        d, "acceptance_gates",
        gs -> [(k, v ? "pass" : "FAIL") for (k, v) in sort(collect(gs); by = first)],
    )
    failed = sidecar_section(d, "promoted_with_failed_gates")
    if failed isa AbstractVector && !isempty(failed)
        gates_body *= tag(
            "p", "Promoted with overridden gates: " * _esc(join(failed, ", ")); class = "warn"
        )
    end
    gates = card("Acceptance gates", gates_body)
    notes = isempty(d.notes) ? muted_note("None.") :
        tag("ul", join(tag("li", _esc(note)) for note in d.notes); class = "notes")
    return cards_section([payload, config, env]) *
        cards_section([inputs, gates]) *
        cards_section([card("Notes and caveats", notes)])
end
