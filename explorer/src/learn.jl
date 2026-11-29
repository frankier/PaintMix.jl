# The `/learn` background page: an elementary introduction to the spectral
# data, the paint-layer model, and the maths the pipeline uses, ending in a
# glossary that the diagnostics panels link to.
#
# Equations are MathJax (loaded in the page head); diagrams are hand-drawn
# schematics with attribution, not measured data.

const MATHJAX_HEAD =
raw"""<script defer src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js"></script>"""

# Schematic reflectance curves: two smooth hand-drawn pigments over the visible
# range. Not measured data — the measured curves are on `/spectra`.
const REFLECTANCE_SCHEMATIC = raw"""
<svg viewBox="0 0 640 300" role="img" aria-label="Schematic reflectance curves of two pigments across the visible spectrum" xmlns="http://www.w3.org/2000/svg">
  <rect x="60" y="20" width="540" height="220" fill="#fdfdfb" stroke="#ccc"/>
  <line x1="60" y1="240" x2="600" y2="240" stroke="#999"/>
  <line x1="60" y1="20" x2="60" y2="240" stroke="#999"/>
  <text x="330" y="272" font-size="13" text-anchor="middle">wavelength λ (nm)</text>
  <text x="24" y="130" font-size="13" text-anchor="middle" transform="rotate(-90 24 130)">reflectance R(λ)</text>
  <text x="74" y="248" font-size="11" fill="#666">400</text>
  <text x="576" y="248" font-size="11" fill="#666">700</text>
  <path d="M 60 60 C 140 40, 240 90, 330 180 S 520 235, 600 232" fill="none" stroke="#3b5bdb" stroke-width="3"/>
  <text x="120" y="52" font-size="12" fill="#3b5bdb">blue pigment: reflects short wavelengths</text>
  <path d="M 60 225 C 200 220, 300 150, 420 90 S 560 55, 600 52" fill="none" stroke="#e8a020" stroke-width="3"/>
  <text x="380" y="72" font-size="12" fill="#b07808">yellow pigment: reflects long wavelengths</text>
</svg>
    """

# Schematic of a paint film on paper: white light enters, part is absorbed,
# part is scattered back to the eye, part reaches the paper and returns.
# Redrawn from Sochorová &amp; Jamriška (2021), Fig. 2 (open access, CC BY 4.0).
const PAINT_LAYER_SCHEMATIC = raw"""
<svg viewBox="0 0 640 280" role="img" aria-label="Schematic of light hitting a paint film on paper" xmlns="http://www.w3.org/2000/svg">
  <defs>
    <marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
      <path d="M 0 0 L 10 5 L 0 10 z" fill="#8a6d1f"/>
    </marker>
    <marker id="arrb" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
      <path d="M 0 0 L 10 5 L 0 10 z" fill="#3b5bdb"/>
    </marker>
    <marker id="arrr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">
      <path d="M 0 0 L 10 5 L 0 10 z" fill="#c2255c"/>
    </marker>
  </defs>
  <rect x="180" y="90" width="280" height="56" fill="#e7dcc3" stroke="#b8a67e"/>
  <rect x="180" y="146" width="280" height="60" fill="#f7f3e8" stroke="#d8d0bc"/>
  <circle cx="230" cy="118" r="7" fill="#3b5bdb"/><circle cx="285" cy="108" r="7" fill="#3b5bdb"/>
  <circle cx="340" cy="126" r="7" fill="#3b5bdb"/><circle cx="405" cy="112" r="7" fill="#3b5bdb"/>
  <text x="320" y="82" font-size="13" text-anchor="middle" fill="#6b5d3f">paint film: pigment particles in a binder</text>
  <text x="320" y="178" font-size="13" text-anchor="middle" fill="#8a8272">paper substrate</text>
  <line x1="60" y1="40" x2="230" y2="105" stroke="#8a6d1f" stroke-width="5" marker-end="url(#arr)"/>
  <text x="70" y="34" font-size="13" fill="#8a6d1f">incident white light</text>
  <line x1="300" y1="90" x2="120" y2="34" stroke="#3b5bdb" stroke-width="5" marker-end="url(#arrb)"/>
  <text x="96" y="26" font-size="13" fill="#3b5bdb">scattered back to the eye (S)</text>
  <line x1="380" y1="100" x2="430" y2="140" stroke="#c2255c" stroke-width="4" marker-end="url(#arrr)"/>
  <text x="436" y="132" font-size="13" fill="#c2255c">absorbed (K)</text>
  <line x1="260" y1="146" x2="250" y2="196" stroke="#8a6d1f" stroke-width="4" marker-end="url(#arr)"/>
  <text x="150" y="216" font-size="13" fill="#8a6d1f">reaches the paper, partly reflected back through the film</text>
  <text x="60" y="262" font-size="12" fill="#666">Schematic redrawn from Sochorová &amp; Jamriška (2021), Fig. 2 (ACM TOG 40(4), open access CC BY 4.0).</text>
</svg>
    """

"""
    glossary_html() -> String

The shared term list, linked from every page's diagnostics panel. Plain
language first, notation second.
    """
function glossary_html()
    terms = [
        ("Reflectance R(λ)", raw"""The fraction of incident light a surface reflects at each wavelength λ, between 0 and 1. A measured reflectance curve is called a <em>spectrum</em>. See <a href="https://en.wikipedia.org/wiki/Spectral_reflectance">Wikipedia: spectral reflectance</a> and the measured curves on <a href="/spectra">/spectra</a>."""),
        ("Absorbance A", raw"""How much light a material removes: \(A = -\log_{10} T\), where \(T\) is the transmitted fraction. By the <a href="https://en.wikipedia.org/wiki/Beer%E2%80%93Lambert_law">Beer–Lambert law</a>, absorbance grows linearly with the amount of pigment (concentration × path length). That linearity is why the absorption coefficient below is proportional to concentration."""),
        ("K, S, and K/S", raw"""In the Kubelka–Munk model of a paint film, \(K(\lambda)\) is the absorption coefficient and \(S(\lambda)\) the scattering coefficient at wavelength λ — both proportional to the pigment concentration. Their ratio \(K/S\) determines the colour of a thick layer: \(\frac{K}{S} = \frac{(1-R_\infty)^2}{2R_\infty}\)."""),
        ("R∞ and R′", raw"""\(R_\infty(\lambda)\) is the reflectance of an <em>optically thick</em> layer (light cannot reach the paper underneath). \(R'(\lambda)\) is the reflectance of a thin layer over a black background; together they separate absorption from scattering."""),
        ("Chromaticity (x, y)", raw"""A brightness-independent colour coordinate from the CIE 1931 system: \(x = X/(X+Y+Z)\), \(y = Y/(X+Y+Z)\). See <a href="https://en.wikipedia.org/wiki/CIE_1931_color_space">Wikipedia: CIE 1931</a> and the diagram on <a href="/cie">/cie</a>."""),
        ("Gamut", raw"""The set of colours a device or a set of pigments can produce. See <a href="https://en.wikipedia.org/wiki/Gamut">Wikipedia: gamut</a>. The fitted pigments are pulled <em>inside the sRGB gamut</em> so every mixture is displayable."""),
        ("Surrogate pigments", raw"""Slightly adjusted pigment spectra chosen so their mixtures stay inside the sRGB gamut while mixing almost like the measured pigments. The fit history is on <a href="/fit">/fit</a>."""),
        ("Latent and residual", raw"""The runtime model stores a colour as four pigment concentrations \(\mathbf{c}\) plus a small signed correction \(\mathbf{r}\): \(\mathbf{x} = M(\mathbf{c}) + \mathbf{r}\), where \(\mathbf{x}\) is linear RGB and \(M\) is the forward lookup table. Blending latents blends like paint; the residual keeps the result exact."""),
        ("Simplex", raw"""The set of concentration vectors whose entries are non-negative and sum to 1 — all physically possible mixtures of the four pigments plus paper white."""),
        ("Oklab", raw"""A perceptual colour space where equal numerical distance means roughly equal perceived difference; used for the error statistics. See <a href="https://en.wikipedia.org/wiki/Oklab_color_space">Wikipedia: Oklab</a>."""),
        ("Epush / Epull", raw"""The two halves of the fit objective: Epush measures how far fitted mixtures leave the sRGB gamut, Epull how far the fitted pigments drift from the measured ones."""),
        ("Saunderson correction", raw"""A calibration that converts the reflectance measured on a real (finite, paper-backed) sample into the ideal \(R_\infty\), using instrument constants \(k_1, k_2\)."""),
        ("Provenance file", raw"""The JSON record written next to the lookup-table payload at build time: input hashes, configuration, acceptance gates, and validation reports. Shown on <a href="/provenance">/provenance</a>."""),
        ("Linear vs encoded sRGB", raw"""Screens store sRGB <em>encoded</em> (gamma) values; the mixing maths runs in <em>linear light</em>. The encoding is \(c \mapsto 12.92c\) for \(c \le 0.0031308\), else \(1.055\,c^{1/2.4} - 0.055\). See <a href="https://en.wikipedia.org/wiki/SRGB">Wikipedia: sRGB</a>."""),
    ]
    items = join(tag("dt", _esc(name)) * tag("dd", body) for (name, body) in terms)
    return tag("dl", items; class = "glossary")
end

"""
    learn_body(d) -> String

The background page: spectral data, the paint-layer model, the maths with
motivations, and the glossary.
    """
function learn_body(d::ExplorerData)
    html = raw"""
    <section class="learn-section" id="spectral-data">
      <h2>What spectral data is</h2>
      <p>Light is a spectrum: a distribution of energy over wavelengths λ, from about
      400&nbsp;nm (violet) to 700&nbsp;nm (red). When light hits a painted surface, the
      surface reflects some wavelengths more than others. The <strong>reflectance</strong>
      \(R(\lambda)\) is the reflected fraction of the incoming light at each wavelength:</p>
      <div class="eq" id="eq-reflectance">\[ R(\lambda) = \frac{\Phi_{\text{reflected}}(\lambda)}{\Phi_{\text{incident}}(\lambda)} \tag{1} \]</div>
      <p>Here \(\Phi_{\text{incident}}(\lambda)\) is the radiant flux (light power) arriving
      at wavelength λ and \(\Phi_{\text{reflected}}(\lambda)\) is what comes back, so
      \(0 \le R(\lambda) \le 1\). A spectrophotometer measures this curve for a real paint
      sample; see <a href="https://en.wikipedia.org/wiki/Spectrophotometry">Wikipedia:
      spectrophotometry</a>. Every colour you see is just this curve, weighted by the light
      source and filtered by your eye.</p>
      <figure class="learn-figure">
        %%REFLECTANCE%%
        <figcaption>Schematic reflectance curves of a blue and a yellow pigment. Not measured data — the real curves are on <a href="/spectra">/spectra</a>.</figcaption>
      </figure>
    </section>

    <section class="learn-section" id="paint-layers">
      <h2>Inside a paint layer</h2>
      <p>A dried paint film is pigment particles suspended in a transparent binder, sitting
      on paper. Light entering the film is either <strong>absorbed</strong> by a pigment
      particle or <strong>scattered</strong> back out; whatever reaches the paper is partly
      reflected back through the film again. Two numbers per wavelength capture this:
      the absorption coefficient \(K(\lambda)\) and the scattering coefficient
      \(S(\lambda)\).</p>
      <figure class="learn-figure">
        %%PAINT_LAYER%%
        <figcaption>How light interacts with a paint film on paper.</figcaption>
      </figure>
      <p><strong>Why this model?</strong> Absorbance is linear in the amount of pigment
      (Beer–Lambert), so \(K\) is proportional to the pigment concentration \(c\).
      Scattering depends on the particles too, so \(S\) is also proportional to \(c\).
      Kubelka–Munk theory then predicts the reflectance of an infinitely thick layer
      \(R_\infty(\lambda)\) from the ratio of the two:</p>
      <div class="eq" id="eq-kubelka-munk">\[ \frac{K(\lambda)}{S(\lambda)} = \frac{\bigl(1 - R_\infty(\lambda)\bigr)^2}{2\,R_\infty(\lambda)} \tag{2} \]</div>
      <p>For a <em>mixture</em> of pigments, \(K\) and \(S\) add up in proportion to each
      pigment's share \(w_i\) (with \(\sum_i w_i = 1\)):</p>
      <div class="eq" id="eq-mixing">\[ K_{\text{mix}} = \sum_i w_i\, K_i, \qquad S_{\text{mix}} = \sum_i w_i\, S_i \tag{3} \]</div>
      <p>This is the whole trick of pigment mixing: measure each pure pigment's
      \(K/S\) curve once, and any mixture's curve — hence its colour — follows from the
      weights alone.</p>
    </section>

    <section class="learn-section" id="spectrum-to-colour">
      <h2>From a spectrum to a screen colour</h2>
      <p>A spectrum becomes a colour through the CIE 1931 standard observer, which mimics
      the three cone types of the human eye with colour-matching functions
      \(\bar{x}(\lambda), \bar{y}(\lambda), \bar{z}(\lambda)\). Under a light source with
      spectrum \(I(\lambda)\) (we use daylight D65), the tristimulus values are</p>
      <div class="eq" id="eq-cie-xyz">\[ X = k \!\int R(\lambda)\, I(\lambda)\, \bar{x}(\lambda)\, d\lambda,\quad
         Y = k \!\int R(\lambda)\, I(\lambda)\, \bar{y}(\lambda)\, d\lambda,\quad
         Z = k \!\int R(\lambda)\, I(\lambda)\, \bar{z}(\lambda)\, d\lambda \tag{4} \]</div>
      <p>with \(k\) chosen so that \(Y = 1\) for a perfect white. Dropping the brightness
      \(Y\) gives the chromaticity coordinates \(x = X/(X+Y+Z)\), \(y = Y/(X+Y+Z)\),
      which is what the diagram on <a href="/cie">/cie</a> plots. From \(X, Y, Z\) a linear
      matrix gives linear RGB; the sRGB encoding above then turns it into the 8-bit values
      a screen shows. See <a href="https://en.wikipedia.org/wiki/CIE_1931_color_space">Wikipedia:
      CIE 1931</a> and <a href="https://en.wikipedia.org/wiki/SRGB">Wikipedia: sRGB</a>.</p>
    </section>

    <section class="learn-section" id="lookup-tables">
      <h2>Why PaintMix needs lookup tables</h2>
      <p>Forward direction — concentrations to colour — is cheap: weighted \(K/S\), then
      reflectance, then RGB. The inverse — given a target RGB, which concentrations produce
      it? — requires solving a small nonlinear system for every pixel, which is far too slow
      for painting. PaintMix therefore precomputes both directions into lookup tables once:
      an inverse table mapping RGB to concentrations, and a forward table mapping
      concentrations back to RGB. A colour is stored as concentrations \(\mathbf{c}\)
      plus the small signed residual, so that</p>
      <div class="eq" id="eq-latent">\[ \mathbf{x} = M(\mathbf{c}) + \mathbf{r} \tag{5} \]</div>
      <p>where \(\mathbf{x}\) is the target linear RGB, \(M\) is the forward table, and
      \(\mathbf{r}\) is what the table alone misses. Blending two colours means blending
      their latents \((\mathbf{c}, \mathbf{r})\), and the result stays exact. The tables
      and their error reports are on <a href="/tables">/tables</a>.</p>
    </section>

    <section class="learn-section" id="glossary">
      <h2>Glossary</h2>
      <p>Every term the explorer uses, in plain language. Linked from each page's
      diagnostics panel.</p>
      %%GLOSSARY%%
    </section>
        """
    return replace(html, "%%REFLECTANCE%%" => REFLECTANCE_SCHEMATIC, "%%PAINT_LAYER%%" => PAINT_LAYER_SCHEMATIC, "%%GLOSSARY%%" => glossary_html())
end
