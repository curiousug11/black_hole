# Plan: Beamer presentation

A plan for a Beamer slide deck based on the project report
(`report/report.pdf`).

**Status: built.** The deck is `presentation/slides.pdf` (30 slides), built
with the defaults proposed here: `metropolis` theme, placeholder author, no
speaker notes, no backup slides. Section 8 lists those defaults; any of them
can still be changed.

**Later change:** the LMC X-3 analysis was redone with the plain thin-disk
model only (no color correction, no power law). Slides 24–29 were rewritten
to match, so their content differs from the outline in section 5.

Differences from this plan, made while checking the rendered slides:

- **Slide 15** shows the figure beside three bullets, not across the full
  width. A full-width figure would have been limited by the slide height and
  its labels would have been about 6 pt.
- **Figure legends are shorter on the slides** than in the report, and a few
  moved, so that labels could be drawn at 7–8 pt without covering the data.
  For example, the accretion-rate figure lists Eddington ratios only; the
  accretion rates are in the table on slide 13.
- **Slide 30** lists six references, not five (Orosz et al. 2014 added for
  the LMC X-3 parameters).

## 1. Goal and assumptions

| Item | Plan | Status |
|---|---|---|
| Purpose | Present the project: the model, how it was computed, what it predicts, how it compares with real data | assumed |
| Audience | Physics/astronomy students and an instructor: know blackbody radiation and basic orbital mechanics, not accretion theory | assumed |
| Length | 30 slides, about 20–25 minutes at 45 s per slide | you asked for 25–30 slides; talk length is assumed |
| Story | One question carried through the talk: why do small black holes shine in X-rays and giant ones in ultraviolet? | proposed |
| Source of content | The rewritten report; every number on the slides is already in the report and its result files | fixed |

## 2. Deliverables

All on the `observations-comparison` branch, in a new `presentation/` folder.

| File | Content |
|---|---|
| `presentation/slides.tex` | Beamer source |
| `presentation/slides.pdf` | Compiled deck, 16:9 |
| `presentation/figures/*.pdf` | Slide versions of the figures (vector) |
| `presentation/PLAN.md` | This plan |

`README.md` gets one line pointing to the deck and the build commands.

## 3. Design

| Element | Choice | Reason |
|---|---|---|
| Theme | `metropolis` (installed), progress bar under the frame title, slide numbers as "n / N" | clean, widely used, no navigation clutter |
| Aspect ratio | 16:9 | standard for projectors and screen sharing |
| Background | white | figures have white backgrounds; avoids visible boxes |
| Text font | Latin Modern Sans (Beamer default with `lmodern`) | compiles with pdfLaTeX, no extra fonts needed |
| Math font | serif Computer Modern (`\usefonttheme[onlymath]{serif}`) | matches the report's equations and the math in the figures |
| Colors | blue `#2a78d6` for stellar-mass, orange `#eb6834` for supermassive, as in every figure; orange doubles as the alert color | one color code across slides and plots |
| Section pages | none; sections appear only in the PDF outline | keeps the count at 30 content slides |
| Text density | at most 4–5 short bullets per slide; one idea per slide; each figure slide ends with a one-line takeaway | readable from the back of a room |
| Overlays | none (no step-by-step reveals) | simpler to present and to print |

## 4. Figures

The report figures are sized for a printed page. On a slide their labels would
be about 6 pt, too small to read when projected. So the plan is to regenerate
them in a slide style, using the same plotting code.

**How.** Add a `--style slides` option to `report/make_figures.py`:

- Latin Modern Sans text, Computer Modern math
- smaller canvases, so labels come out at about 8 pt on the slide
- output to `presentation/figures/`
- the quasar-slope figure (2 rows × 3 panels) saved as two files, one per row,
  so each row gets its own slide

The report figures are not touched. After generating, I will check every slide
figure by eye for overlapping labels, as I did for the report, and fix any in
the plotting code.

| Slide figure | From | Used on slide |
|---|---|---|
| Temperature profiles | `fig1` | 6 |
| Ring decomposition | `fig8` | 8 |
| Convergence | `fig7` | 11 |
| Check against agnpy | `fig9` | 12 |
| Stellar vs supermassive spectra | `fig2` | 14 |
| Mass sequence | `fig3` | 15 |
| Accretion-rate sequence | `fig4` | 16 |
| Scaling relations | `fig5` | 17 |
| Observed flux vs inclination | `fig6` | 18 |
| Composite quasar | `obs1` | 21 |
| Quasar slopes, distributions | `obs2`, top row | 22 |
| Quasar slopes, trend with T_max | `obs2`, bottom row | 23 |
| LMC X-3 spectrum and fit | `obs3` | 25 |
| LMC X-3 hardening factor and flux–temperature | `obs4` | 26 |

**Drawn in TikZ** (no data, schematic only):

| Diagram | Slide |
|---|---|
| Tilted glowing disk around a black hole, hot (white) inside to cool (red) outside | 1, 2 |
| Face-on disk divided into concentric rings | 4 |
| Three-box pipeline: agnpy T(r) → astropy B_ν(T) → ring sum | 10 |
| Observer geometry: disk, its axis, line of sight, angle i | 18 |

## 5. Slide-by-slide outline

Layouts: **F+T** = figure on the left (about 60% of the width), bullets on the
right. **F** = figure across the slide with a takeaway line under it.
**T** = text or equations only. **Tab** = table.

### Part 1: The question (slides 1–3)

| # | Title | Layout | Content |
|---|---|---|---|
| 1 | *Thermal Emission from Thin Accretion Disks around Black Holes* | title | Title, subtitle ("Scaling with mass and accretion rate, and a test against observations"), author, date. Small disk schematic. |
| 2 | Black holes are dark; their surroundings are not | F+T | Disk schematic. Gas spiraling inward heats up and radiates. Stellar-mass black holes (about 10 M☉) are X-ray sources; supermassive ones (10⁶–10¹⁰ M☉) are ultraviolet sources. **Same physics, different colors: why?** |
| 3 | Four questions | T | (1) How do M and Ṁ set temperature, spectral peak and luminosity? (2) Why X-rays for one and ultraviolet for the other? (3) What does an observer measure? (4) Does the model match real quasars and a real stellar-mass black hole? |

### Part 2: The thin-disk model (slides 4–9)

| # | Title | Layout | Content |
|---|---|---|---|
| 4 | The Shakura–Sunyaev thin disk | F+T | Ring schematic. Assumptions: steady; geometrically thin (H ≪ r); optically thick, so each ring is a blackbody; inner edge at the innermost stable orbit, r_in = 6 GM/c². |
| 5 | Energy balance sets the temperature | T | Dissipation per unit area D(r) = 3GMṀ/(8πr³)·[1 − √(r_in/r)]. Blackbody: σT⁴ = D. Result T(r). Note: independent of viscosity, which is why the model is predictive. |
| 6 | Temperature profile | F+T | `fig1`. Falls as r^(−3/4) far out; zero at the inner edge; maximum T_max = 0.488 T* at r = (49/36) r_in. Same shape for both black holes, different normalization. |
| 7 | Luminosity and the Eddington ratio | T | L = GMṀ/(2r_in) = Ṁc²/12: depends on Ṁ only. Eddington ratio ℓ = L/L_Edd. Boxed: T_max ≈ 4.4×10⁶ K (M/10 M☉)^(−1/4) (ℓ/0.1)^(1/4). Why bigger means cooler: L ∝ M but area ∝ M². |
| 8 | From rings to a spectrum | F+T | `fig8`. L_ν = 2π Σ B_ν(T_k) A_k. Hot inner rings give the high frequencies; large cool outer rings give the low ones. The sum is much broader than one blackbody. |
| 9 | Three spectral regimes | T | Low frequency: ν² (Rayleigh–Jeans). Middle: ν^(1/3), with the two-line derivation from T ∝ r^(−3/4). High frequency: exponential cutoff set by T_max. Peak of νL_ν at hν = 2.47 kT_max. |

### Part 3: Computing it (slides 10–12)

| # | Title | Layout | Content |
|---|---|---|---|
| 10 | Implementation | F+T | Pipeline diagram. T(r) from `agnpy` (Nigro et al. 2022); Planck function and constants from `astropy`; our own sum over 2000 log-spaced rings. Why our own: agnpy integrates over 100 linearly spaced radii, too coarse for a disk spanning 6 to 10⁵ GM/c². |
| 11 | Validation | Tab+F | Left: five checks (Stefan–Boltzmann integral; exact luminosity to 5×10⁻⁶; slopes ν^2.00 and ν^0.33; scalings M^(−0.2500), Ṁ^(0.2500)). Right: `fig7`, error falling as N⁻². |
| 12 | Check against agnpy | F | `fig9`. Agrees to 0.1% for compact disks; agnpy misses the peak for large disks. Takeaway: same model, better integration. |

### Part 4: What the model predicts (slides 13–19)

| # | Title | Layout | Content |
|---|---|---|---|
| 13 | Two representative systems | Tab | 10 M☉ at 8 kpc, i = 60° and 10⁸ M☉ at 100 Mpc, i = 30°, both at ℓ = 0.1. Rows: Ṁ, L, T_max, peak energy/wavelength, bolometric flux. |
| 14 | X-rays for one, ultraviolet for the other | F+T | `fig2`. Peaks at 0.94 keV and 742 Å. Ratio of peak frequencies = (10⁷)^(1/4) = 56. Identical spectral shape. **This answers the opening question.** |
| 15 | Eight decades in mass | F | `fig3`. Luminosity rises ∝ M; peak slides from X-rays to far ultraviolet as M^(−1/4). |
| 16 | Changing the accretion rate | F | `fig4`. L ∝ Ṁ, but ν_peak ∝ Ṁ^(1/4): 100× more accretion shifts the peak only 3.2× (0.53 → 1.67 keV). |
| 17 | Scaling relations | F | `fig5`, with the two formulas underneath: L = Ṁc²/12 and hν_peak ≈ 0.94 keV (M/10 M☉)^(−1/4) (ℓ/0.1)^(1/4). |
| 18 | What an observer measures | F+T | `fig6` plus geometry sketch. F_ν ∝ cos i / D². Inclination changes brightness, not shape. Assuming isotropic emission gives L_iso = 2 cos i · L. |
| 19 | Reading a spectrum backwards | T | Luminosity → Ṁ. Peak → Ṁ/M². Both → M = (c²/G)·[L/(48πσT*⁴)]^(1/2). This is the idea behind continuum fitting. Caveats that lead into Part 5: need true L (distance, inclination) and true temperature (not a perfect blackbody). |

### Part 5: Comparison with observations (slides 20–26)

| # | Title | Layout | Content |
|---|---|---|---|
| 20 | Three data sets | Tab | SDSS composite quasar spectrum (2204 quasars); SDSS DR7 catalog (about 10⁵ quasars with mass, Eddington ratio, continuum slopes); 65 RXTE spectra of LMC X-3. One line each on what is tested. |
| 21 | An average quasar | F+T | `obs1`. Right general shape: blue continuum turning over in the far ultraviolet. But too blue: slope α_ν = −0.24 (model) vs −0.47 (data). Gap widens beyond 5000 Å, where host-galaxy starlight contributes. |
| 22 | 100,000 quasars, one prediction each | F | `obs2` top row. Each quasar compared with the disk for its own M and ℓ. Fraction redder than predicted: 48% (far UV), 86% (near UV), 88% (optical). |
| 23 | The trend that isn't there | F | `obs2` bottom row. Model: slope should depend strongly on T_max. Data: nearly flat. Mass errors (≥0.4 dex) move T_max by only 0.1 dex, so they cannot explain it. |
| 24 | A cleaner test: LMC X-3 | T | Known independently: M = 6.98 ± 0.56 M☉, i = 69.2°, D = 48.1 kpc, so r_in = 62 km with no freedom. Data: RXTE, 3–20 keV, 1996–1999. Model: disk + power law, with each ring a color-corrected blackbody f_col⁻⁴ B_ν(f_col T). Free: Ṁ, f_col, power-law norm and index. |
| 25 | The model fits | F+T | `obs3`. 48 thermal-state spectra; median χ²/dof = 0.79. With pure blackbody rings (f_col = 1): 117. With f_col fixed at 1.7: 3.3. |
| 26 | One number, constant, as predicted | F | `obs4`. f_col = 1.81 ± 0.03 (scatter) ± 0.09 (systematic); theory says about 1.7. Flux ∝ T^4.4, close to T⁴: the inner edge stays put. |

### Part 6: Discussion and conclusions (slides 27–30)

| # | Title | Layout | Content |
|---|---|---|---|
| 27 | What works and what doesn't | T, two columns | Left, **stellar-mass: success**: shape and normalization of real spectra, one extra number with its expected value. Right, **quasars: partial**: far-UV slope and the existence of the blue bump, but too red and too uniform. Candidate causes: host starlight, dust, blended line emission, or an outer disk that does not follow T ∝ r^(−3/4). |
| 28 | What the model leaves out | T | General relativity and spin (efficiency 5.7–42% vs our 8.3%); Doppler boosting and light bending; real disk atmospheres; corona, jets, dust; breaks down near the Eddington limit. |
| 29 | Conclusions | T | (1) One temperature scale, T_max ∝ (Ṁ/M²)^(1/4). (2) Factor 56 between 0.94 keV and 742 Å is (10⁷)^(1/4). (3) L gives Ṁ; L plus peak gives M. (4) Quasars: far-UV slope matches, 86–88% too red at longer wavelengths. (5) LMC X-3: good fits with f_col = 1.81 ± 0.09. |
| 30 | Thank you | T | Code, data and report locations in the repository. Five key references (Shakura & Sunyaev 1973; Nigro et al. 2022; Vanden Berk et al. 2001; Shen et al. 2011; Steiner et al. 2014). |

## 6. Build steps

1. Extend `report/make_figures.py` with the slide style; generate
   `presentation/figures/`.
2. Inspect all slide figures; fix label collisions in the plotting code.
3. Write `presentation/slides.tex`.
4. Compile with `latexmk -pdf`; fix every warning and overfull box.
5. Render all 30 slides to images and check each one for overflow, cramped
   text and figure legibility.
6. Update `README.md` and `.gitignore`; commit and push.

Rebuild commands, once done:

```bash
python report/make_figures.py --style slides     # about 2 min
cd presentation && latexmk -pdf slides.tex
```

## 7. Checks before calling it done

- Every number on a slide matches the report.
- No overfull boxes or LaTeX warnings.
- No slide has more than five bullets or text below about 9 pt outside figures.
- Figure labels are legible at slide size (checked on rendered images).
- The existing tests still pass and the report figures are unchanged.

## 8. Decisions for you

The deck was built with the first option in each item below.

1. **Talk length.** I assumed 20–25 minutes. For a 10–12 minute slot, 30
   slides is too many to present; I would cut to about 15 and move the rest to
   backup.
2. **Author, course and date for the title slide.** The report still says
   "[Author name(s)]". Tell me what to put, or I will leave the same
   placeholder.
3. **Theme.** `metropolis` as described, or a classic Beamer theme (such as
   Madrid) if your department expects that look.
4. **Speaker notes.** I can add two or three sentences of talking points per
   slide, hidden in the normal PDF and available in a second notes PDF. Not
   included unless you want them.
5. **Backup slides.** Candidates after slide 30, not counted in the total: the
   f_col systematics table, and the full derivation of the ν^(1/3) law.
