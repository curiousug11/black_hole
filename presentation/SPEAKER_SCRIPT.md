# Speaker script

For the slides in `presentation/slides.pdf` (30 slides, 16:9). The full talk
runs about **22½ minutes**.

## How to use this script

Each slide has five parts:

- **On screen**: what the audience sees, so you can check the slide is up.
- **Say**: suggested words. They are written to be spoken, not read
  verbatim; the numbers in bold are the ones worth saying exactly.
- **Point to**: where to direct attention in a figure.
- **Transition**: the line that leads into the next slide.
- **If asked**: short answers to likely questions about that slide. More are
  in the [question bank](#question-bank) at the end.

Times are targets at a relaxed pace (about 130 words per minute). The
cumulative clock at the end of each heading shows where you should be when
you leave that slide.

### Saying the symbols aloud

| Written | Say |
|---|---|
| $M$, $\dot M$ | "M", "M dot" or "the accretion rate" |
| $M_\odot$ | "solar masses" |
| $T_{\max}$, $T_*$ | "T max", "T star" |
| $\nu$, $\nu L_\nu$ | "nu", "nu L nu" |
| $\ell$, $L/L_{\rm Edd}$ | "the Eddington ratio" |
| $r_{\rm g}$, $r_{\rm in}$ | "gravitational radius", "inner radius" |
| Å | "angstroms" |
| $\chi^2/\text{dof}$ | "chi-squared per degree of freedom" |
| agnpy | "A-G-N-pie" |
| LMC X-3 | "L-M-C X-three" |
| RXTE | "R-X-T-E", or "the Rossi X-ray Timing Explorer" the first time |

### Timing plan

| Part | Slides | Time | Clock at end |
|---|---|---|---|
| 1. The question | 1–3 | 1:45 | 1:45 |
| 2. The thin-disk model | 4–9 | 5:20 | 7:05 |
| 3. Computing it | 10–12 | 1:55 | 9:00 |
| 4. What the model predicts | 13–19 | 4:55 | 13:55 |
| 5. Comparison with observations | 20–26 | 5:50 | 19:45 |
| 6. Discussion and conclusions | 27–30 | 2:45 | 22:30 |

If you are running late, see [Cutting for time](#cutting-for-time).

---

## Part 1. The question

### Slide 1. Title (0:20 · clock 0:20)

**On screen:** title, subtitle, author, date, a glowing disk around a black
hole.

**Say:**
> Thank you. My project is about the light that comes from gas falling into
> black holes: how much there is, what color it is, and how both depend on
> the mass of the black hole and on how fast it is fed. I will build the
> standard model, compute it, and then test it against real data.

**Transition:** "Let's start with why this is interesting at all."

---

### Slide 2. Black holes are dark; their surroundings are not (0:50 · clock 1:10)

**On screen:** disk drawing; stellar-mass black holes are X-ray sources,
supermassive ones are ultraviolet sources.

**Say:**
> Black holes themselves emit nothing we can see. But gas that spirals into
> one heats up enormously before it crosses the horizon, and that gas is
> among the brightest things in the universe.
>
> There are two very different kinds of black hole that do this. Stellar-mass
> black holes, about **ten solar masses**, sit in binary systems in our
> galaxy, and they shine mostly in **X-rays**. Supermassive black holes, a
> **million to ten billion** solar masses, sit in the centers of galaxies, and
> as quasars they shine mostly in the **ultraviolet**.
>
> The physics of the gas is thought to be the same in both. So why the
> different colors? That is the question that runs through this talk.

**Point to:** the blue words (stellar-mass, X-ray), then the orange words
(supermassive, ultraviolet). This color code is used on every slide.

**Transition:** "I'll break that into four questions."

---

### Slide 3. Four questions (0:35 · clock 1:45)

**On screen:** four numbered questions.

**Say:**
> First, how do the mass and the accretion rate set the temperature of the
> disk, where its spectrum peaks, and how bright it is? Second, why does that
> put stellar-mass black holes in X-rays and supermassive ones in the
> ultraviolet? Third, what does a telescope actually measure, given the
> distance and the angle we view the disk from? And fourth, the real test:
> does the model describe real quasars and a real stellar-mass black hole?
>
> The first three are about the model. The fourth is about nature.

**Transition:** "So, the model."

---

## Part 2. The thin-disk model

### Slide 4. The Shakura–Sunyaev thin disk (0:55 · clock 2:40)

**On screen:** face-on disk as concentric rings, hot in the middle; four
assumptions.

**Say:**
> The standard description is the thin disk of Shakura and Sunyaev from
> 1973. It makes four assumptions.
>
> The disk is **steady**: gas flows through it at a constant rate, M dot.
> It is **geometrically thin**: much thinner than it is wide, with the gas on
> circular, Keplerian orbits. It is **optically thick**: light cannot escape
> from deep inside, so each patch of the surface glows as a blackbody. And it
> **ends at the innermost stable circular orbit**. Inside that radius, gas
> cannot orbit; it falls straight in without radiating. For a non-rotating
> black hole that radius is **six gravitational radii**, where one
> gravitational radius is G M over c squared.
>
> So we can picture the disk as a set of rings, hot near the center and
> cooler farther out.

**Point to:** the rings, from the pale center to the dark red edge.

**If asked:** *Why six gravitational radii?* It is the innermost stable
circular orbit of a non-rotating (Schwarzschild) black hole in general
relativity. A spinning black hole moves it inward (slide 28).

**Transition:** "The temperature of each ring follows from energy
conservation."

---

### Slide 5. Energy balance sets the temperature (1:00 · clock 3:40)

**On screen:** dissipation rate $D(r)$; temperature profile $T(r)$; takeaway
that the result does not depend on viscosity.

**Say:**
> As gas moves inward it loses gravitational energy. Friction between
> neighboring rings, the viscosity, turns that energy into heat.
> Conservation of mass and angular momentum give the heat released per unit
> area of the disk: this expression D of r. It falls steeply with radius, as
> one over r cubed, and the bracket makes it vanish at the inner edge.
>
> Because the disk is optically thick, it radiates that heat as a blackbody:
> sigma T to the fourth equals D. Taking the fourth root gives the
> temperature at every radius.
>
> The key point is at the bottom. The answer does not depend on the
> viscosity, which nobody knows how to calculate from first principles. The
> viscosity sets how fast gas moves through the disk, but in a steady state
> energy conservation alone fixes how much heat comes out. That is what makes
> this model predictive.

**If asked:** *Where does the bracket come from?* From assuming the viscous
torque vanishes at the inner edge, because the gas inside falls in freely.

**Transition:** "Here is what that temperature profile looks like."

---

### Slide 6. Temperature profile (0:50 · clock 4:30)

**On screen:** temperature against radius for the two black holes, on
log–log axes.

**Say:**
> Radius is on the horizontal axis, in gravitational radii; temperature is on
> the vertical axis. Blue is a ten-solar-mass black hole, orange a hundred
> million solar masses, both fed at the same fraction of their maximum rate.
>
> Far out, the temperature falls as r to the minus three-quarters: a straight
> line on this plot. Near the center it turns over and drops to zero at the
> inner edge. The hottest gas sits just outside, at forty-nine
> thirty-sixths of the inner radius, about eight gravitational radii.
>
> Notice that the two curves have exactly the same shape. Only the height
> differs, by a large factor: the small black hole reaches **four million
> kelvin**, the big one only **about eighty thousand**.

**Point to:** the straight dotted lines (the pure power law), then the peak
dots, then the vertical gap between the two curves.

**Transition:** "Why is the big one so much cooler? To see that, we need the
luminosity."

---

### Slide 7. Luminosity and the Eddington ratio (1:00 · clock 5:30)

**On screen:** $L = \dot M c^2/12$; definition of the Eddington ratio; the
temperature scale formula; "more massive black holes have cooler disks".

**Say:**
> Adding up the heat from all the rings gives the luminosity: M dot c squared
> over twelve. About eight percent of the rest-mass energy of the gas comes
> out as light. Notice that the mass of the black hole does not appear.
>
> A natural unit for the luminosity is the Eddington luminosity, where
> radiation pressure on the gas balances gravity. It is proportional to the
> mass. We describe how fast a black hole is fed by its Eddington ratio, L
> over L Eddington.
>
> Put that into the temperature and you get this formula. At a fixed
> Eddington ratio, T max goes as **M to the minus one quarter**: more massive
> black holes have cooler disks.
>
> The reason is geometric. Feed a black hole ten times more massive at the
> same Eddington ratio and it is ten times more luminous. But the disk is ten
> times larger in radius, so a hundred times larger in area. Each square meter
> has to radiate less, so it is cooler.

**If asked:** *Why one-twelfth?* The disk radiates half of the gravitational
energy released down to six gravitational radii; the other half is kept as
orbital kinetic energy and carried into the black hole. Half of one-sixth is
one-twelfth.

**Transition:** "Next, how the rings add up to a spectrum."

---

### Slide 8. From rings to a spectrum (0:45 · clock 6:15)

**On screen:** spectrum split into eight groups of rings, with the total in
black.

**Say:**
> Each ring is a blackbody at its own temperature. To get the spectrum of the
> disk we add them up, each weighted by its area.
>
> Here the two thousand rings are grouped into eight zones. The dark curves
> on the right are the hot inner rings: small, but hot, so they produce the
> highest frequencies. The pale curves on the left are the outer rings: cool,
> but large, so they dominate at low frequencies.
>
> The black curve is the total. It is much broader than any single
> blackbody.

**Point to:** a dark curve on the right, a pale one on the left, then the
black envelope.

**Transition:** "That broad shape has three distinct parts."

---

### Slide 9. Three spectral regimes (0:50 · clock 7:05)

**On screen:** table of three regimes; short derivation of the $\nu^{1/3}$
law; takeaway that the peak is at $h\nu = 2.47\,kT_{\max}$.

**Say:**
> At low frequencies every ring is in its Rayleigh–Jeans tail, and the
> spectrum rises as nu squared. At high frequencies only the hottest gas
> contributes, and the spectrum is cut off exponentially.
>
> In between is the signature of a disk: the luminosity rises as nu to the
> **one-third**. Each frequency is dominated by the ring whose temperature
> matches it, and with temperature falling as r to the minus three-quarters,
> a change of variables gives nu to the one-third.
>
> The important consequence is at the bottom. The shape of the spectrum is
> the same for every disk once you measure frequency in units of T max. The
> power always peaks at **h nu equals 2.47 k T max**. So mass and accretion
> rate only move the spectrum around; they never change its shape.

**If asked:** *Do we see the nu to the one-third in real objects?* Rarely
cleanly; other emission and the finite size of the disk get in the way. It
does appear in our model (slide 11) when the disk is made large.

**Transition:** "Now, how we computed all this."

---

## Part 3. Computing it

### Slide 10. Implementation (0:40 · clock 7:45)

**On screen:** three boxes: agnpy (temperature) → astropy (blackbody) → our
ring sum.

**Say:**
> We did not write the physics from scratch. The temperature profile comes
> from **agnpy**, a published, peer-reviewed Python package for the emission
> of active galaxies. The Planck function and all physical constants come
> from **astropy**.
>
> What we add is the sum over the disk: **two thousand rings**, spaced
> logarithmically from six to a hundred thousand gravitational radii, so
> every factor of ten in radius gets the same resolution.
>
> We need our own sum because agnpy integrates over a hundred equally spaced
> radii. For a disk this large those points are a thousand gravitational
> radii apart, which skips the hot inner region entirely.

**Transition:** "Before trusting the results, we checked the code."

---

### Slide 11. Validation (0:40 · clock 8:25)

**On screen:** five checks against exact results; convergence plot.

**Say:**
> Every check here compares the code with a result known exactly. The total
> luminosity matches the exact formula to **five parts in a million**. The
> spectral slopes come out as nu to the 2.00 and nu to the 0.33. And the
> scaling with mass and accretion rate comes out as exactly one quarter.
>
> The plot on the right shows the error against the number of rings. It falls
> as one over N squared, as expected. A hundred rings would already be good to
> a fifth of a percent; two thousand is far more than enough.

**Point to:** the straight descending line, and where it crosses the
right-hand edge.

**Transition:** "We also checked against agnpy's own calculation."

---

### Slide 12. Check against agnpy (0:35 · clock 9:00)

**On screen:** (a) spectra from our sum and from agnpy; (b) their ratio for
four disk sizes.

**Say:**
> For a small disk, where agnpy's coarse grid is good enough, the two
> calculations agree to **a tenth of a percent**: the blue solid and dashed
> curves lie on top of each other. So we are computing the same model as the
> published package.
>
> For our full-size disk, the orange curves, agnpy's dashed spectrum loses
> the peak completely. The right panel shows the agreement failing as the
> disk gets larger. Same model, better integration.

**Point to:** the overlapping blue curves; the orange dashed curve dropping
away before the peak.

**Transition:** "With a working model, let's see what it predicts."

---

## Part 4. What the model predicts

### Slide 13. Two representative systems (0:40 · clock 9:40)

**On screen:** table comparing a 10 and a $10^8$ solar-mass black hole.

**Say:**
> Throughout, I'll compare two systems, both fed at **ten percent** of their
> Eddington luminosity. A ten-solar-mass black hole at eight kiloparsecs, like
> an X-ray binary in our galaxy, and a hundred-million-solar-mass black hole
> at a hundred megaparsecs, like a nearby quasar.
>
> The big one is ten million times more luminous. Yet its disk peaks at
> **eighty thousand kelvin**, against **four million** for the small one. The
> peaks come out at **0.94 kiloelectronvolts** and **742 angstroms**.
>
> And because the quasar is so much farther away, the flux we receive from
> it is actually ten times smaller.

**Transition:** "Let's look at those two spectra side by side."

---

### Slide 14. X-rays for one, ultraviolet for the other (0:55 · clock 10:35)

**On screen:** the two spectra on the same axes, with infrared, ultraviolet
and X-ray bands shaded; the ratio $(10^7)^{1/4} = 56$.

**Say:**
> Frequency runs along the bottom, photon energy along the top. The shaded
> bands mark the infrared and the ultraviolet; X-rays are on the right.
>
> The blue spectrum, ten solar masses, peaks in soft X-rays. The orange
> spectrum, a hundred million solar masses, peaks in the far ultraviolet. The
> two curves have exactly the same shape, just shifted.
>
> The shift between the peaks is a factor of **fifty-six**, which is ten
> million to the one-quarter: the ratio of the masses, to the minus one
> quarter.
>
> So this answers the opening question. There is no new physics for big
> black holes. The same disk, scaled up in mass, is simply cooler, and its
> light moves from X-rays to the ultraviolet.

**Point to:** the two peak dots, then the gap between them.

**Transition:** "Here is the same thing across the full range of masses."

---

### Slide 15. Eight decades in mass (0:35 · clock 11:10)

**On screen:** spectra from 10 to $10^9$ solar masses; dashed line through
the peaks.

**Say:**
> From ten to a billion solar masses, at the same Eddington ratio. Each step
> up in mass makes the disk more luminous in proportion, and moves the peak to
> lower frequency as M to the minus one quarter. The dashed line traces the
> peaks as they slide from soft X-rays to the far ultraviolet.

**Transition:** "What if we keep the mass fixed and change the feeding
rate instead?"

---

### Slide 16. Changing the accretion rate (0:40 · clock 11:50)

**On screen:** spectra for Eddington ratios 0.01 to 1, for both black holes.

**Say:**
> Here the Eddington ratio goes from one percent to a hundred percent, so the
> accretion rate changes by a factor of a hundred.
>
> The luminosity rises by the full factor of a hundred. But the peak barely
> moves: by a factor of **3.2**, because it goes as the fourth root. For the
> stellar-mass black hole, the peak only moves from half a kiloelectronvolt to
> 1.7.
>
> That fourth root is why all black hole binaries in this state have
> temperatures near one kiloelectronvolt, however bright they are.

**Transition:** "The scaling relations, all in one place."

---

### Slide 17. Scaling relations (0:30 · clock 12:20)

**On screen:** three panels of scaling relations; the two summary formulas.

**Say:**
> Panel a: the peak frequency falls as M to the minus a quarter. Panel b: it
> rises as the accretion rate to the plus a quarter. Panel c: the luminosity
> depends only on the accretion rate; black holes of all masses fall on the
> same line.
>
> These two formulas summarize everything so far.

**Transition:** "So far this is what the disk emits. What does an observer
receive?"

---

### Slide 18. What an observer measures (0:45 · clock 13:05)

**On screen:** observed spectra for four viewing angles; sketch of the
viewing angle $i$; the flux formula.

**Say:**
> We see the disk from a distance D and at some angle i to its axis. A flat
> disk seen at an angle looks smaller by the cosine of that angle, so the
> flux goes as **cosine i over D squared**.
>
> The four curves are viewing angles from face-on to nearly edge-on. Tilting
> the disk makes it fainter, by a factor of eleven at eighty-five degrees, but
> the shape of the spectrum does not change.
>
> One trap: if you assume the disk shines equally in all directions, you get
> its luminosity wrong by a factor of two cosine i, up to a factor of two too
> high for a disk seen face-on.

**Point to:** the thick curve (the angle used in the table), then the faint
near-edge-on curve.

**If asked:** *Is it really just cosine i?* In this model, yes. In reality,
relativistic effects near the black hole also change the shape with angle
(slide 28).

**Transition:** "Which leads to the useful question: can we run this
backwards?"

---

### Slide 19. Reading a spectrum backwards (0:50 · clock 13:55)

**On screen:** luminosity gives $\dot M$; peak gives $\dot M/M^2$; together
they give $M$.

**Say:**
> Suppose we observe a disk. Its luminosity tells us the accretion rate, and
> nothing about the mass. Its peak tells us the temperature, which depends on
> the combination M dot over M squared. Neither alone gives the mass, but
> together they do: this formula.
>
> On spectra made by our own model, this recovers the mass to better than a
> tenth of a percent. This is the idea behind continuum fitting, which is
> used to study real black holes.
>
> But on real data two things can go wrong. We need the true luminosity, which
> depends on the distance and the viewing angle. And we need the true
> temperature, which we only get if the disk really is a blackbody. Keep that
> second point in mind; it comes back in a few minutes.

**Transition:** "Now the real test: observations."

---

## Part 5. Comparison with observations

### Slide 20. Three data sets (0:30 · clock 14:25)

**On screen:** table of the three data sets.

**Say:**
> We use three public data sets. Two are about quasars: the average spectrum
> of more than two thousand quasars from the Sloan Digital Sky Survey, and a
> catalog of about a hundred thousand individual quasars with their masses
> and accretion rates. The third is a stellar-mass black hole, LMC X-3: sixty-
> five X-ray spectra from the RXTE satellite.

**Transition:** "Let's start with the average quasar."

---

### Slide 21. An average quasar (0:50 · clock 15:15)

**On screen:** SDSS composite spectrum (blue) against the disk model
(orange).

**Say:**
> The blue curve is the average spectrum of two thousand two hundred quasars.
> The sharp spikes are emission lines from gas around the black hole; ignore
> those and look at the smooth continuum underneath. The orange curve is the
> disk of a typical quasar in the catalog, a **billion solar masses** at
> seventeen percent of Eddington, matched to the data at 1350 angstroms.
>
> The overall shape is right: a blue continuum that rises toward the
> ultraviolet and turns over. That turnover is the "big blue bump" that
> first suggested quasars are powered by disks.
>
> But the model is too blue. Its slope between the two gray windows is
> **minus 0.24**; the data give **minus 0.47**. And the gap grows toward the
> red. Beyond about 5000 angstroms, light from the stars of the host galaxy
> adds to the spectrum, which the model doesn't include.

**Point to:** the two gray vertical bars (where the slopes are measured);
the gap between orange and blue on the right.

**Transition:** "An average can hide a lot, so let's look at individual
quasars."

---

### Slide 22. 100,000 quasars, one prediction each (0:55 · clock 16:10)

**On screen:** histograms of observed slopes (blue) and predicted slopes
(orange outline) in three wavelength windows; table of the fraction redder
than predicted.

**Say:**
> For every quasar, the catalog gives a mass, an accretion rate, and the slope
> of its continuum in three wavelength windows. So for each one we can
> compute the slope its own disk should have and compare.
>
> The filled blue histograms are what is observed; the orange outlines are
> what the model predicts for the same quasars. More negative means bluer.
>
> In the far ultraviolet, on the left, they agree: the same center, a similar
> width. In the near ultraviolet and the optical they do not. There, **86 and
> 88 percent** of quasars are redder than the disk predicted for them.

**Point to:** the overlapping left panel, then the clear offset in the
middle and right panels.

**Transition:** "And there is a second, deeper problem."

---

### Slide 23. The trend that isn't there (0:50 · clock 17:00)

**On screen:** observed median slope (blue points) against predicted
temperature, with the model curve (orange).

**Say:**
> Here each panel sorts the quasars by the temperature their disk should
> have. The orange curve is the prediction: hotter disks should look bluer,
> cooler ones much redder. The blue points are what quasars actually do. They
> are nearly flat.
>
> So the agreement we saw in the far ultraviolet is partly a coincidence: it
> is just where the orange curve happens to cross the blue points.
>
> Could errors in the masses wash out the trend? Quasar masses are uncertain
> by a factor of two and a half. But the temperature goes as the mass to the
> minus one quarter, so that becomes only about twenty-five percent in
> temperature. That is far too small to flatten the trend. Something other
> than a bare disk is shaping these spectra.

**If asked:** *What is it, then?* We don't identify it. The candidates are
on slide 27: starlight from the host galaxy, dust, emission from gas near the
disk, or an outer disk that doesn't follow the simple temperature law.

**Transition:** "Quasars come with a lot of uncertainties. A cleaner test
would use a black hole whose mass we already know."

---

### Slide 24. A cleaner test: LMC X-3 (0:50 · clock 17:50)

**On screen:** the known mass, inclination and distance; the data; the model
and two fits.

**Say:**
> LMC X-3 is a black hole in a binary system in the Large Magellanic Cloud.
> It is a good test because we know it independently. From the orbit of its
> companion star, its mass is **seven solar masses**, measured to eight
> percent, and we know the angle we view it from and its distance. So the
> model's inner edge is fixed at **62 kilometers**, with nothing left to
> adjust.
>
> We fit sixty-five X-ray spectra from RXTE, passing the model through the
> detector's response so we compare like with like.
>
> We use the thin disk exactly as it stands: pure blackbody rings, nothing
> added. And we fit it twice. In fit A the mass is fixed at the measured
> value, and only the accretion rate is free: a direct test. In fit B we also
> let the mass float, to ask what mass the model would need.

**Transition:** "Here is what fit A gives."

---

### Slide 25. With the measured mass, the model fails (0:55 · clock 18:45)

**On screen:** one spectrum with both fits and residuals; table of the
median chi-squared per degree of freedom.

**Say:**
> The black crosses are the data. The orange curve is fit A, with the
> measured mass. It doesn't come close: it is too high at low energies and
> falls far below the data at high energies, a factor of six short at ten
> kiloelectronvolts. The fit quality, chi-squared per degree of freedom,
> should be about one for a good fit. Fit A gives a median of **528**. It
> fails on every one of the sixty-five spectra.
>
> The reason is simple. A disk around a seven-solar-mass black hole that is
> bright enough to give the flux we see is too cool to give the X-rays we
> see.
>
> The blue curve is fit B, with the mass free. It goes right through the
> data, and the residuals below are just noise. Fit B works for twenty
> spectra. The other forty-five have extra high-energy emission, a hard tail,
> that no disk can produce.

**Point to:** the orange curve diverging from the crosses above 10 keV; the
blue curve tracking them; the flat residuals.

**If asked:** *What is the hard tail?* Almost certainly a hot corona of
electrons above the disk that scatters disk photons up to higher energies.
It is not part of the thin-disk model.

**Transition:** "So what mass does the model need?"

---

### Slide 26. The mass the disk needs (1:00 · clock 19:45)

**On screen:** (a) fitted mass against luminosity, with the measured mass as
an orange band; (b) flux against temperature; $M_{\rm fit} = 2.09$ vs
$M_{\rm dyn} = 6.98$.

**Say:**
> In the left panel, the orange band is the measured mass, seven solar
> masses. The blue points are the masses fit B needs for the twenty good
> spectra. They all agree with each other, at **2.1 solar masses**, and they
> are a factor of **3.3 below** the real mass. Changing the distance and
> angle within their errors moves this by only a tenth of a solar mass.
>
> There is good news in the right panel. As LMC X-3 brightens and fades, the
> flux goes as the temperature to the **4.2**, close to the fourth power you
> expect if the inner edge of the disk stays at a fixed radius. So the
> structure of the model is right: a disk with a stable inner edge.
>
> What is wrong is the temperature. A mass 3.3 times too small means the disk
> looks about **1.8 times hotter** than a blackbody disk of its real size and
> brightness.

**Point to:** the gap between the blue points and the orange band; then the
points following the dashed line on the right.

**If asked:** *Could LMC X-3 really be 2 solar masses?* No. The dynamical
mass is independent and precise to 8 percent. Also, at 2.1 solar masses the
fitted luminosity would be above the Eddington limit, where the thin-disk
model no longer applies. The 2.1 is the mass a blackbody disk would need,
not a measurement.

**Transition:** "Let me pull the observational results together."

---

## Part 6. Discussion and conclusions

### Slide 27. What works and what doesn't (0:55 · clock 20:40)

**On screen:** two columns: stellar-mass black hole (shape right,
temperature wrong) and quasars (partial success), with possible causes.

**Say:**
> For the stellar-mass black hole, the model gets the shape right and the
> temperature wrong. The disk really is about 1.8 times hotter than a
> blackbody. That is not a surprise: in the hot inner disk, electrons scatter
> the light on its way out, which makes it look hotter by a factor of about
> **1.7**. Relativity near the black hole adds to that. Neither is in our
> model.
>
> For quasars, the model explains the blue bump and the far-ultraviolet slope.
> But real quasars are too red and too uniform. The likely culprits are light
> that does not come from the disk: starlight from the host galaxy, dust that
> reddens the light, and emission from gas around the disk. Or the outer disk
> itself may not follow the simple temperature law.

**If asked:** *Why not just add the electron-scattering correction?* That is
the standard remedy, and mathematically it is exactly equivalent to what we
found: making every ring look hotter by a factor f has the same effect on the
spectrum as a mass smaller by f squared. A factor of 1.8 squared is 3.3. We
kept the model plain on purpose, to test it as it stands.

**Transition:** "That is part of a longer list of what the model leaves
out."

---

### Slide 28. What the model leaves out (0:45 · clock 21:25)

**On screen:** five limitations.

**Say:**
> Briefly, five things. General relativity and spin: the real efficiency
> ranges from about six percent for a non-spinning black hole to forty-two
> percent for a maximally spinning one, against our eight. Light
> propagation: near the black hole, Doppler boosting and light bending change
> the spectrum with viewing angle. Disk atmospheres are not blackbodies, as we
> just saw. Other components, like the corona behind that hard tail, jets,
> dust and the host galaxy, all add light. And the thin-disk picture itself
> breaks down near the Eddington limit and at very low accretion rates.

**Transition:** "To conclude."

---

### Slide 29. Conclusions (0:50 · clock 22:15)

**On screen:** five numbered conclusions.

**Say:**
> First: the disk has a single temperature scale, set by M dot over M
> squared, to the one quarter.
>
> Second: that is why a ten-solar-mass black hole shines at about one
> kiloelectronvolt and a hundred-million-solar-mass one at about 740
> angstroms, a factor of fifty-six apart. Same physics.
>
> Third: the luminosity gives the accretion rate, and the luminosity and the
> peak together give the mass.
>
> Fourth: for quasars, the far-ultraviolet slope matches, but most quasars
> are redder than predicted at longer wavelengths.
>
> And fifth: for LMC X-3, the plain model fails with the measured mass. With
> the mass free it needs only a third of the real mass, because real disks
> look hotter than blackbodies.
>
> So the simple thin disk gets the big picture right: why different black
> holes shine in different colors. And where it fails, it tells us what else
> is going on.

**Transition:** "Thank you."

---

### Slide 30. Thank you (0:15 · clock 22:30)

**On screen:** repository layout and key references.

**Say:**
> Thank you. The code, data, full report and a walkthrough notebook are all
> in the project repository. I'm happy to take questions.

Leave this slide up during questions.

---

## Cutting for time

For a **17-minute** slot, skip these eight slides; the story still holds:

| Skip | Why it is safe to skip | Bridge to say instead |
|---|---|---|
| 3 | Slide 2 already states the question | none needed |
| 8 | Slide 9 covers the spectrum | "Adding up the rings gives a spectrum with three parts." |
| 11, 12 | Validation | On slide 10: "We checked the code against exact results to a few parts in a million." |
| 15, 17 | Repeat slides 14 and 16 | none needed |
| 20 | Each data slide introduces its data | none needed |
| 28 | Covered briefly on slide 27 | none needed |

That leaves 22 slides at about 17½ minutes.

For about **14 minutes**, also skip slides 6, 18, 19 and 23 (18 slides).
On slide 22, add: "and their slopes don't follow the predicted trend with
temperature either."

If you are running late during the talk, the safest places to speed up are
slides 11–12 and 15–17: say only their takeaway line.

---

## Question bank

**The model**

- *Why use Newtonian gravity for a black hole?* It is the simplest model that
  shows the scalings, which come from energy conservation and the size of
  the disk. General relativity changes the numbers (efficiency 5.7 percent
  instead of 8.3 for a non-spinning black hole, and a somewhat different
  temperature profile) but not the scalings.
- *Why does the temperature drop to zero at the inner edge?* Because we assume
  no torque there: the gas inside falls in freely, so no heat is generated at
  the edge itself.
- *Why stop the disk at 100,000 gravitational radii?* It only affects the
  lowest frequencies, below the infrared. Real quasar disks probably end
  earlier, where their own gravity breaks them up.
- *What is the viscosity physically?* Thought to be magnetic turbulence in the
  disk. The point of the model is that the emitted spectrum does not depend on
  it.

**The computation**

- *Why 2000 rings?* The error falls as one over N squared; 2000 gives a few
  parts in a million, far below any physical uncertainty.
- *Why not use agnpy's own spectrum?* It integrates over 100 equally spaced
  radii, which misses the hot inner disk when the disk is large. For small
  disks we agree with it to 0.1 percent.

**Quasars**

- *How are quasar masses measured?* From the widths of broad emission lines
  and the luminosity ("virial" masses). They are uncertain by about a factor
  of 2.5, which becomes about 25 percent in the predicted temperature.
- *Could dust alone explain the redness?* Possibly in part; a small amount of
  dust changes the slopes by the amounts we see. We did not try to separate
  the causes.
- *Isn't the far-ultraviolet agreement a success?* Partly. The medians agree,
  but the trend with temperature does not, so the agreement is partly where
  the two curves happen to cross.

**LMC X-3**

- *Why this source?* It is usually dominated by the disk, has little absorbing
  gas in front of it, and has an independently measured mass, angle and
  distance.
- *Why only 20 of 65 spectra?* The other 45 have a high-energy tail from a
  corona, which a pure disk cannot fit. We did not add a component for it, to
  test the plain model.
- *Why 3 to 20 keV?* That is where the detector is best calibrated and the
  source is bright; published analyses use a similar range.
- *Does spin matter here?* Published work finds LMC X-3 spins slowly
  (Steiner et al. 2014), so its innermost orbit is close to our six
  gravitational radii. Spin is not the main reason for the discrepancy.
- *How sure is the 3.3?* The fitted masses scatter by only 0.05 solar masses,
  and changing distance and angle within their errors moves the result by 0.1.
  The measured mass is good to 8 percent. The discrepancy is far larger than
  any of these.
- *What about the detector calibration?* The standard flux correction for
  this detector would change the fitted mass by about 5 percent, which does
  not change the conclusion.

---

## Numbers to have ready

| Quantity | Value |
|---|---|
| Inner edge | 6 gravitational radii; 62 km for LMC X-3 |
| Peak of the temperature | at $\tfrac{49}{36}r_{\rm in}\approx 8\,r_{\rm g}$; $T_{\max} = 0.488\,T_*$ |
| Efficiency | 1/12 ≈ 8.3% (model); 5.7–42% with general relativity and spin |
| Peak of $\nu L_\nu$ | $h\nu = 2.47\,kT_{\max}$ |
| 10 M☉ at 10% Eddington | $T_{\max}$ = 4.4 million K; peak 0.94 keV; $L$ = 1.26×10³⁸ erg/s |
| 10⁸ M☉ at 10% Eddington | $T_{\max}$ = 79,000 K; peak 742 Å; $L$ = 1.26×10⁴⁵ erg/s |
| Ratio of peak frequencies | $(10^7)^{1/4} = 56$ |
| ×100 in accretion rate | luminosity ×100, peak ×3.2 |
| Validation | luminosity to 5×10⁻⁶; agnpy agreement 0.1% |
| Composite quasar slope | model −0.24, data −0.47 (paper: −0.44) |
| Quasars redder than predicted | 48% (far UV), 86% (near UV), 88% (optical) |
| LMC X-3 measured | M = 6.98 ± 0.56 M☉; i = 69.2°; D = 48.1 kpc |
| LMC X-3 fit A (mass fixed) | median χ²/dof = 528; fails on all 65 |
| LMC X-3 fit B (mass free) | 20 good fits; M = 2.09 ± 0.11 M☉; ratio 3.3 |
| Flux–temperature | F ∝ T^4.2 (fixed inner edge predicts T⁴) |
| Implied temperature factor | 3.3^½ ≈ 1.8; theory for disk atmospheres ≈ 1.7 |
