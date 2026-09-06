# Changelog

## 2.4.0

### Design

- **Signal Atlas**: all eleven modules now have light and charcoal panels that
  follow Rack's **View > Use dark panels if available** preference. Colored name
  bands, integrated plots, graduated knobs, and quieter jack hardware share one
  component system. Module widths, control positions, parameter IDs, and saved
  patch formats are unchanged.
- Plot inks and status labels adapt to the panel theme. Greek-letter and event
  arrow captions render without missing-glyph boxes.
- README and manual screenshots now show the new panels, with dark counterparts
  and a repeatable real-gallery capture workflow.

### Performance and reliability

- **Axon/Soma** skip building unnecessary fast-cycle display guides while still
  observing crossings and capturing each selected cycle at full resolution.
  Slow cycles and long bursts retain continuous capture. At default pitch,
  16 voices, and x4 anti-aliasing, development benchmarks measured roughly
  **17% less processing time for Axon and 15% for Soma**. These are measured
  configurations, not universal savings; GUI drawing is excluded. The UI also
  caches path arc lengths instead of rebuilding them every frame.
- **Haptik** evaluates lattice coefficients only when the lattice advances,
  avoiding that work between Slow-mode updates and while frozen. Scanning,
  trigger handling, and the existing random-drive sequence are preserved.
- **GENDYN, Axon, and Soma** publish context-menu settings atomically between
  the UI and audio threads. Shared finite-value and output-smoothing helpers
  consolidate existing behavior without changing their mappings.

### Verification and documentation

- Expanded tests cover concurrent display snapshots, cached path sampling,
  live sample-rate changes across 32-192 kHz, and concurrent menu changes.
  A production-wrapper benchmark compares scheduled and continuous capture
  in one executable and requires matching audio-output hashes.
- Real Rack widget captures verify light/dark/light switching, control bounds
  and counts, and unchanged saved module state. Both panel asset sets are
  checked against the modules' HP dimensions.
- Updated CPU notes explain capture scheduling, Haptik's skipped work, and
  the cost of driving Islands' external STEP input at audio rates.
- CI checks that release tags match the manifest version. Intel macOS builds
  use `macos-15-intel` and remain best-effort; the other three platforms gate
  releases.

## 2.3.0

### New modules

- **Lineages** — a 16 HP generative genealogy sequencer built on a finite Kingman
  coalescent tree with 2–16 sampled leaves and signed neutral mutations. Play from
  the present toward the MRCA or descend from the MRCA into a related polyphonic
  pitch cluster; reverse direction in place, loop, or scrub absolute ancestral age
  with TIME. TRAITS, NODE, MUTATION, MRCA, active LINEAGES, and mutation DIVERSITY
  expose the tree as pitches, modulation CV, and event pulses. Structural
  SAMPLES and MUTATE edits stay visibly dirty until the controls are returned or
  NEW is requested, while RESET replays the exact tree.
  The complete topology, mutation list, cursor, transport, and lossless local RNG
  state persist with validation, including exact same-build/platform next-NEW
  reproduction after a save/load round trip. A direction-aware cladogram, three
  generated demo patches, and SDK-free/Rack integration suites cover generation,
  playback, persistence, polyphonic convergence, boundary events, and
  malformed-state fallback.
- **Archipelago** — an 18 HP deterministic spatial eco-evolution modulator with
  eight abundance-carrying trait distributions. Local stabilizing selection and
  mutation act within each habitat while nearest-neighbor migration, a signed
  environmental gradient, a closable 4↔5 barrier, row/ring topology, and moving
  climate create clines, gene-flow conflict, range contraction, and recolonization.
  Eight-channel TRAIT and MASS outputs turn the field into a polyphonic pitch/VCA
  pair; abundance-weighted MEAN, signed left/right DIFF, state-dependent FLUX, and
  hysteretic COLONIZE/EXTINCT events expose its spatial structure. The complete
  8×32 field and occupancy memory persist with the patch. Four Core/Fundamental
  demos and an SDK-free suite cover local adaptation, homogenization, barriers,
  range shifts, positivity, conservation, restoration, and timestep convergence.
- **Islands** — a 16 HP stochastic population-genetics modulator with four
  synchronous Wright–Fisher islands. Exact binomial reproduction turns effective
  size into a musically direct texture control; signed genic selection, symmetric
  mutation, common-pool migration, a clockable single-generation STEP, and a
  rotating eight-copy FOUNDER bottleneck shape the four bounded `0 ... 10 V`
  allele-frequency lanes. MEAN and normalized within-island heterozygosity provide
  summary CV, while exact FIX A/B gates, a global LOSS event, and a hysteretic
  SWEEP event mark the boundaries. Generation endpoints are interpolated at audio
  rate, and complete population, event, interpolation, founder, and deterministic
  RNG state persists with the patch. Four Core/Fundamental demos cover neutral
  drift, migration-led correlation, selection sweeps, and founder effects; a
  standalone suite checks distribution moments, parameter order, events, replay,
  and restoration. Factory instances intentionally share seed/stream `42/54`;
  context-menu reseeding chooses a seed/stream pair that becomes that instance's
  repeatable RESET identity, restoring the factory pair returns to `42/54`, and
  Rack Randomize also reseeds.
- **Finches** — a 14 HP evolutionary CV instrument whose fixed 64-bin trait
  density can broaden from one phenotype into two persistent clusters under
  mutation, environmental selection, and frequency-dependent competition. Two
  cluster positions drive paired pitch CVs, their basin masses drive paired
  abundance CVs, SPREAD follows trait variance, and SPLIT/MERGE mark accepted
  transitions with persistence and hysteresis. The complete ecological and
  event-detector state is saved with the patch: density, accepted split latch,
  and pending split/merge timers. Four Core/Fundamental demo patches and a
  standalone stability suite cover the one-to-two-to-one gesture, parameter
  extremes, symmetry, no-flux boundaries, exact detector-state continuation,
  numerical-extinction handling, performance, deterministic restore, and
  timestep convergence.
- **Foxes** — a three-species food chain (grass → bunnies → foxes) on the
  nondimensional **Hastings–Powell** model, the chaotic sibling of Bunnies. WILD
  moves it from a resting coexistence, through a regular three-population chase and
  period doubling, into the canonical **deterministic-chaos** "teacup" strange
  attractor (near WILD 0.62); BALANCE reshapes the chase and shifts the chaotic
  windows. Three equilibrium-centered population outputs (GRASS/BUNNY/FOX) and three
  peak-event gates, a continuous KICK force into grass, and a projected phase-trail
  display that draws the actual attractor. Monophonic, 12 HP. Deterministic chaos —
  no random source; the same controls and initial state sound the same on the
  same build and platform. `make check` includes a shared-production-core
  contract asserting the analytic
  equilibrium, Hopf location, default-period calibration (within 5 cents), a
  positive Lyapunov estimate at canonical chaos, and finite/bounded behavior
  across the control box.

### Fixes and polish

- **Finches costs ~1.8× less CPU at high RATE**: the `O(64²)` competition
  convolution now reads its mirrored neighbour pair from a zero-padded copy of
  the density instead of bounds-checking both sides in the innermost loop, which
  lets that loop vectorize. An out-of-domain neighbour contributes an exact
  `0.f`, preserving the paired summation order and its mirror symmetry at the
  branching point. An old/new comparison was bit-identical across 960 parameter
  regimes. On the development i5-9600K, a production-like core-only benchmark
  measured about 2.5 % of one core at the RATE ceiling, down from about 4.4 %.
  `docs/finches.md` now documents that RATE scales substep count, and so CPU
  cost, roughly 16×.
- **Non-finite guards no longer depend on compiler flags**:
  `coalescent::isFinite` and `coalescent::isNaN` (`src/dsp/finite.hpp`) inspect
  IEEE-754 bits for both `float` and `double`, and every previous
  `std::isfinite` call across the cores, fields, and Rack wrappers now uses the
  shared classification. Axon and Soma use the same policy for scalar and Rack
  SIMD pitch, modulation, and state-repair paths. Rack's own
  `-funsafe-math-optimizations` was verified not to fold the standard predicate,
  but `-ffast-math` does fold it to a constant `true`. The replacement
  predicates preserve existing behavior without measurable cost, and
  `make check` exercises them explicitly under both `-ffinite-math-only` and
  `-ffast-math`.
- **Single-source DSP tests**: GENDYN, Haptik, Axon, Soma, Operon, Bunnies,
  and Foxes now expose SDK-free production cores used directly by their Rack
  wrappers, stability suites, SIMD checks, profilers, and offline renderers.
  The old copied kernels and handwritten RK4 comparator are gone; `make check`
  enforces the mapped core entry points and uses independent analytic oracles
  or explicitly labelled regression mutants for comparison.
- **Rack wrapper coverage**: `make check-rack` now compiles and executes all
  eleven production wrappers. The harnesses cover construction, ordinary and
  hostile-CV finiteness, context-menu Initialize, persistence, event routing,
  polyphony, transport, and deterministic reset contracts as applicable to each
  module.
- **Soma SPIKE events** now observe every accepted RK4 substep, so a narrow
  high-rate spike cannot rise and fall between oversampled output observations
  without reaching the trigger detector.
- **Finches SPLIT/MERGE persistence** now advances at the field's bounded
  internal substep cadence and latches events across each public advance. This
  removes the former coarse-call overcount, which credited the final morphology
  with the whole requested interval.
- **Field RESET cadence** is consistent between Finches and Archipelago: the
  scheduled reset tick installs the deterministic initial field without also
  advancing it, and evolution resumes on the following 500 Hz tick.
- **Islands LOSS/SWEEP persistence** now treats the 1 ms output pulses as
  transient presentation signals. Schema-2 saves write zero-valued compatibility
  placeholders, loads clear any in-flight pulse, and obsolete pulse values are
  accepted but ignored.
- **Operon gates** now use armed hysteresis, so gradual center crossings produce
  one balanced event per phase instead of being missed unless a single RK4 step
  crossed the entire deadband. Modulation and PERTURB inputs are sanitized before
  entering the solver and lookup table.
- **Bunnies peak events** are observed at accepted RK4 substeps, preserving the
  prey/predator clock order at the fastest rates. Hostile CV and extreme KICK
  values are bounded before integration.
- **Haptik MOTION** follows the same inter-frame interpolation as OUT in Slow mode
  instead of stepping every 256 samples. The manual now identifies Continuous as
  a low-level noise drive and documents snapshot age and RNG continuation limits.
- **Soma BURST** modulation is sanitized before the fast exponential map, closing
  the remaining non-finite-CV path into an integer conversion.
- **Initialize consistency**: every module uses Rack 2's `ResetEvent` API and calls
  the base reset so parameters return to defaults. Stateful scopes, trails, event
  generators, and save/display snapshots are cleared or republished immediately.
- **Shared deterministic state**: Islands and Lineages now use one exact PCG32
  implementation and one lossless fixed-width hexadecimal codec without changing
  their golden streams or serialized bits. Lineages rejects unreachable restored
  transport combinations before installation.
- **Finches persistence and numerics** now preserve detector hysteresis and pending
  transition timers exactly, remain compatible with older density-only patches,
  flush masses below `1e-30`, and snap presentation smoothers to their settled targets.
- **Demo and documentation validation**: all 49 generated patches now use canonical,
  reproducible tar+zstd archives and corrected Fundamental 2.6.4 panel widths.
  `make check` validates manifest/manual registration, local links and screenshots,
  archive metadata, module placement, cable endpoints, known port ranges, and all
  49 generators in an isolated temporary tree. CI runs this coverage on every
  branch push, and the README gallery shows all eleven current modules.

## 2.2.1

**What you'll notice.** **Bunnies** now plays in tune (was ~37¢ sharp) and
**Haptik's DAMP** knob is musical across its whole travel. **GENDYN `DUR WID = 0`**
holds pitch exactly and **GENDYN LOCK** holds pitch even at high centre frequencies
/ large N (it used to drift flat near the sample floor). **Haptik FREEZE** no longer
clicks, and **GENDYN/Haptik now save their evolved or frozen sound** with the patch.
Everything else is internal robustness, performance, and concurrency work with no
audible effect.

**Heads-up for saved patches** (the *mapping* changed, not your stored settings):

- **Bunnies** plays ~37¢ lower than before — that's it now being in tune.
- **Haptik DAMP** is more resonant: a saved `DAMP = 0.5` is now ~31 Hz effective (was ~400 Hz).
- **GENDYN/Haptik** restore their evolved/frozen state; pre-2.2.1 or malformed patches fall back to a fresh seed.

### Audible fixes

- **Bunnies tuning**: `RATE_CAL` 7.49 → 7.33 (default was ~37¢ sharp); the stability test now asserts the constant tracks its measured value so it can't silently drift again.
- **Haptik DAMP retaper**: `DAMP_MAX_HZ` 800 → 250 with a quadratic taper, so the top ~85% of the knob no longer collapses to a click.
- **GENDYN `DUR WID = 0`**: removed a stray `+1`-sample floor that kept the walk moving (~41¢ flat); it now lands on the exact centre pitch.
- **GENDYN LOCK**: a per-cycle servo trims the residual rounding bias so the *measured* period tracks the target through the whole reachable range (best-effort only right at the physical `fs/N` floor). It feeds back against the target each cycle was rendered against — not the live knob — and resets the trim (correction + rounding remainder) when the target changes or drops below the floor, so a B DUR CTR / LOCK change lands within ~1 sample of pitch on the first cycle instead of carrying a stale correction (a highly clustered shape right at the floor can take a few cycles to converge). The full controller state (correction, remainder, and its sample rate) is saved, so a near-floor sound reloaded at the same rate recalls its pitch immediately; reloaded at a different rate it re-converges cleanly rather than jumping. FREQ reports the measured period.
- **Haptik Slow-mode FREEZE**: captures the interpolated shape currently being heard instead of jumping to the frame endpoint, so it holds (and un-freezes) without a click.
- **GENDYN & Haptik state**: breakpoints + walk velocities (GENDYN) and lattice + scan phase (Haptik) persist via `dataToJson`/`dataFromJson`.

### Correctness & robustness

- **Race-free saves**: the audio thread publishes a coherent state snapshot; `dataToJson()` reads that instead of racing `process()`.
- **Sanitize before fast `exp2`**: Axon/Soma/Haptik pitch CV is NaN/inf-guarded before `approxExp2` (its internal float→int shift was UB on a non-finite CV); Axon/Soma also cap sim-time so the substep count can't overflow.
- **Operon**: PERTURB sanitized before the integrator and the Hill argument flushed to 0 (a corrupt CV could reach the LUT index — an OOB read); LUT-rebuild counter saturates (was signed-overflow UB after hours).
- **Bunnies**: NaN backstop runs before the state clamp (the clamp was hiding NaN); the display's idle phase counter saturates (was UB after ~13.5 h).
- **Corrupt-patch bounds** on restored GENDYN/Haptik state (GENDYN amplitude ±1.5 — headroom over the dimensionless ±1, not a volt claim); GENDYN **Initialize** clears any in-flight cycle pulse.
- **GENDYN reseed** is atomic; **Haptik Fast/Slow** reconciles interpolation state; **Haptik EXT** sums all polyphonic channels (was channel 0 only).

### Performance

- **Operon**: the Hill LUT gates on whether `n` is *actually moving*, so a static/held HILL CV uses the LUT (~80× less `pow` vs the old cable-present gate); the `pStar` centre solve warm-starts Newton from the previous root (~8× fewer `pow` under DRIVE modulation, matches bisection to ~1e-6); and the LUT rebuild fills incrementally (256 entries/sample, spread over ~33 module frames) so no single `process()` call pays the whole ~60 µs table build, and a slow HILL LFO no longer thrashes the rebuild (it stays on direct `pow`).
- **Axon/Soma**: phase-trail rendering batched into 32 alpha bands — ~16× fewer NanoVG strokes (511 → 32 per voice) for a visually indistinguishable (at panel scale) fade.
- **Haptik**: the lattice state/clamp pass is vectorized 4-wide, bit-identical to the scalar path (proven in `check-simd`).

### UI

- **Lock-free triple buffer** for every display snapshot (`coalescent::DisplaySnapshot<T>`), replacing an atomic-index double buffer that could tear mid-draw; each module defines only its payload.
- Fonts load per-frame (a cached `Font` can dangle across a Window recreation); panel captions moved to a dedicated child widget.
- **GENDYN scope** pairs each duration with the segment it plays and reflects the LOCK-normalized, error-diffused schedule (a clean-start approximation).
- **Haptik ring display** shows wave *shape* (DC removed, deviation-scaled) instead of reading as a circle.
- **Axon/Soma play head**: the phase-portrait dot now glides a *real completed cycle* — captured at the oversampled state rate and resampled to uniform screen spacing (`coalescent::CompletedPath`) — so it moves smoothly at constant speed and reaches into the spikes/bursts instead of flickering at audio rate. A faint completed-orbit guide sits under the fading trail (so the dot never looks off-trace even when a slow cycle is longer than the trail), the path latches once per lap to avoid mid-lap geometry swaps, non-closing chaotic paths are traversed there-and-back rather than closed with a false chord, and the guide expires when a voice rests. Soma marks bursts by a dimensionless-time `z` bandpass so it follows tonic, burst and chaotic regimes.

### Tests, manifest & docs

- New **GENDYN** stability test (barriers + walk catches the DUR WID regression;
  LOCK servo near/below floor; target-change / LOCK-toggle / restore) and
  **Haptik FREEZE**-continuity test; `check` (SDK-free) and `check-simd` (Rack
  headers) are separate targets; offline WAV renderers call the shared
  production neuron core.
- **Manifest**: `keywords` are spec-compliant space-separated strings; Operon/Bunnies tagged `Low-frequency oscillator` + `Clock generator`. Patch generators derive their Coalescent version from `plugin.json`.
- **Docs**: corrected CPU budgets (i5-9600K lower bounds; the bounded Axon/Soma
  speed ceiling can approach a full core at high polyphony) incl. Operon's
  moving-HILL corner; manual install path (`plugins-<os>-<cpu>/`); GENDYN
  scope-sampling, `fs/N` ceiling, and state-recall wording; `Help → Open user
  folder`; poly-CV normalling; genetic/ecological taxonomy.

## 2.2.0

- **New module — Operon**: a three-phase oscillator on the Elowitz–Leibler
  repressilator (three genes repressing each other in a ring). Three protein
  outputs ~120° apart, three phase gates, DRIVE/HILL/DECAY/LEAK + PERTURB, and a
  three-protein time scope; usable as an audio voice, a three-phase LFO, or a clock.
  Math verified against BioModels BIOMD0000000012.
- **New module — Bunnies**: a predator–prey oscillator with two modes,
  Lotka–Volterra (conservative, amplitude set by a conserved-quantity servo) and
  Rosenzweig–MacArthur (self-correcting limit cycle). PREY/PRED outputs a quarter
  cycle apart, two peak gates, KICK prey-force, and a phase-orbit display with a
  bunny. Usable as an audio voice, a two-phase LFO, or a clock.
- The shared RK4 integrator moved from `src/neuron/integrator.hpp` to
  `src/dsp/rk4.hpp` (`coalescent::rk4`), now that a non-neuron module uses it.


## 2.1.0

- **Axon/Soma polyphony now runs 4 voices per SIMD group** (`simd::float_4`) —
  the whole oversampled chain (RK4 → spike detect → DC block → tanh → decimate)
  is vectorised. Measured ~4× on the integration chain at 16 voices; mono
  unchanged. Verified 0-cent equivalent to the scalar path (incl. mixed-lane
  groups); inactive lanes are masked so silent voices keep their state.
- **Community patches**: `patches/community/` ships two self-playing generative
  systems contributed by **fractalgee (Georg Carlson)** (CC BY 4.0 — thanks!),
  with a README covering credits, required plugins, and the press-RUN /
  select-your-audio-device gotchas.

## 2.0.3

Performance and discoverability pass, prompted by user feedback (issue #2).

**Performance** (Axon/Soma especially — no audible change):
- Lower the RK4 substep floor `MIN_SUB` 4 → 2: the adaptive stepper was pinned at
  the floor across most of the normal range (worst with oversampling), doing ~2×
  the needed integration. Profiled at 0-cent / −74 dB, ~50% less RK4 CPU.
- Replace `std::tanh` in the output soft-clip with a Padé[7/6] approximation
  (~14× faster, −64 dB error, inaudible).
- Use `dsp::approxExp2_taylor5` for the per-sample V/OCT pitch (and Soma BURST /
  Haptik evolution-rate) conversions; compute Haptik's damping coefficient with
  the fast exp too.

**Defaults & discoverability:**
- **GENDYN** now seeds a clean **sine** (not random noise), so it boots as a
  pitched tone that the stochastic walk evolves. Right-click **Initial waveform**
  (Sine/Triangle/Saw/Square/Random) + **Re-seed waveform**; centre default → C4;
  internal ~5 Hz DC blocker on OUT.
- **Soma** default is now **tonic spiking** (a clear C4 tone) rather than bursting;
  turn BURST down for bursting/chaos.
- **Haptik** default **sustains** (EXCITE = drive) instead of decaying after one
  pluck.

**Anti-aliasing:** the Axon/Soma menu adds a **×2** option (Off / ×2 / ×4 / ×8,
default ×4) for lower CPU. Saved patches store the actual factor now (with a
legacy remap), so pre-2.0.3 patches keep their setting despite the menu change.

**Fixes:**
- **GENDY3_cluster / GENDY3_16voice demo patches were silent** — their GENDYN
  audio was wired into the VCMixer's channel-*CV* inputs (a regression introduced
  by an old "wiring fix"); rewired to the channel audio inputs and all GENDYN
  demo morph rates retuned slower.
- **Haptik**: a NaN on V/OCT could permanently stick the scan phase and read out
  of bounds (potential crash); guarded.
- **GENDYN**: Initialize now always re-seeds (and resets the seed shape); the
  FREQ CV no longer over-reports pitch under LOCK at extreme centre-freq × N;
  re-seeding starts exactly on the chosen waveform (no first-cycle click).
- Refreshed panel screenshots; new `coalescent_gallery.vcv` showcase patch (all
  four modules, poly neurons, croppable layout).

## 2.0.2

More panel legibility (continuing the report in issue #1):

- Control labels now use Rack's **Nunito Bold** system font — bold reads far
  better at small sizes than the previous regular weight; nothing is bundled.
- Labels unified to a single larger size, near-white on the dark panels.
- Knob labels moved **above** their controls, consistent across all four modules
  (matching the CV-strip labels), so no label/label collisions.
- Centered the knob and CV rows on the 12 HP panels; trimmed the GENDYN/Haptik
  scopes ~2 mm to make room.
- Added `patches/coalescent_gallery.vcv` — all four modules side by side for a
  quick visual check.

No DSP or behaviour change.

## 2.0.1

Panel legibility (reported by a user): the control labels were small and
low-contrast (~4:1) against the dark panels. Brightened the label colour to
`#c8c8e4` (~11.5:1) and scaled all panel labels ~22% larger, across all four
modules. No DSP or behaviour change.

## 2.0.0

Initial release of **Coalescent** — the merge of four previously separate plugins
into one. The modules (GENDYN, Haptik, Axon, Soma) are unchanged in behaviour;
this release is the unification:

- Single plugin slug/brand `Coalescent`, one manifest, one Makefile.
- Four modules under one brand: **GENDYN**, **Haptik**, and the **Neuron** pair
  **Axon** (FitzHugh–Nagumo) and **Soma** (Hindmarsh–Rose), grouped by a shared
  name prefix and accent/panel language (and both tagged `Polyphonic`).
- Axon and Soma share an RK4 integrator (`src/neuron/integrator.hpp`).
- Demo patches regenerated against the `Coalescent` plugin slug.
- Per-module documentation under `docs/`; new top-level README.

Module behaviour carried forward from the prior standalone plugins:

- **Axon / Soma** — polyphony (up to 16 voices), hard SYNC input, and a right-click
  anti-aliasing (oversampling) option.
- **GENDYN** — Xenakis GENDY3 dynamic stochastic synthesis with pitch LOCK.
- **Haptik** — scanned synthesis with Fast/Slow lattice modes and FREEZE.
