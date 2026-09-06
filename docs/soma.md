# Soma (Hindmarsh–Rose)

Bursting/chaotic neuron oscillator for VCV Rack 2, and one half of Coalescent's
**neuron pair** — [Axon](axon.md)'s sibling, with which it shares an RK4
integration strategy. Part of the **Coalescent** plugin's *Fluctuations* series —
see the [main README](../README.md).

Both neuron modules are **polyphonic** (up to 16 voices) — see [Axon's Polyphony
section](axon.md#polyphony), which applies identically here.

![Soma](img/soma.png)

Soma is Axon's sibling, built on the **Hindmarsh–Rose** (HR) model. HR adds a
third, *slow* state variable `z` (adaptation) to the two fast variables, and that
extra variable is exactly what turns single spikes into **bursts** — trains of
spikes separated by quiescence — and, in a window of injected current, into
**chaos**. As in Axon, the membrane potential `x` is the audio output and pitch
is the simulation speed.

## How it works

```
dx/dt = y − a·x³ + b·x² − z + I      (fast: membrane potential, audio out)
dy/dt = c − d·x² − y                 (fast recovery / spiking)
dz/dt = r·( s·(x − x_R) − z )         (slow adaptation / bursting)
```

The fast `(x, y)` pair spikes much like Axon; `z` integrates slowly (rate `r`) and
pulls the current down until the cell falls silent, then drifts back and lets the
next burst start. **CURRENT** (`I`) sets the regime — quiescent → tonic spiking →
bursting → chaos. **BURST** (`r`) is how slow that adaptation is: small `r` = long
slow bursts, large `r` → tonic spiking. **ADAPT** (`s`) is the adaptation strength
(burst depth/shape). `a, b, c, d, x_R` are fixed at the standard HR values.

It uses the **same RK4 integration strategy as Axon** — pitch-adaptive substepping
with a bounded 64-substep CPU/speed ceiling — just with the third equation added.
At 44.1 kHz, the approximate ceiling relative to C4 is +3.28 oct with
anti-aliasing Off, +4.28 at ×2, +5.28 at ×4 (default), and +6.28 at ×8. Add about
0.12 oct at 48 kHz. Requests above that ceiling flatten rather than increasing
the integration step or consuming unbounded CPU.

### Pitch tracks the spike rate

HR's period varies enormously between regimes, so pitch is calibrated to the
spike rate at the **default voicing**, which is now **tonic spiking** (CURRENT 2.0,
BURST rate r ≈ 0.03): `RATE_CAL` makes that tonic buzz read C4 at 0 V. Turning
**BURST down** into the bursting/chaotic regimes changes the emergent rate, so the
pitch shifts — CURRENT/BURST/ADAPT all pull it. Below the bounded speed ceiling,
that coupling is open-loop and deliberate, like Axon: Soma is a voice you tune
by ear, not a precision VCO.

## Controls

| Control | Range | Purpose |
| --- | --- | --- |
| **PITCH** | ±4 oct | requested simulation speed (audio pitch); 0 = C4 at default voicing; the effective speed has the oversampling-dependent ceiling above |
| **CURRENT** | 0.4 … 4.0 | injected current `I`; regime control (quiescent / tonic / bursting / chaos). Chaos sits near 3.25 |
| **BURST** | r ≈ 0.001 … 0.05 | adaptation rate (log-mapped); small = long bursts, large = tonic |
| **ADAPT** | 1.0 … 5.0 | adaptation strength `s` (burst depth) |

**CURRENT** and **BURST** have attenuverters + CV inputs. **V/OCT** sums with
PITCH. **TRIG** injects a decaying current pulse on each rising edge — from a
sub-threshold CURRENT that kicks off a single burst (a percussive HR voice).
**SYNC** hard-resets the cell (all three state variables) to rest on a rising
edge, for rhythmic locking and hard-sync timbres.

Outputs: **OUT** — `x`, soft-clipped (`tanh`) and DC-blocked. **SPIKE** — a
10 V / ~1 ms pulse per spike (so a burst emits a little flurry of triggers).
**Z** — the slow adaptation variable as a ±5 V CV: the **burst envelope**, ideal
for opening a filter/VCA in time with the bursts. Not high-passed.

## Display

The screen traces the HR attractor in the `(x, z)` plane: fast spikes sweep
horizontally while the slow `z` drifts up and down, so a burst reads as a cluster
of spikes climbing along `z` and the silent gap as the slow return. In the chaotic
window the trail never quite repeats. The faint diagonal is the `z`-nullcline
`z = s·(x − x_R)`, where the slow drift reverses.

The bright dot is a slowed play head over a faint completed burst/spike path.
Chaotic paths are held for one visual lap to prevent mid-lap jumps; if a captured
path does not close, the dot reverses at its ends instead of crossing empty space.
After sustained quiescence, the guide expires and the dot returns to the live trail.

## CPU & polyphony

Polyphony works exactly as in [Axon](axon.md#polyphony) (up to 16 voices, count
from V/OCT or TRIG), and voices **keep their state** when the channel count drops
and rises — silent voices resume rather than restarting from rest (gate SYNC if
you want each note clean).

The integrator dominates high-pitch CPU: per voice, `oversample × K` RK4 substeps per sample
(`K` 2…64, rising with requested pitch), so the worst case scales as **voices ×
oversample × substeps**. At the ceiling, additional pitch CV increases neither
the model speed nor `K`. Soma is a touch heavier than Axon — Hindmarsh–Rose is a
three-variable system vs FHN's two.

Marker filters and crossing detection run at the oversampled state rate even
off screen, but fast cycles need not all become guides. Between publications,
capture skips complete cycles until another guide is due; a selected cycle
retains every oversampled observation, including narrow tails. The previous
cycle's duration keeps long bursts capturing continuously. A rate change can
delay a new guide until another complete cycle, but never creates a partial
path. Discontinuities and stale-path expiry remain active while capture is idle.

At default pitch and 16 voices / ×4, the same-executable capture benchmark
measured about 11.2% of one core with continuous capture versus 9.5% scheduled
on the development i5-9600K at 48 kHz (roughly 15% less total processing time).
These diagnostics exclude GUI drawing and vary with the host and compiler;
long bursts intentionally retain their full capture cost. The UI separately
caches arc lengths until its adopted path or display dimensions change.

| Voices | Anti-aliasing | Cost |
| --- | --- | --- |
| 1 | Off / ×2 / ×4 | light |
| 8–16 | ×4 (default) | moderate |
| 16 | ×8 | very heavy, patch-dependent |

Leave anti-aliasing at ×4, or drop to ×2 / Off for large polyphonic patches;
reach for ×8 only when aliasing is audible on high notes. Lower settings also
lower the effective speed ceiling described above.

As in [Axon](axon.md#cpu), voices are processed in **groups of four SIMD lanes**
(measured ~4x on the integration chain at 16 voices; CPU steps at 1->5->9->13
voices; inactive lanes are masked so a silent voice's oscillator state is frozen
— helper state like edge detectors may still warm, inaudibly). The group runs at
its **fastest** lane's substep count, so one very-high-pitched voice pulls its
groupmates up with it. Rough budget (44.1 kHz, ×4, 16 voices, integration-chain
lower bounds on one i5-9600K — percentages aren't portable): ~4% of a core at
moderate pitch and ~50% at the top of the PITCH knob (+4 oct). At default ×4,
further V/OCT raises cost only until the speed clamp near +5.28 oct; a full patch
can approach or saturate a core there, then both speed and integration cost
plateau. Drop anti-aliasing, or move the fast voices to another instance if it
matters; note splitting rounds each side up to whole four-lane groups, so isolate
the fast voices rather than splitting arbitrarily.

## Patches

`tools/make_patches_neuron.py` also writes six Soma patches:

- **soma_1_bursting** — a bursting voicing (BURST turned down, r ≈ 0.006) → audio
- **soma_2_chaos** — CURRENT = 3.25, the classic HR chaotic regime
- **soma_3_blips** — sub-threshold CURRENT, an LFO clocking TRIG to fire bursts
- **soma_4_zmod** — Z self-patched into CURRENT CV: a self-evolving burst texture
- **soma_5_sync** — an LFO clocking SYNC: each edge restarts the burst, locking it
  to the clock (rhythmic hard reset)
- **soma_6_poly** — 4 voices spread across pitch and CURRENT, the four currents
  walking from tonic spiking up into the chaotic window, so each coloured voice
  draws a distinctly different (x,z) attractor. Summed to mono through Sum

`tools/stability/soma.cpp` (calibration/stability/pitch) and
`tools/render_wav_soma.cpp` (offline audition) are the Soma counterparts of Axon's
tools. The same notes as Axon apply (state not saved, pitch approximate, OUT
DC-blocked / Z not, and the same right-click **Anti-aliasing** oversampling
option for high notes).

```bash
g++ -O2 -o /tmp/t tools/stability/soma.cpp && /tmp/t      # exit 0 = pass
```

## Not included

Soma's pitch is open-loop calibrated (like [Axon](axon.md)), so there is no
closed-loop pitch tracking, no per-spike velocity output, and no switch to
recalibrate pitch to the burst rate rather than the spike rate — the emergent
period shifts with the voicing, as the model intends.

## References

- J. L. Hindmarsh, R. M. Rose, *A model of neuronal bursting using three coupled
  first order differential equations*, Proc. R. Soc. Lond. B 221 (1222), 1984.
- [Hindmarsh–Rose model — Wikipedia](https://en.wikipedia.org/wiki/Hindmarsh%E2%80%93Rose_model)
