# Signal Atlas Release Checklist

Release being prepared: **2.4.0**. The manual gate was reported passed by Jeremy
on 2026-09-05. The manifest and changelog now identify 2.4.0; committing, CI,
tagging, and publishing remain pending. Local `Coalescent-unreleased-*.vcvplugin`
bundles are the tested 2.3.0-versioned candidates, not 2.4.0 release artifacts.

## Prepared

- [x] 2.4.0 changelog covers the design, performance, and concurrency work.
- [x] README explains Rack's panel-theme preference and capture configuration.
- [x] All eleven shared README/manual screenshots show the new design; dark
  counterparts are available in `docs/img/dark/`.
- [x] Gallery captures run the actual plugin and Fundamental utility modules for
  ten seconds of engine time with interleaved UI updates and four-voice neuron CV.
- [x] Native Linux and strict Windows cross-builds succeed.
- [x] Candidate packages contain both binaries as appropriate, all 27 SVG assets,
  and the unchanged gated manifest. Packaged SVG bytes match the source assets.
- [x] Pre-bump `make check`, `make check-simd`, and `make check-rack` pass.
- [x] Windows and WSL candidate archives are queued for the next Rack restart;
  copied archive hashes match the verified local packages.

The capture harness uses the local SDK's Rack 2.4.1 host library, not the installed
2.6.6 app. That private-host compatibility limitation does not affect the plugin
build, but the captures do not replace the following interactive check.

## Manual Gate

All items below are recorded as user-reported passes, not automated checks.

- [x] Restart Rack to install the queued candidate, then confirm the colored
  name bands appear. The tested candidate version was 2.3.0.
- [x] Check all eleven modules and browser previews in both themes, at normal
  and reduced zoom, with dim room lighting and some patched cables.
- [x] Check Axon/Soma polyphony, slow cycles, long bursts, CV changes, and
  playhead alignment; change anti-aliasing and the host sample rate.
- [x] Check Haptik Fast/Slow, Freeze/unfreeze, and triggering.
- [x] Open a familiar older patch, listen for unintended differences, then
  save/reload. Check Lineages NEW versus RESET and exact trait convergence.

Local packages and backups are in the ignored `dist/` directory. The old Windows
and WSL installations were backed up under `dist/manual-backup-20260905/` before
queuing the candidates; these backups are not part of the release.

## After Approval

- [x] Assign the release version in `plugin.json` and rename the Unreleased
  changelog section to that version.
- [x] Regenerate the demo patches with the new manifest version, then rerun
  `make check`, `make check-simd`, and `make check-rack`.
- [ ] Include all new shared headers, rendering assets, tests, and docs in the
  commit. Review `git status` for untracked files before pushing.
- [ ] Get green release-gating CI on Linux, Windows, and macOS arm64. Intel
  macOS remains best-effort. Smoke-test a packaged CI artifact.
- [ ] Create the matching `v<manifest version>` tag, publish concise release
  notes, and submit the update through the existing VCV Library process.

Do not publish the locally named `unreleased` candidates or retag the existing
2.3.0 release.

## Post-Approval Verification, 2026-09-05

- All 49 generated demo archives differ from the 2.3.0 release only in the
  version strings of their 88 Coalescent module instances. Community patches
  are unchanged. Regeneration is byte-identical on repeat runs.
- `make check`, `make check-simd`, and `make check-rack`: pass after the bump.
- `make -j3 EXTRA_FLAGS=-Werror`: already up to date; no DSP or UI source was
  changed during the version bump. The prior native and Windows builds remain
  the build evidence for this source.
- Lineages Rack persistence: replacement tree hash `6b102301ad82abb6` exactly
  matches next-NEW after restoring the saved tree (`888d3d703ff719c9`).
- Existing candidate bundles and rollback backups were left untouched. Final
  2.4.0 packages still need to be produced and smoke-tested through release CI.
