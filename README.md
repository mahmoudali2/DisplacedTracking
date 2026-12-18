# CombinatorialTrackFinder

A Gaudi algorithm for Key4hep that finds tracks in the planar hits of one tracking system
(an inner tracker, a silicon wrapper, a muon system, ...) without using any other detector.
It is built for displaced tracks, for example from long-lived particle decays, so it never
assumes that a track comes from the interaction point. The detector, field and cuts are set
in the steering file.

This repository is the standalone version of `CombinatorialTrackFinder` in k4RecTracker
(pull request "add-combinatorial-track-finder", commit `f9a7a84`). The code in `components/`,
`include/`, `src/` and `test/` is the same as in that pull request. Both builds give
bit-identical tracks (all branches and track states, 14 configurations, checked 2026-12-18).

## How it works

1. The hits are grouped by layer (barrel and endcap layers, from the cellID).
2. Track candidates are found with one of two strategies (`Strategy`):
   - `Exhaustive`: every combination of k hits on k different layers is fitted (a circle
     in xy, a line of z versus arc length). Good for sparse events (muon system).
   - `SeedAndExtend`: seeds of 4, then 3 hits are extended layer by layer along their helix,
     the best seeds first. Candidates are judged with a kink χ² that includes multiple
     scattering. Good for dense events (silicon trackers).
3. Road, outlier and quality cuts remove wrong combinations. The best candidate becomes a
   track, its hits are removed, and the search repeats.
4. Each track stores its fitted helix as EDM4hep track states (below).

For a Kalman fit, run k4RecTracker's `GenfitTrackFitter` on the output tracks
(`runMuonSystemTracking.py --genfit`).

## Track states

| Location | What it is |
|---|---|
| `AtFirstHit` | the fitted helix at the innermost hit (`referencePoint` = that hit) |
| `AtLastHit` | the same helix at the outermost hit |
| `AtIP` | the track at its closest approach to the origin, made only when `IPStateMode` is not `None` |

All states follow the EDM4hep convention: the five parameters are relative to the
`referencePoint`, the track moves outward, and `omega > 0` means clockwise seen from +z.

`IPStateMode` says whether, and how, an `AtIP` state is made. The track is never forced to
come from the IP. The state only describes it at the point closest to the origin.

| `IPStateMode` | Use |
|---|---|
| `None` (default) | no `AtIP` state |
| `Helix` | the same helix at its closest approach to the origin. For tracks in a uniform field (inner trackers). |
| `SolenoidCrossing` | the helix is followed back to the solenoid boundary and matched there to a helix in the inner field. For tracks measured outside the solenoid (muon system). |

## Build

```bash
source /cvmfs/sw-nightlies.hsf.org/key4hep/setup.sh --spack -r 2026-10-20
cmake -S . -B build -G Ninja -DCMAKE_INSTALL_PREFIX=$PWD/install
cmake --build build --target install
ctest --test-dir build      # helix extrapolation, kink chi2, and an end-to-end CLD test
```

The end-to-end test simulates 10 muons in CLD with ddsim, finds their tracks and checks them
(about 1 minute).

## Set up (in every new shell)

```bash
source /cvmfs/sw-nightlies.hsf.org/key4hep/setup.sh --spack -r 2026-10-20
source setup.sh
```

`setup.sh` adds `install/` to `LD_LIBRARY_PATH`, `GAUDI_PLUGIN_PATH` and `PYTHONPATH`.
Do not load k4RecTracker's own build of the pull request in the same job: both provide an
algorithm called `CombinatorialTrackFinder`.

## Run

```bash
# CLD silicon tracker (vertex + inner + outer tracker, barrel + disks)
k4run options/runGlobalTrackerTracking.py --inputFile digi.root --outputFile tracks.root \
  --compact <compact>
k4run options/runGlobalTrackerTracking.py --inputFile sim.root --outputFile tracks.root \
  --compact <compact> --digitise                 # digitise the simulated hits first

# IDEA muon system
k4run options/runMuonSystemTracking.py --inputFile digi.root --outputFile tracks.root \
  --compact <compact> [--genfit]
```

`--compact` must be the geometry the input was simulated with; `--numEvents N` processes only
the first N events. Every option is documented in `components/CombinatorialTrackFinder.h`.

| Steering | Detector | Input | Output |
|---|---|---|---|
| `options/runGlobalTrackerTracking.py` | CLD vertex detector + inner + outer tracker (in CLD, or in IDEA with the CLD tracker) | the six CLD tracker hit collections, merged with k4FWCore's `CollectionMerger` | `GlobalTrackerTracks` |
| `options/runMuonSystemTracking.py` | IDEA muon system (tuned on 4 layers, 50 cm iron) | `MSTrackerHits`, `MSTrackerHitRelations` | `MuonSystemTracks` |

The steering files of the k4RecTracker tests are in `test/testCombinatorialTrackFinder/`.

## Tuned settings

Both steering files were tuned on 2026-12-18 by changing one option (or a group) at a time and
counting found muons, fake tracks (hit purity below 75 %), duplicates and found particles.
The chosen values were checked on independent files. The study, its scripts and all tables are
in `ctf_study/displaced_tracking_sync/`.

**CLD tracker** (`runGlobalTrackerTracking.py`), tuned in IDEA with the CLD tracker on HNL → μμ
(m = 10–30 GeV), single muons from the IP and from R = 300–800 mm, and b-bbar, c-cbar and τ-τ
events. Changed from the k4RecTracker test values:

| Option | Test value | Tuned | Why |
|---|---|---|---|
| `MaxPairHitDistance` | 100 cm | 120 cm | seeds of muons from R ≈ 0.5–1 m, whose outer-tracker hits are far apart |
| `MinComboPT` | 1.0 GeV | 1.25 GeV | fewer random low-pT short tracks |
| `SeedKinkMaxChi2NDF` | 9 | 4 | fewer seeds of wrong hits |
| `TrackKinkMaxChi2NDF` | 5 | 8 | keeps displaced muons that scatter |
| `ShadowHitWindow` | 0.1 cm | 0.2 cm | fewer duplicates; tracks in jets keep 2–3 % fewer hits (use 0.1 when that matters) |

Result: displaced single muons at R = 500 mm are found 0.967 → 0.983 of the time; fake + duplicate
tracks drop from 15 to 7 in the signal samples, and from 345 to 338 in b-bbar / c-cbar, with
slightly more real particles found (4238 → 4248). On the independent files: 20 → 16 and 303 → 293.

**IDEA muon system** (`runMuonSystemTracking.py`), tuned on IDEA 4 layers / 50 cm iron with single
muons from the IP (0–200 GeV), displaced single muons (decay length 0–7 m, pointing and
non-pointing), HNL → μμ (m = 10–30 GeV) and Z → b bbar. Changed from the settings of the paper
production:

| Option | Paper | Tuned | Why |
|---|---|---|---|
| `NHitMaxChi2NDF` | 10 | 100 | the circle fit has no multiple scattering; low-momentum muons scatter in the iron |
| `DoHitClustering` | true | false | see "Known issue" below |
| `MaxConsecDeltaPhi` | 0.15 rad | 0.2 rad | keeps non-pointing displaced muons |
| `MaxComboTanLambdaDev` | 0.5 (default) | 0.3 | fewer wrong combinations |
| `MaxHitsPerCompositeID` | 10 | 0 (all hits) | at high occupancy (beam-induced background) set it back to 10 |
| `EdepNormKeV` | 2.0 | 1.0 | more weight on the energy deposit in the ranking |

Result: muon efficiency +0.6–0.8 % (prompt), +1–2.5 % (non-pointing displaced) and about +2 %
(HNL muons), with 13–14 % fewer fake tracks in Z → b bbar.

## Known issue: hit clustering in the muon system

With `DoHitClustering = true`, the road clusters link only layers that are next to each other in
a list sorted by layer number over the barrel and both endcaps. When an event has hits in
several regions, barrel layers can stay unlinked and some tracks are lost (multi-muon events,
Z → b bbar). The tuned muon-system steering therefore sets `DoHitClustering = false`. The code
is unchanged (it is the code of the pull request).

## Files

| File | Content |
|---|---|
| `components/CombinatorialTrackFinder.{h,cpp}` | the Gaudi algorithm and its options |
| `include/combinatorial_track_finder/`, `src/combinatorial_track_finder/` | tools without Gaudi: TrackingMath (circle and helix fits, kink χ²), TrackCandidate, ExhaustiveSearch, SeedFinder, LayerGeometry, HelixExtrapolator; built as `libCombinatorialTrackFinderTools` |
| `test/testCombinatorialTrackFinder/` | unit tests and the end-to-end test (with its steering files) |
| `options/` | the tuned steering files |
| `cmake/Key4hepConfig.cmake` | build defaults of Key4hep (C++20, warnings, RPATH) |
| `setup.sh` | environment of the installed build |

## Author

Mahmoud Al-Thakeel
