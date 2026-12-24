# Changelog

## PhysioEMG 0.4.3

- Envelopes, fatigue windows and amplitude normalization respect
  assay-specific sampling rates. Derived amplitudes keep the source
  clock and software history.

- [`emgAmplitudeNormalize()`](https://x-biosignal.github.io/PhysioEMG/reference/emgAmplitudeNormalize.md)
  matches MVC and RVC references by channel label and reports invalid
  reference amplitudes as missing. RVC windows select sample times in
  the requested half-open interval.

- Synthetic EMG bursts no longer start at index zero in short
  recordings.

- RMS envelopes now resume as soon as a missing sample leaves the
  window. Window sums are evaluated in vectors, retaining the centred
  inclusive window convention. Hilbert envelopes now handle one or two
  samples.

## PhysioEMG 0.4.2

### Documentation

- Runnable `@examples` added or corrected across 22 help pages. Each
  runs offline in seconds, writes nothing outside
  [`tempdir()`](https://rdrr.io/r/base/tempfile.html), and is executed
  by `R CMD check`; anything needing a device, a download or an optional
  backend is fenced with the reason stated.
- The README’s quick start runs as written: it attaches the package,
  builds its own inputs, and uses only hard dependencies.

### Bug fixes

- `importFrom(stats, embed)` was in NAMESPACE with no backing roxygen
  tag, so regenerating would have dropped it silently. The tag is now in
  the source.

## PhysioEMG 0.4.1

- [`coordinationNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/coordinationNetwork.md):
  a single entry point over the four inter-muscle connectivity
  estimators
  ([`emgCoherenceNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgCoherenceNetwork.md),
  [`emgPartialCoherenceNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgPartialCoherenceNetwork.md),
  [`emgWPLINetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgWPLINetwork.md),
  [`emgDirectedGCNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgDirectedGCNetwork.md)),
  building the coordination network of a multi-muscle recording with a
  chosen `method` and routing the relevant parameters (spectral window,
  wPLI debiasing, Granger model order) to the underlying estimator.
- [`splitHalfStability()`](https://x-biosignal.github.io/PhysioEMG/reference/splitHalfStability.md):
  split-half reproducibility of inter-muscle coordination networks –
  split the recording, build a
  [`coordinationNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/coordinationNetwork.md)
  on each half with each estimator, and correlate edge weights and node
  strengths between the halves, to tell real coordination structure from
  a split-specific artefact.

## PhysioEMG 0.3.0

- [`emgADLActivation()`](https://x-biosignal.github.io/PhysioEMG/reference/emgADLActivation.md):
  EMG muscle-activation summary of an ADL task – the agonist/antagonist
  co-contraction index (guarded/inefficient movement), each muscle’s
  peak and mean activation (percent-MVC when a maximal reference is
  given) and its active-time fraction – labelled with the ICF code the
  task realises. Answers HOW a task is performed, complementing the
  clinical scales.

## PhysioEMG 0.2.6

- Mixture-based muscle synergy analysis (`R/emg-synergy-mixture.R`):
  [`muscleSynergyMixture()`](https://x-biosignal.github.io/PhysioEMG/reference/muscleSynergyMixture.md)
  fits a mixture of factor analysers to per-subject muscle activation to
  identify subgroups of subjects with distinct synergy structure (each
  cluster’s loadings = that subgroup’s synergies), instead of a single
  global model. A single-function distillation of the method in the
  synergyMixR package (Matsui); algorithm after Ghahramani & Hinton
  (1996).

## PhysioEMG 0.2.5

- Time-varying (convolutive) muscle synergies (`R/emg-convolutive.R`):
  [`convolutiveSynergy()`](https://x-biosignal.github.io/PhysioEMG/reference/convolutiveSynergy.md)
  extracts shift-invariant `muscle x time` spatiotemporal synergy
  templates by convolutive NMF (d’Avella & Bizzi 2003; Smaragdis 2004) —
  the temporal-structure complement to spatial NMF and the trial-mode
  tensor.

## PhysioEMG 0.2.4

- Non-negative tensor factorisation of muscle synergies
  (`R/emg-tensor.R`):
  - [`muscleSynergyTensor()`](https://x-biosignal.github.io/PhysioEMG/reference/muscleSynergyTensor.md)
    — non-negative CANDECOMP/PARAFAC of a `muscle x time x trial` EMG
    tensor (each synergy = muscle weights x temporal profile x per-trial
    loading), the multiway generalisation of spatial-NMF muscle
    synergies.
  - [`muscleSynergyTensorOrder()`](https://x-biosignal.github.io/PhysioEMG/reference/muscleSynergyTensorOrder.md)
    — VAF-threshold selection of the synergy count.

## PhysioEMG 0.2.3

- Documentation: the `emg-analysis` vignette now envelopes the MVC
  reference trial before MVC amplitude normalization, so both the
  working data and the reference carry the `"envelope"` assay that
  [`emgAmplitudeNormalize()`](https://x-biosignal.github.io/PhysioEMG/reference/emgAmplitudeNormalize.md)
  reads. The vignette now runs clean. No functional change to the
  package.

## PhysioEMG 0.2.2

- [`emgEnvelope()`](https://x-biosignal.github.io/PhysioEMG/reference/emgEnvelope.md)
  now records a W3C-PROV provenance activity (via the shared
  `.recordProv` helper, matching the PhysioPreprocess pattern), so the
  envelope step is visible to the reproducibility substrate’s
  run-tracing. No change to the computed envelope.

## PhysioEMG 0.2.1

### Bug fixes

- [`emgOnsetDetect()`](https://x-biosignal.github.io/PhysioEMG/reference/emgOnsetDetect.md)
  now applies the rectify-and-smooth conditioning of the published
  methods before thresholding: the rectified signal (“hodges_bui”) or
  rectified Teager-Kaiser trace (“teager_kaiser”) is smoothed with a
  centered moving average controlled by the new `smooth_ms` argument
  (default 25 ms, in the 10–50 ms range examined by Hodges & Bui 1996;
  `smooth_ms = 0` restores the previous behavior). Previously the
  threshold was applied to the unsmoothed rectified trace, which dips
  below threshold at every carrier zero-crossing, so contiguous
  suprathreshold runs almost never reached `min_duration_ms` and both
  threshold methods failed to detect genuine band-limited bursts (zero
  detections at SNR 20 dB); the statistical “bonato” and “aglr”
  detectors were unaffected.

## PhysioEMG 0.2.0

Initial release as a standalone package in the x-biosignal ecosystem,
split from the PhysioExperiment monorepo. PhysioEMG provides
electromyography (EMG) analysis for `PhysioExperiment` objects, spanning
amplitude, timing, spectral fatigue, muscle synergy, and inter-muscular
network methods.

### New Features

- Amplitude analysis:
  - [`emgEnvelope()`](https://x-biosignal.github.io/PhysioEMG/reference/emgEnvelope.md)
    extracts the amplitude envelope via sliding-window RMS (O(1)
    prefix-sum implementation), the Hilbert analytic signal, or
    rectification with a moving-average lowpass filter.
  - [`emgAmplitudeNormalize()`](https://x-biosignal.github.io/PhysioEMG/reference/emgAmplitudeNormalize.md)
    normalizes amplitude to maximum voluntary contraction (MVC) or
    within-trial peak.
- Muscle activation timing:
  - [`emgOnsetDetect()`](https://x-biosignal.github.io/PhysioEMG/reference/emgOnsetDetect.md)
    detects activation onsets and offsets using the Hodges-Bui
    baseline-SD threshold or the Teager-Kaiser energy operator, with a
    minimum-duration gate to reject spurious bursts.
- Spectral fatigue analysis:
  - [`emgFatigue()`](https://x-biosignal.github.io/PhysioEMG/reference/emgFatigue.md)
    tracks windowed median and mean frequency plus RMS amplitude to
    characterize myoelectric fatigue.
  - [`emgFatigueIndex()`](https://x-biosignal.github.io/PhysioEMG/reference/emgFatigueIndex.md)
    summarizes fatigue as the final-to-initial median frequency ratio.
  - [`emgSpectralMoments()`](https://x-biosignal.github.io/PhysioEMG/reference/emgSpectralMoments.md)
    computes spectral moments (M0, M1, M2) over sliding windows.
- Muscle synergy decomposition:
  - [`muscleSynergy()`](https://x-biosignal.github.io/PhysioEMG/reference/muscleSynergy.md)
    factorizes multi-channel EMG into synergies via NMF, PCA, or ICA,
    reporting weight and activation matrices with variance-accounted-for
    (VAF).
  - [`synergyReconstruct()`](https://x-biosignal.github.io/PhysioEMG/reference/synergyReconstruct.md)
    rebuilds signals from a chosen number of synergies, and
    [`synergyCompare()`](https://x-biosignal.github.io/PhysioEMG/reference/synergyCompare.md)
    best-match pairs and correlates two synergy solutions.
- Inter-muscular network analysis:
  - Static connectivity via
    [`emgCoherenceNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgCoherenceNetwork.md)
    (Welch magnitude-squared coherence),
    [`emgPartialCoherenceNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgPartialCoherenceNetwork.md)
    (partial coherence from the inverse cross-spectral matrix), and
    [`emgWPLINetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgWPLINetwork.md)
    (weighted phase-lag index, with an optional debiased estimator).
  - Directed connectivity via
    [`emgDirectedGCNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgDirectedGCNetwork.md)
    using pairwise Granger causality (F-statistic or delta-R-squared
    scoring, with p-values).
  - Time-varying connectivity via
    [`emgDynamicWaveletNetwork()`](https://x-biosignal.github.io/PhysioEMG/reference/emgDynamicWaveletNetwork.md)
    using Morlet wavelet coherence in sliding windows with
    cone-of-influence masking.
  - [`emgCoordinationStructure()`](https://x-biosignal.github.io/PhysioEMG/reference/emgCoordinationStructure.md)
    summarizes network topology (module detection, weighted modularity,
    efficiency, clustering, participation and within-module z-scores).
  - [`emgInterpretNetworkKG()`](https://x-biosignal.github.io/PhysioEMG/reference/emgInterpretNetworkKG.md)
    ranks and annotates high-weight edges with optional node metadata
    and knowledge-graph links.
- Synthetic data generators for examples and testing:
  [`make_emg()`](https://x-biosignal.github.io/PhysioEMG/reference/make_emg.md),
  [`make_emg_contraction()`](https://x-biosignal.github.io/PhysioEMG/reference/make_emg_contraction.md),
  and
  [`make_emg_fatigue()`](https://x-biosignal.github.io/PhysioEMG/reference/make_emg_fatigue.md).

### Bug Fixes

- Corrected the RMS envelope computation in
  [`emgEnvelope()`](https://x-biosignal.github.io/PhysioEMG/reference/emgEnvelope.md)
  for accurate windowed amplitude estimates.
