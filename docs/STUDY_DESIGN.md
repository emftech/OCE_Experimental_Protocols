# Study design: validation of OCE acquisition protocols

This document describes how the validation study behind the manuscript in preparation (simulations matched to experiments for multimeridian MB-mode and synchronized BM-mode acquisition in wave-based OCE) is organized, and which scripts in the two repositories produce each part of it. It contains no results: the data and the numbers belong to the manuscript.

> **About SBM:** the Synchronized BM-mode protocol is a novel acquisition protocol introduced in the thesis of E. Machado Ferrer (PUCP, 2026). It has not yet been published in a peer-reviewed journal.

The work is split across two repositories:

- **[OCE_AcquisitionProtocols_Simulator](https://github.com/emftech/OCE_AcquisitionProtocols_Simulator)**: k-Wave wave fields, acquisition simulation of every protocol, and the simulation sets matched to each experiment.
- **[OCE_Experimental_Protocols](https://github.com/emftech/OCE_Experimental_Protocols)**: acquisition and processing of the experimental data on both OCT systems, and the figures that compare experiment and simulation.

## The four stages

1. **Acquisition simulator (thesis).** A known k-Wave field is sampled with the exact timing of each protocol on the A-line clock of the system being matched, so that the effect of the protocol can be isolated. The thesis formulated multimeridian MB, raster acquisition and SBM on this common basis and derived the SBM timing conditions.
2. **Multimeridian MB on the swept-source OCT.** The protocol that is easiest to implement on a phase-locked system was tested first, on a 200 kHz swept-source OCT and a silicone (Ecoflex) phantom. This stage fixed the experimental chain (field-of-view logging, a thin needle that behaves as a point source, the drive amplitude) and ended in a complete, graded MB dataset: **Study A**.
3. **SBM implementation.** SBM was implemented on the same system and its recovery verified on synthetic data recorded through the acquisition pipeline. Its experimental test needs the excitation to stay locked to the A-line clock in hardware.
4. **Move to spectral-domain OCT.** The protocols were moved to a 50 kHz spectral-domain OCT, whose excitation trigger is derived in hardware from the A-line clock and whose phase is more stable per A-line, at the cost of a four-times slower line rate: **Study B**. Every SBM parameter set was re-derived for the 20 µs clock and a new simulation set was run before the experiments.

## The two studies

| | Study A | Study B |
|---|---|---|
| System | swept-source OCT, 1300 nm, 200 kHz (T_s = 5 µs) | spectral-domain OCT, 1310 nm, 50 kHz (T_s = 20 µs) |
| Phantom | homogeneous silicone (Ecoflex 00-50 + TiO2) | gelatin in 1:1 water-glycerin with TiO2: homogeneous, and with an elliptical inclusion (soft in stiff, stiff in soft) |
| Protocols | multimeridian MB (4-32 meridians), frequency sweep | MB, point-wise raster MB, raster BM, SBM |
| Matched simulations | **set A**: non-dispersive homogeneous medium, same periods, meridians and sampling | **set B**: four gelatin-matched media with frequency-dependent speeds, MB / SBM / raster MB; **measured-medium set**: the inclusion phantoms re-simulated with the speeds and inclusion position measured on them, with the exact settings of each dataset; stiff-inclusion predictions |
| Grading | fixed rules per acquisition (accepted / usable with caveats / not usable) before any cross-experiment analysis | in-band SNR, SBM coherence test against a null distribution of neighbouring frame-DFT bins |

## Protocol definitions

| Protocol | Definition |
|---|---|
| **MB (multimeridian MB-mode)** | at each position along a meridian through the source the beam is held for M A-lines (an M-mode); positions are swept along N meridians and interpolated into an en-face map. The drive is a quasi-harmonic burst triggered once per position. |
| **Point-wise raster MB** | the same M-mode acquisition per position, but on a Cartesian raster grid instead of meridians. |
| **Raster BM** | a continuous raster B-scan with a free-running (unsynchronized) drive. Each A-line is acquired at an unknown excitation phase while the beam moves, so the measured wave is Doppler-shifted by the scan (apparent wavenumber k ± ω/v_scan) and must be referenced per A-line. |
| **SBM (synchronized BM-mode)** | a raster BM scan whose excitation period is an integer number of A-lines (T_exc = P·T_s) and whose trigger is derived from the A-line clock, repeated over N_F frames; the acquisition phase of every sample is known, and the wave is recovered in equivalent time from frame-DFT bin N_P. |

## Processing settings shared by simulations and experiments

- **Estimators:** 1D phase gradient along meridians (MB), 2D phase gradient (PG) and TV-regularized 2D PG (PG-TV), with and without an outward directional filter.
- **2D PG kernel:** 11 px on the common 100 x 100 output grid of the 12 x 12 mm field of view (1.3 mm); fit acceptance R² ≥ 0.7.
- **TV weight rule:** μ = 0.1 · median(k) of the unregularized wavenumber map.
- **Near field:** samples within 1.5 mm of the source are discarded.
- **Background ROI:** an annulus 1.5-5 mm from the source, outside 1.3 times the inclusion ellipse; inclusion ROI inside the ellipse. Metrics: accuracy error E_a, precision error E_p, contrast and CNR.
- **Display convention:** x to the right, y downward (medium-builder convention), so an inclusion at (+2, +2) mm appears below and to the right of the source. Measured maps are expressed relative to the fitted needle position and rotated 180° to match this convention (no mirroring).
- **Data paths:** every study script resolves its inputs through `jbo_paths.m` (environment variables or placeholders); no data are included in the repositories.

## Scripts and the manuscript items they produce

### This repository (OCE_Experimental_Protocols)

| Script | Purpose | Manuscript item |
|---|---|---|
| `Main_Processing_SingleExp_MultimerMB_EMF.m`, `Codes/MultimerMB_Pipeline/`, `Codes/PhaseGradient_Framework/` | MB processing on the swept-source OCT: surface motion (Loupas), narrowband filter, source fit, needle-shadow detection, polar kNN-cubic interpolation, 1D/2D PG and PG-TV | Study A methods |
| `StudyA_SSOCT/Process_Experiments_25_11_2026.m`, `run_videos_25_11_2026.sh` | processes every Study A acquisition | Study A data |
| `StudyA_SSOCT/Clean_NeedleShadow_25_11_2026.m`, `run_clean_25_11_2026.sh`, `Compare_ShadowCleaning_25_11_2026.m` | needle-shadow cleaning as a post-process, and its before/after check | Study A methods |
| `StudyA_SSOCT/Grade_25_11_2026.m` | fixed-rule quality grading | Study A grading table |
| `StudyA_SSOCT/Analyze_Experiments_25_11_2026.m` | group statistics, frequency trends, directional-filter tests | Study A results tables |
| `StudyA_SSOCT/Compare_SimVsExp_25_11_2026.m` | Study A against simulation set A | experiment-vs-simulation figure and table (Study A) |
| `Codes_SBM_Processing/`, `SBM_Protocol/` | SBM acquisition generator and processing (swept-source implementation) | SBM implementation stage |
| `StudyB_SDOCT/Codes/SDOCT_Pipeline/` | SD-OCT file reader, spectral calibration (reversed detector, k-linearization), complex A-lines | Study B methods |
| `StudyB_SDOCT/Scripts/Main_Processing_SingleExp_{MultimerMB,SBM}_SDOCT.m`, `Process_Run_30_11_2026_SDOCT.m`, `run_30_11_2026_SDOCT.sh` | MB and SBM processing on the SD-OCT; MB-SBM test on the homogeneous phantom and SBM negative control | MB-SBM comparison figure |
| `StudyB_SDOCT/Scripts/Process_Run_Inclusions_{MB,SBM}_30_11_2026.m`, `run_Inclusions_*.sh`, `StudyB_SDOCT/Codes/SBM_Inclusion_Analysis/` | inclusion campaign: MB and SBM runs, SBM coherence test, 1.3 mm kernel re-estimation | inclusion results (Study B) |
| `StudyB_SDOCT/Scripts/Process_Raster_Inclusions_30_11_2026.m`, `run_Raster_Inclusions_30_11_2026.sh` | point-wise raster MB and raster BM of the inclusion phantoms, raster BM per-pixel least-squares recovery with two timing models | raster MB / raster BM results |
| `StudyB_SDOCT/Scripts/RasterBM_Timing_Diagnostic_30_11_2026.m`, `run_Raster_BM_AlineTiming_30_11_2026.sh` | raster BM timing diagnostic: clock offset per acquisition and moving-beam (Doppler) wavenumber shift | raster BM table and Discussion subsection on why synchronization is needed |
| `StudyB_SDOCT/Scripts/Analyze_Inclusions_{MB,SBM}_30_11_2026.m`, `Analyze_Raster_Inclusions_30_11_2026.m`, `Figures_Inclusions_SBM_30_11_2026.m` | summary tables of every inclusion acquisition | inclusion summary tables, SBM inclusion composite figure |
| `StudyB_SDOCT/Scripts/Measure_Inclusion_Geometry_30_11_2026.m` | inclusion position and batch speeds measured from the maps | inputs of the measured-medium simulations |
| `StudyB_SDOCT/Scripts/Compare_SimVsExp_SBM_Inclusion.m` | inclusion: experiment against simulation set B | inclusion experiment-vs-simulation table |
| `StudyB_SDOCT/Scripts/Measure_System_Performance_JBO.m` | phase noise (second temporal difference), SNR, axial PSF, lateral spot of both systems | phase-stability and resolution paragraph |
| `StudyB_SDOCT/Scripts/Export_PC_Phantom_StressStrain.m` | digitized stress-strain curves of the Ecoflex phantom | phantom characterization figure (Study A) |
| `Manuscript_Figures/Make_DataFigs_JBO.m` | data figures from the summary tables: acquisition time, simulated density, slope error, SBM Nyquist limit, experiment vs simulation, dispersion, spectra, gelatin references, concordance | corresponding figures |
| `Manuscript_Figures/Make_Fig_Inclusion_ExpSim.m` | measured vs simulated inclusion maps (measured medium) | measured-vs-simulated inclusion figure |
| `Manuscript_Figures/Make_Fig_Timeline.m` | timeline of the four stages | study-design figure |
| `Manuscript_Figures/Make_Video_Inclusion_Waves.m` | companion videos: measured vs simulated inclusion wave fields and speed maps | supplementary videos |

The simulation scripts are listed in [docs/STUDY_DESIGN.md of OCE_AcquisitionProtocols_Simulator](https://github.com/emftech/OCE_AcquisitionProtocols_Simulator/blob/main/docs/STUDY_DESIGN.md).
