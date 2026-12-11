# Blending Behind Implausible Companion Masses in Gaia DR4 Resolved Pairs, a Gaia-Only Dimming Event, and Candidate Counter-Orbiting Triples (AS-048)

> **Wording revised 9 December 2026.** The title and summary now state what was measured and credit earlier work. Earlier archived versions keep the title they were published under.

**The Gaia DR4 `nss_resolved_pair` Blended-VIM Phantom-IMBH Trap (Up to 525,542 M_sun), Three High-Latitude Field Dippers Verified Across 11 Years of Gaia DR4 and ZTF DR23, Unambiguously Counter-Orbiting 3D Triples, and Cross-Modal Anomaly Vetting**

- **Author:** Sean Russell (Space Dealer, Slop Dealer Research Institute, Perth, WA, Australia)
- **Full Paper:** https://slopdealer.com/research/papers/as-048/
- **Verification:** Run `python verify_as048.py` to independently reproduce all core claims live against ESA Gaia DR4 TAP, SIMBAD CfA TAP, and VizieR CfA.

---

> **Catalogue audit notice (11 December 2026).** 1 object gets a correction or a credit to earlier catalogue entries, with its status unchanged. See the [notice in this file](#catalogue-audit-notice-11-december-2026) and `tables/catalogue_audit_20261211.csv`. The archived versions before this one predate the notice.

## Executive Summary

This archive packages four independently audited all-sky Gaia DR4 forensic and multi-survey discovery tracks, enforcing zero overlap against Space Dealer Studies AS-001 through AS-047 and live `gaiadr4.bh_two_body_orbit`, together with controlled statistical baselines, 11-year multi-survey verification, and explicit instrumental rejections:

1. **Track 1 (Headline Gaia DR4 Pipeline Audit): The `gaiadr4.nss_resolved_pair` Blended-VIM Phantom-IMBH Trap**
   - Across the 22.8-million-row `gaiadr4.nss_resolved_pair` table, even under clean quality filters (`flags = 0` and `tuwe_primary < 2.5`), Gaia DR4 reports **`1,567` pairs** with invisible-companion lower-limit mass `primary_inv_companion_mass_low_lim >= 10 M_sun` (`1,174` `DiverseJerk`, `391` `DiverseAcceleration`, `2` `ResolvedPairJerk`), **`819` pairs** `>= 50 M_sun`, **`621` pairs** `>= 100 M_sun` (`494` `DiverseJerk`, `127` `DiverseAcceleration`), and **`103` pairs** `>= 1,000 M_sun` (`88` `DiverseJerk`, `15` `DiverseAcceleration`), peaking at **`525,541.8 M_sun`** (`DiverseJerk`) and **`19,057.6 M_sun`** (`DiverseAcceleration`) on low-mass field stars.
   - **Controlled Population Proof (`OR = 23.68`, `p = 1.54e-102`):** Auditing all `493` unique clean `DiverseJerk >= 100 M_sun` primaries and `125` clean `DiverseAcceleration >= 100 M_sun` primaries against matched controls (`500` clean `DiverseJerk` pairs at `0.05-1.0 M_sun` and `500` clean `ResolvedPairLinear` pairs) exposes a two-ingredient instrumental mechanism:
     1. **`ipd_frac_multi_peak > 0` (close unresolved/blended window PSF):** `424/493` (**`86.0%`**) in `DiverseJerk >= 100 M_sun` and `105/125` (**`84.0%`**) in `DiverseAcceleration >= 100 M_sun`, compared to `103/500` (**`20.6%`**) in low-mass `DiverseJerk` controls (`OR = 23.68`, Fisher `p = 1.54e-102`; `DA`: `OR = 20.24`, `p = 5.79e-40`) and `168/500` (`33.6%`) in `ResolvedPairLinear`.
     2. **Extreme 66-Month Photometric Swings (20.5x Control Amplitude):** Median `gaiadr4.vari_summary` `trimmed_range_mag_g_fov` reaches **`0.430 mag`** in `DiverseJerk >= 100 M_sun` (**`20.5x`** higher than `0.021 mag` in low-mass `DiverseJerk` controls and `8.3x` higher than `0.052 mag` in `ResolvedPairLinear`) and **`0.191 mag`** (`9.1x` higher) in `DiverseAcceleration >= 100 M_sun`. Among the top 20 vetted `260-2,711 M_sun` pairs, **`17/20` (`85%`)** show large photometric swings (`std = 0.13-0.49 mag`, `dip = 0.5-1.77 mag`).
   - **Direct Scan-Angle Window-Switching Case Study (`Gaia DR4 49431263941291776`):** Claimed clean `m_inv >= 367,076.7 M_sun` (`flags = 0`, `tuwe_primary < 2.5`, `sep = 0.429"`, `G = 15.72`, `ipd = 50`). Its live 66-month EpochPhotometry (`N = 40`, `range = 1.241 mag`) jumps bimodally by `~0.77 mag` (a factor of ~2x in flux) between `G = 16.05` and `G = 15.28`, proving scan-angle-dependent close-pair blending and variability-induced motion (VIM) drive spurious astrometric jerk that inflates `primary_inv_companion_mass_low_lim` by `3-6` orders of magnitude.

2. **Track 2 (Headline Sky Discoveries): Three High-Latitude Field Dippers Verified Across 11 Years (Gaia DR4 2014-2020 + Per-Filter ZTF DR23 2018-2025)**
   - All three targets have **zero prior entries** across SIMBAD (`20"`), AAVSO VSX (`15"`), ASAS-SN (`II/366`, `15"`), ZTF Chen et al. 2020 (`10"`), Gaia DR3 `vari_summary`, Gaia DR4 `vari_classifier_result`, Gaia DR4 `nss_two_body_orbit`, and Zenodo, with clean astrometry (`RUWE = 0.995-1.009`, `ipd_frac_multi_peak = 0`) and archival NASA TESS coverage:
   - **`Gaia DR4 3635262660092409856`** (`RA = 200.50502 deg`, `Dec = -5.13108 deg`, `b = +56.9 deg`, `G = 15.93`, `M_G = +9.81`, `d = 167.6 pc`, isolated M dwarf `Teff = 3,540 K`, `0` neighbors `<10"`, TESS Sectors `46, 91`): Suffered a **one-off 500-day complex fading event** (`+0.716 mag` deep at `MJD 56897`, secondary `+0.324 mag` dip at `MJD 57257`, `d(BP-RP) = +0.124`) in 2014-2016, followed by **9 consecutive years (2016-2025) of flat quiescence** across Gaia DR4 and `756` per-filter ZTF DR23 epochs (`zg N=287`, `zr N=356` with `mad = 0.0171`, `zi N=113` with `mad = 0.0098`; `0` dips `>0.10 mag`), consistent with a single transiting debris cloud or exocomet/planetesimal occultation.
   - **`Gaia DR4 4219365563669874304`** (`RA = 306.89110 deg`, `Dec = -4.19604 deg`, `b = -23.3 deg`, **bright `G = 13.00`**, `M_G = +3.24`, `d = 897.7 pc`, high-velocity thick-disk/halo `RV = -118.0 km/s` subgiant `Teff = 5,381 K`, `R = 2.20 R_sun`, TESS Sectors `54, 81`): Exhibits a razor-flat Gaia baseline (`bright_max = 0.003 mag`) broken by a **14-day-long 100%-achromatic (`d(BP-RP) = +0.016 mag`) `+0.376 mag` occultation** (`MJD 57461-57475`), independently confirmed across **`1,350` per-filter ZTF DR23 epochs** showing recurring multi-week achromatic dipping episodes (`zg dip = 0.437 mag`, `zr dip = 0.421 mag`, `21` epochs `>0.10 mag` across `MJD ~58365, 59050-59190, 60140-60290, 60885-60925`), which folds at P = 47.92 d with a secondary eclipse at phase 0.293, so the star is an eccentric eclipsing binary, not a disk occultor.
   - **`Gaia DR4 46335829473881600`** (`RA = 61.18450 deg`, `Dec = +16.83649 deg`, `b = -25.7 deg`, `G = 13.88`, `M_G = +3.91`, `d = 986.1 pc`, solar-type `Teff = 5,726 K`, `0` neighbors `<10"`, TESS Sectors `43, 44, 70, 71`): Confirmed across `1,496` ZTF DR23 epochs (`115` `zr` and `26` `zg` dips to `+0.47-0.52 mag`, `~11.02 d` spacing) as a bright, completely uncatalogued detached eclipsing binary missed by Gaia DR3/DR4 and ground catalogs.

3. **Track 3: Binnendijk Node-Degeneracy Audit of All 809 Gaia DR4 3D Triples (`OrbitalAlternativeMultiple`)**
   - Because pure astrometric Thiele-Innes orbits carry a `+/- 180 deg` ascending-node sign ambiguity (`Omega -> Omega + 180 deg`), evaluating mutual inclination from a single branch can misclassify near-edge-on (`i ~ 90 deg`) aligned triples as retrograde. Recomputing exact Binnendijk (1960) Campbell elements across both branches (`min(i_mut_A, i_mut_B)` and `max(i_mut_A, i_mut_B)`) for all `809` `sig >= 5` `OrbitalAlternativeMultiple` triples isolates **`8` strictly unambiguous opposite-handedness retrograde 3D triples** (`min(i_mut) >= 95 deg`, `sig >= 8`, where one orbit is clockwise and the other counter-clockwise on the sky, ruling out prograde geometry under both branches):
     - **`Gaia DR4 5115189780477670656`** (`G = 10.78`, `sig = 14.28`, `P = 696.4 / 10.1 d`, `i1 = 170.8 deg`, `i2 = 39.7 deg`, **`i_mut = 136.4 or 142.6 deg`**)
     - **`Gaia DR4 5422718024510879616`** (`G = 11.91`, `sig = 16.62`, `P = 1,716.0 / 39.5 d`, `i1 = 155.4 deg`, `i2 = 36.2 deg`, **`i_mut = 134.9 or 139.5 deg`**)
     - **`Gaia DR4 1629472560168891520`** (`G = 9.94`, `sig = 10.90`, `P = 107.9 / 5.7 d`, `i1 = 15.9 deg`, `i2 = 145.1 deg`, **`i_mut = 129.2 or 161.0 deg`**)
     - **`Gaia DR4 2040301369041928192`** (`G = 11.30`, **`sig = 41.05`**, `P = 2,503.7 / 77.3 d`, `i1 = 7.0 deg`, `i2 = 130.7 deg`, **`i_mut = 126.9 or 134.0 deg`**)
     - **`Gaia DR4 6678351271116310528`** (`G = 13.69`, `sig = 16.15`, `P = 3,091.2 / 80.1 d`, `i1 = 168.8 deg`, `i2 = 51.3 deg`, **`i_mut = 124.0 or 131.9 deg`**)
     - **`Gaia DR4 5631957531114701056`** (`G = 12.89`, `sig = 24.39`, `P = 1,077.7 / 149.1 d`, `i1 = 148.4 deg`, `i2 = 34.4 deg`, **`i_mut = 114.0 or 177.2 deg`**)
   - Also catalogs the **`27.92 sigma` exact `5.011:1` period-ratio triple `Gaia DR4 1989256644804368640`** (`P_out = 265.81 d`, `P_in = 53.05 d`, `i_mut = 49.8 or 102.4 deg` in the Kozai-Lidov window, `MSC = 0`, `VSX = 0`, `Zenodo = 0`) and three uncatalogued near-edge-on node-ambiguous triples (`4081433414825786240`, `G = 7.86` `HD 219497` = `1911653663863572480`, `811736316295631360`).

4. **Track 4: Five-Modality Cross-Modal Anomaly Vetting, Isolated Wide-Triple Lead, and Clean Null Controls**
   - Scoring `7,910` clean full-sky stars carrying five independent physical views (HRD, XP spectra, RVS spectra, 66-month variability, kinematics/astrometry) blindly recovers fast-rotating active binary `ASASSN-V J155046.46+305406.8` (`Gaia DR4 1321212174535699840`, `P = 0.586 d`, `RUWE = 7.90`, `2,044 K` XP-vs-RVS split) while forensically vetoing single-band uncorrelated BP-vs-G contamination on `5411148555158580864` (`+0.57 mag` BP spikes at flat G, `b = +4.9 deg`).
   - Documents an isolated `3.05"` wide-triple mass-gap candidate (`4044526172423743488 + 4044526176793908096`, `M_G0 = +1.03`, `P = 62.92 d`, `m2_anc = 3.71 M_sun`, flat `66m std = 0.0012 mag`, `b = -9.2 deg` bulge-density caveat) plus clean null controls on edge-on self-lensing (`18` binaries; `6907829587034411520` `+11.7 mmag` pulse dated to `J2017.5` `phase = 0.058`, post-periastron tidal phase), supernova-kicked broken triples (`0/48`), and isolated `N >= 5` high-latitude field hierarchies (`0/3,206` hubs with `bg_2deg < 20`).

---

## Archive Contents

- `verify_as048.py` - Standalone live ESA Gaia DR4 TAP + SIMBAD + VizieR CfA verification script
- `tables/track1_phantom_imbh_census_and_records.csv` - Track 1 all-sky census, enrichment controls, and clean `>= 5,000 M_sun` record holders
- `tables/track2_uncatalogued_11yr_dippers.csv` - Track 2 uncatalogued high-latitude field dippers verified across Gaia DR4 + ZTF DR23
- `tables/track3_node_audited_3d_triples.csv` - Track 3 Binnendijk node-degeneracy-audited unambiguous retrograde and `5:1` resonant triples
- `tables/track4_crossmodal_vetting_and_null_controls.csv` - Track 4 blind cross-modal vetting, caveated wide-triple lead, and null controls
- `figures/` - Publication diagnostic figures for Tracks 1, 2, and 3
- `.zenodo.json`, `CITATION.cff`, `LICENSE`, `manifest.json`

![Track 1: Blended-VIM Phantom-IMBH Trap](figures/fig1_nss_resolved_pair_phantom_imbh_trap.png)
![Track 2: 11-Year Verification of Gaia DR4 4219365563669874304](figures/fig2_dipper_4219365563669874304_11yr.png)
![Track 2: 11-Year Verification of Gaia DR4 3635262660092409856](figures/fig3_dipper_3635262660092409856_11yr.png)
![Track 3: Node-Degeneracy Audit of 809 3D Triples](figures/fig4_3d_triples_node_degeneracy_audit.png)

## Catalogue audit notice (11 December 2026)

Every published object was checked again against SIMBAD, the Gaia DR3 variability, classification and orbit tables, AAVSO VSX, ASAS-SN, the ZTF and ATLAS variable catalogues, the Multiple Star Catalog, the Washington Double Star Catalog, SB9, Milliquas, the Kepler and TESS eclipsing-binary catalogues, a position sweep of recent VizieR catalogues and Zenodo. 1 object gets a correction or a credit to earlier catalogue entries, with its status unchanged.

Machine-readable copy: `tables/catalogue_audit_20261211.csv`. The corrected object catalogue is at https://slopdealer.com/research/catalog/.

| Gaia DR4 source ID | Name in this study | Status | What the catalogues show |
| --- | --- | --- | --- |
| `1989256644804368640` | Gaia DR4 1989256644804368640 | Not in the site catalogue | Gaia DR3 already lists an orbit with a 266.4 day period for this star (Gaia Collaboration, Arenou et al. 2023), which matches the 265.8 day orbit here. The 53 day inner orbit and the triple are reported here. |

## Acknowledgements

This work uses public data from the European Space Agency mission Gaia, processed by the Gaia Data Processing and Analysis Consortium (DPAC); the NASA TESS mission, with data from the Mikulski Archive for Space Telescopes (MAST); the Zwicky Transient Facility; the SIMBAD database and the VizieR catalogue service, operated at CDS, Strasbourg; the AAVSO International Variable Star Index (VSX); the All-Sky Automated Survey for Supernovae; the Multiple Star Catalog (Tokovinin). Earlier designations and papers for individual objects are credited in the tables and notes above.
