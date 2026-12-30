# Analysis scripts

Run from a folder holding `py/` (these scripts), `dl/` (downloads) and `work/` (outputs), for example `python py/survey.py`. Early scripts take `py dl work` as arguments. Package versions are in `requirements.txt`. The scripts are working code, not a package. The raw light curves (several GB of public OGLE archives, KMTNet pySIS files, MOA files) are not stored here and must be downloaded again.

| Paper item | Script | Output in `results/` |
|---|---|---|
| Positional matches and chance rates | `xm.py`, `chance.py`, `xw15.py`, `moa.py`, `chm.py` | `matches.json` |
| First-stage search | `scan.py`, `sel.py`, `auto.py` | `auto*.json` |
| Fits with correlated noise (Table 1) | `gp.py`, `events.py` | `ev_*.json` |
| Rule 4, V and I brightening | `vcheck.py`, `v04308.py`, `m15613.py` | printed |
| Rule 5, other excursions | `flat3.py` (final), `flat.py`, `flat2.py` | printed |
| Injections: efficiency, neighbors, dust | `injfin.py` | `if_*.json` |
| Injections with every single-band rule, pooled with the above | `injfull.py`, `survfull.py`, `cmpeff.py`, `rates3.py`, `dust3.py` | `ig_*.json`, `ip_*.json` |
| Same tests on all 733 survivors | `survey.py`, `survey_refit.py` (two fits that needed a different solver) | `sv_*.json` |
| Expected numbers | `expect.py`, `rates.py`, `lprate.py` | printed |
| Blending from pulsation | `blend.py` | printed |
| Distance of DSCT-04646 | `dsctdist.py` | printed |
| Long-period variables | `lpvscan.py`, `lpvfit.py`, `fsfit.py` | `fit_o3lpv.json` |
| Neighbor-lensed RRLYR-08624 | `f8624.py`, `w06.py` | printed |
| Expected rates, ZTF and ASAS-SN targets | `exprate.py` | printed |
| Read-only extraction from the Star SETI cache | `extread.py` | list of stars, not included |
| Search, tests and injections, ZTF and ASAS-SN (Table 2) | `extscan.py`, `extgp.py`, `exteff.py` | `ztf_gp_*.json`, `asassn_gp_*.json` |
| Magellanic Clouds and disk Cepheids | `mcgp.py`, `injfin.py`, `gdc.py` | `mcgp_*.json`, `if_lmc_src.json`, `if_smc_src.json` |
| RRLYR-04308 and 05506 after the event | `knownvar.py` | printed |
| Coverage of the known events; ATLAS requests | `ztfk.py`, `asnk.py`, `atlas.py` | printed |
| Match to Gaia and OGLE plane events | `vz.py` | printed |
| Mira and delta Scuti list and rates | `mdlist.py`, `mdrate.py` | `../../miras-and-delta-scuti-list.csv.gz` |
| Mira search, retest, injections (Table 3) | `mira.py`, `mdre.py`, `mdsum.py` | `re_*.json`, `inj_*.json` |
| Events cataloged as Miras | `mdflat.py`, `flatr.py`, `tm.py` | `flat_top.json` |
| Alerts that are Miras | `mdmatch.py`, `mdknown.py` | printed |
| ASAS-SN Miras and delta Scuti stars | `mdasn.py`, `mdext.py` | `asn_*.json` |
| Lens distances, optical depths, lens light and separations (Section 9) | `science.py`, `lenslim.py`, `ratefrac.py` | printed |
| Spectra, Gaia DR4 and Sagittarius membership (Section 9.2, 9.5) | `spec3.py`, `arch.py`, `dlk2.py`, `ep2.py`, `ep3.py`, `vvv.py`, `sgr4.py`, `sgr5.py` | printed |
| Lens posteriors (Table 2) | `bayes.py` | printed |
| Chance of seeing each lens (Section 8.3) | `seelens.py` | printed |
| Two-source and two-lens fits (Table 3) | `binrun.py`, `binrun2.py` (run `binf.py`, `binf2.py`), then `binsum.py`, `comptab.py` | printed |
| Bad night in 29501 | `night295.py`, `drop295.py`, `drop295l.py` | printed |
| Distance statistics (Sections 6.3, 8.5) | `dstat.py`, `dstat2.py` (pooled injections) | printed |
| Second source with orbital motion; unrestricted fit of 15613 (Section 8.4) | `orbit.py`, `unb.py` | printed |
| Relative velocities in the rate; dust with a blend and rule 4 | `vrel.py`, `dustblend.py` | printed |
| Membership with the parallax imposed; frame of the lens motion; blending and rule 4 | `memb2.py`, `frame.py`, `colblend.py` | printed |
| Stress tests of 15613 (Sections 4.2, 8.5) | `stress.py`, `drift.py` | printed |
| Data behind the figures | `figdata_events.py`, `figdata_other.py` | `paper/figures/data/` |

The acceptance rules, fixed before the correlated-noise fits, are in `research/acceptance.md`.
