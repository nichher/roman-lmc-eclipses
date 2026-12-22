# roman-lmc-eclipses

[![DOI](https://zenodo.org/badge/1506852284.svg)](https://doi.org/10.5281/zenodo.25522371)

Eclipsing-binary candidates from a first two-epoch search of Roman Space Telescope commissioning data of one field in the bar of the Large Magellanic Cloud (program 1018, F146 filter, November 2026), and how they compare with other public lists from the same data.

**This is not a new catalogue and not a paper.** Most of these stars were already public. We had drafted a paper, shelved it, and are posting the list, the comparison and our mistakes in case they help. Nothing here is peer reviewed.

## Headline numbers
(other lists as downloaded on 22 December 2026 UTC; match radius 0.3")

- **440 candidates** that are not in the older catalogues we checked (OGLE-IV, VSX, Gaia DR3 and DR4, EROS-2, MACHO).
- **411** of them were already listed as eclipsing in another public list of Roman data.
- **13** more were listed as variables of another or no particular type.
- **Only 16** are in none of the other lists we checked. In an image test 6 of them show the dip in one observing window and none in both, and 2 look like artefacts by eye. Treat them as doubtful.
- The five lists (ours included) hold 7,570 distinct stars called eclipsing; 3,901 of those are in one list only.
- In an image test of 110 random candidates of ours, 95 show the dip at the star in at least one window and 73 in both (the sample slightly under-represents the 16 unlisted stars). The same test finds only 69 of 110 artificial dips in both windows.

## Files
| file | content |
|---|---|
| `candidates.csv` | the 440 candidates |
| `candidates_shape_cut.csv` | 433 more stars that passed the quality cuts but failed our light-curve shape cut. **The cut was too strict**: 379 of them are listed as eclipsing elsewhere, and 7 are in no list. Some are certainly other kinds of variable |
| `comparison/` | summary tables (counts only) |
| `FAILURES.md` | what went wrong, how we found it, what to do instead |
| `code/` | the scripts |

## How to use the list
- For stars to follow up, start with those also listed as eclipsing elsewhere, or with `dip_seen` in both windows.
- Check the images yourself before relying on any single star.
- Do not use the list for population statistics: our search misses most systems (see Limits).
- All lists start from the same Roman pipeline photometry, so agreement between them is not independent confirmation.

## Columns
| column | meaning |
|---|---|
| `id` | our own label |
| `ra_deg`, `dec_deg` | position in degrees from the Roman pipeline catalogue (November 2026) |
| `f146_ab` | brightness in F146, AB magnitude |
| `class` | `gold`: the deepest point is more than 0.01 d from both ends of both windows. `standard`: the rest. Gold is not a measured higher purity |
| `depth_A`, `depth_B` | fraction of the flux missing in the best box. Window A is 29-30 November 2026 (0.88 d), window B is 17 November (0.29 d) |
| `snr_A`, `snr_B` | box-search signal-to-noise ratio (not a calibrated significance) |
| `dip_bjd_tdb_A`, `_B` | centre of the best box, Barycentric Julian Date (TDB), Earth-centred |
| `detector_A`, `_B` | Roman WFI detector in each window |
| `period_d` | provisional period in days; the true one may be half or double. Blank if not measured, and for anything above 1 day (withdrawn) |
| `image_sample` | blank if not image-tested; `random` or `unlisted` (one of the 16) |
| `image_A`, `image_B` | `dip_seen` if the difference image shows a point-like dip at the star, else `not_seen` |
| `image_testable_A`, `_B` | `yes` if an artificial dip of the same depth was recovered there. `not_seen` with `no` says little |
| `artefact_by_eye` | `yes` for two stars judged artefacts from their light curves |
| `listed_anywhere` | best entry in any of the lists below |
| `in_vishnu597`, `in_scope_ml`, `in_cao_skydex`, `in_bn`, `in_kamat` | `eclipsing`, `other_variable`, `unvetted_or_rejected` or `no` |
| `sep_*_arcsec` | distance to the matched entry |
| `in_jwst_wang2025` | within 0.5" of a periodic variable of Wang et al. 2025 |

`candidates_shape_cut.csv` has the same columns without the period and image columns.

## Limits
- Of injected eclipses at least 10% deep and with at least half an eclipse in each window, the search detects 0.68 and the final list keeps 0.40. Counting the chance of catching an eclipse at all, it is far lower for periods above 2 days.
- The longest search box is 2 hours.
- Periods below 1 day agree with a published one, up to a factor of two, for 111 of 117.
- The image test cannot tell an eclipse from a pulsation, or separate blends closer than about 0.1".
- We did not check the AAVSO forum list of 353 single-dip stars (no table found), a list of 53 delta Scuti stars without a position table, or anything published after our download.

## Data acknowledgement
This work is based on observations made with the NASA Nancy Grace Roman Space Telescope. Roman is supported by NASA's Science Mission Directorate. The data were obtained from the Mikulski Archive for Space Telescopes at the Space Telescope Science Institute, which is operated by the Association of Universities for Research in Astronomy, Inc., under NASA contract NAS5-26555 for Roman. These observations are associated with the Commissioning Program, PID 1018 and 1006.

## The other lists (please cite and credit them)
| column | source | licence |
|---|---|---|
| `in_vishnu597` | vishnu597, [roman-wfi-lmc-timeseries-variables](https://huggingface.co/datasets/vishnu597/roman-wfi-lmc-timeseries-variables) | CC0 |
| `in_scope_ml` | [scope-ml/roman](https://github.com/scope-ml/roman), commit 30c93ce, `m_eye_labels.csv` | no licence file found. None of its rows are copied here; we give only our own match flag and separation |
| `in_cao_skydex` | A. Cao, A. Cao & P. Cao, [doi:10.5281/zenodo.25146633](https://doi.org/10.5281/zenodo.25146633) | CC BY 4.0 |
| `in_cao_skydex` | classes of the dip stars from [skydex pull request 1143](https://github.com/macrogrants/skydex/pull/1143) | CC BY 4.0 (the repository's licence for scientific content) |
| `in_bn` | Prashanth BN, Zenodo [25322565](https://doi.org/10.5281/zenodo.25322565), [25406915](https://doi.org/10.5281/zenodo.25406915), [25474319](https://doi.org/10.5281/zenodo.25474319), [25249155](https://doi.org/10.5281/zenodo.25249155), [25276047](https://doi.org/10.5281/zenodo.25276047) | CC BY 4.0 |
| `in_kamat` | N. M. Kamat, [doi:10.5281/zenodo.25114896](https://doi.org/10.5281/zenodo.25114896) | CC BY 4.0 |

Older catalogues: OGLE-IV Collection of Variable Stars (Pawlak et al. 2016, Acta Astron. 66, 421; Soszynski et al. 2016, Acta Astron. 66, 131; Soszynski et al. 2023, Acta Astron. 73, 105; [OGLE](https://ogle.astrouw.edu.pl)), VSX (Watson et al. 2006), Gaia DR3 and DR4 (ESA/Gaia/DPAC), EROS-2 periodic variables (Kim et al. 2014, A&A 566, A43), MACHO variables (VizieR II/247), JWST variables (Wang et al. 2025, ApJS 279, 56). This work used VizieR (CDS, Strasbourg). The commissioning team showed variable stars from these data on 7 December 2026, before any of these lists.

## Who did this, and licences
Nicholas Hernandez ([ORCID 0009-0006-0642-0016](https://orcid.org/0009-0006-0642-0016)). The code and the text were written with Claude (Anthropic).

Code: MIT (`LICENSE`). Data and text: CC BY 4.0 (`LICENSE-data`). Third-party material keeps its own terms. To cite, see `CITATION.cff`.
