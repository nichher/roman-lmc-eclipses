# Code
The research scripts as run, with local paths replaced. They are not a polished package, and **not every step can be rerun from here** (see the last section).

Python 3 with numpy, scipy, astropy, pyarrow; lz4 for the image check. Roman data are read from the public bucket `s3://stpubdata/roman/public/` over HTTPS. Set `ROMAN_LMC_DIR` to a work folder (default `./work`) with subfolders `p3/`, `p4/`, `dl_ocvs/`, `dl_viz/`.

| step | scripts |
|---|---|
| search, per detector | `run_search.sh` (calls `search/ts_det.py`); output goes to `p3/res3/<run>/o/1018_<det>/` |
| injections | the same with `TS_EBINJ=4200 TS_EBLC=1` (into `p3/res4/`), then `catalogue/ebinj_chain.py` |
| catalogue | `catalogue/ocvs_load.py`, `gaia_dr4b.py`, `build_v3.py`, `referee_fixes.py` |
| periods | `catalogue/periods_inj.py`, `periods3.py` (with `USE1006=0 POUT=p3/periods3_no1006.json` for the published periods), `period_cal.py` |
| OGLE recovery | `catalogue/ogle_recov.py` (`RES=p3/res3 SUF=_v3`), `ogle_recov2.py` |
| other lists | download into `p4/dl_*` (`compare/dl_zenodo.sh`), then `compare/xm2.py`, `overlap.py`, `ogle_recall.py`, `periods_cmp.py`, `compl.py` |
| image check | `catalogue/expmeta.py`, `imagecheck/imgstack.py`, `grade.py`, `imgsum.py`; `sample_ext.py`, `imgext.py`, `grade_ext.py` |
| these files | `release/make_release.py OUTDIR` |
| extra checks | `checks/` (held-out splits, the invalid flipped null, detrending test) |

`inputs/` holds the star samples and hand-made labels used by the image check.

## What is not scripted
- The downloads of the OGLE ephemeris table, the VizieR tables, the EROS-2 and MACHO tables and the other lists' files were largely run by hand.
- The merge of the Gaia DR4 query results into `gaia_eb_list.json`, and the position lists for the program 1006 photometry, were one-off commands.
- `ogle_recov.py` has the two window times hard-coded.
- Do not redistribute rows of scope-ml/roman: it has no licence file.
