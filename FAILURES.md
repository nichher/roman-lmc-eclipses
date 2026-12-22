# What went wrong

Written so that the next person can skip these. Each entry: what we thought, what was wrong, how we found it, what to do instead. The serious ones come first.

## 1. "439 new eclipsing-binary candidates"
- **Thought:** 439 of our 440 stars were new (one had been reported by Kamat).
- **Wrong:** we had compared only with the older catalogues. Several lists from the same Roman data had appeared between 11 and 19 December. 411 of our stars were already listed as eclipsing and only 16 were in no list.
- **Found:** an independent AI referee report found the 11-13 December lists; our own search then added scope-ml and Prashanth BN's lists, which the report had missed.
- **Instead:** for fresh public data, search Zenodo, Hugging Face and GitHub for other people's lists before writing "new", and repeat the search on the day of release. Dated commits and deposits decide priority, not arXiv.

## 2. Image check looked at the wrong detector
- **Thought:** of 50 random candidates, only 23 showed the dip in both windows.
- **Wrong:** the two windows use different pointings, and for 20 of the 50 stars the star is on another detector in window B. The script used the window-A detector for both, and so looked about 2 arcminutes from the star. With the right detector it is 33 of 50.
- **Found:** while rewriting the script, we compared the detector numbers used with the ones in our own table.
- **Instead:** carry the detector per window, and test that every cutout is centred within a fraction of an arcsecond of the catalogue position.

## 3. The flipped-light-curve test was invalid
- **Thought:** flipping light curves upside down and running the same cuts gave 0 candidates from 107 "clean" false detections, so false alarms were negligible.
- **Wrong:** only 306 of the 796 flipped detections had stored light curves, and they were exactly those that also had a real dip above signal-to-noise 12. The sample was chosen by the real signal, so it could not test false alarms. Also, catalogue dropouts and blending make dips but no brightenings, so a flipped null never sees the main artefacts.
- **Found:** the referee asked why only 306 were stored; we then checked which ones.
- **Instead:** store light curves for the null by the null's own selection, and test artefacts with images and injections. The result is withdrawn.

## 4. The shape cut threw away real eclipsing binaries
- **Thought:** requiring negative skewness and few brightenings would separate eclipses from pulsators.
- **Wrong:** of 433 clean stars it set aside, 379 are called eclipsing by at least one other list. On injections it passes 1,451 of 2,391 clean deep eclipses. On known OGLE stars it keeps 93 of 114 eclipsing binaries (and 8 of 64 RR Lyrae), tuned and evaluated on the same stars.
- **Found:** comparing with the other lists, used as outside labels.
- **Instead:** drop the cut for an eclipsing-binary list, or classify after detection with something that handles long and nearly equal eclipses. Those 433 stars are in `candidates_shape_cut.csv`.

## 5. Periods above 1 day
- **Thought:** our periods were provisional but usable.
- **Wrong:** above 1 day only 1 of 7 with a published value agreed (below 1 day, 111 of 117, up to a factor of two). Two windows of 0.88 and 0.29 days cannot fix a longer period.
- **Found:** comparison with the other lists' periods.
- **Instead:** all 11 periods above 1 day are blank. An earlier, first-pass attempt was worse: the right period was among the allowed ones for only 17 of 28 known binaries.

## 6. The code's defaults are not the settings we ran
- **Thought:** the script plus the description reproduces the result.
- **Wrong:** by default `ts_det.py` uses the original scan, an unclipped detrend and a magnitude limit of 25.5. The run used `TS_SCAN=v3 TS_DETREND=clip TS_MAGMAX=23.5`. Some comments in the scripts are also stale: they give other kept fractions for the shape cut, and say the largest OGLE noise ratio is 1.67 when it is 2.77 (2 of 114 are cut at 1.8). `periods3.py` prints a threshold from OGLE stars, but the one used (0.01) comes from injections (`period_cal.py`).
- **Found:** code review by other models, and a consistency pass over the numbers.
- **Instead:** use `code/run_search.sh`, which sets them. Write settings into the output files.

## 7. The first detrending and scan lost long eclipses
- **Thought:** the standard detrend and median baseline were fine.
- **Wrong:** injections showed only 22% recovery of covered eclipses in the first set-up. Long eclipses that fill much of a window were fitted away, or shifted the baseline and noise estimate.
- **Found:** injection and recovery.
- **Tried:** clipping the fit helped little (25%). A point-to-point noise version raised recovery but gave 447 real against 347 flipped detections, so we rejected it. The one-sided baseline (`v3`) is what we used.
- **Instead:** inject before trusting any search. Longer boxes are still missing.

## 8. Raw detections were mostly not real
- **Thought (first pass):** a flipped null of 20 against 365 meant about 5% false alarms, and a first list of 234 "new" stars followed.
- **Wrong:** catalogue dropouts and neighbour confusion make dips. In the final run 2,254 of 3,661 uncatalogued detections failed the sustained-dip test, and among the 24 brightest of the first list only 11 were eclipsing binaries in images.
- **Found:** looking at the images and light curves.
- **Instead:** require a sustained dip in both windows and check images.

## 9. Claims we made and removed
- "Gold stars have the highest image purity": our own table did not show it.
- Contact-binary numbers, LMC membership of faint short-period stars, pulsator fraction and "no Gaia variability" arguments: too weak. The visual classes were not blind.
- Matching VSX within 2" matched about half by chance (73 against 36 at shifted positions). We use 1".

## 10. Still not solved
- Some real candidates were probably removed by chance matches to older catalogues.
- One reference exposure defines the star list, so stars faded or missing in it are lost.
- Aperture photometry may dilute blended dips. Not tested.
- Fewer real candidates get a period (167 of 440 before withdrawing those above 1 day) than we would expect from injections.
- A bright star can enter its own detrending template. Measured on one detector: median effect 0.999, worst 0.592 in signal-to-noise ratio, none lost.
