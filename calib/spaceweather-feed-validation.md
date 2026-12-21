# Kp and Forbush feeds: validation against the program's files

4 Dec 2026, 8:45–9:30 PM EST (5 Dec, 01:45–02:30 UTC). Scripts: `calib/validate_spaceweather_kp.py`, `calib/validate_spaceweather_forbush.py`. The program's files end on 31 Jul 2026 (KP_INDEX.TXT, FORBUSH.DAT); from 1 Aug 2026 the engine reads the feed files that `tools/spaceweather_update.py` writes (METHODS §1b). Nothing here is a certification; it is the agreement of the open sources with the program's own data over the overlap.

## Kp: GFZ Potsdam definitive index vs KP_INDEX.TXT

Source: `Kp_ap_since_1932.txt` from https://kp.gfz.de/app/files/ (fetched 4 Dec 2026, 9:05 PM EST; CC BY 4.0; Matzka et al. 2021, doi:10.1029/2020SW002641). The program's integer Kp is `round(Kp)`: 2.333 (2+) → 2, 2.667 (3−) → 3.

| period | 3-hour slots | differ | by 2 or more | storm threshold (Kp ≥ 5) disagreements |
|---|---:|---:|---:|---:|
| 1958-01 to 2017-12 | 175,248 | 118 (0.07 %) | 3 | 16 |
| 2018-01 to 2026-07 | 24,952 | 5,943 (23.8 %) | 32 | 167 |

Before 2018 the program's file is the definitive index to 0.07 % (the 118 differences sit in 1985–1986, 1989–1995, 2006 and 2016: later revisions or copying slips in the NGDC files; 61 of them in 1994). From 2018 the program's file carries other public series (KP_INDEX/Readme.txt; checked month by month against archived copies, 6 Dec 2026): NOAA SWPC's estimated Kp from May 2018 to August 2024 (0.32 % of 18,400 slots differ from the NCEI archive of SWPC's daily geomagnetic data, against 69.48 % for the definitive index), the GFZ definitive index for January–April 2018 and September–October 2024, and GFZ's nowcast Kp from November 2024 to the file's end (0 of 5,104 slots differ from GFZ's nowcast archive, https://doi.org/10.5880/Kp.0001). Against the definitive index these spans differ in one slot in four, almost always by one unit, and cross the storm threshold differently in 167 slots (0.7 %). The feed uses the definitive GFZ index where it exists and the GFZ nowcast for the last weeks (labeled `feed-nowcast` in results and said in the warnings). For dates inside the program's file the engine keeps the program's values, so the dual-mode comparison with the program stays exact; the 2018–2026 disagreement is reported here, not patched.

## Forbush factor: station ratios vs FORBUSH.DAT

The program's hourly factor is the count rate of a high-latitude sea-level neutron monitor divided by its monthly mean (AM-21/4 Eq. 1, Lantos 2005). Its file matches the Oulu monitor hour by hour (its counts are Oulu's with an older processing: the counts differ by a slowly varying factor near 1.10 and the ratios agree). We rebuilt the ratio from two open sources and compared every hour of the overlap:

- **Oulu** (Sodankylä Geophysical Observatory, University of Oulu; https://cosmicrays.oulu.fi, online query, hourly pressure-corrected count rate, 1964-01 to 2026-12-05, fetched 4 Dec 2026, 9:10–9:20 PM EST, one request per year). Ratio = count / the calendar month's mean; hours at or below half the month's median are gaps.
- **Bartol Research Institute** monitors (McMurdo, Newark, South Pole, Thule; NSF-supported) from the NOAA NCEI yearly files `bri1957.txt` … `bri2012.txt` (https://www.ngdc.noaa.gov/stp/space-weather/interplanetary-data/cosmic-rays/bartol-neutron-monitor/, fetched 4 Dec 2026, 9:12 PM EST). Same ratio per station; combinations average the stations' ratios.

Whole overlap, hourly (|difference| of the ratio, in percent of the rate):

| source | hours | median | p95 | p99 | notes |
|---|---:|---:|---:|---:|---|
| Oulu | 532,188 (1964–2026) | 0.38 % | 1.32 % | 2.0 % | 2000–2012: 0.30 / 0.93 %; 2013–2026: 0.31 / 1.11 %; 1964–1979: 0.49 / 1.53 % |
| Thule (Bartol) | 449,572 (1957–2012) | 0.44 % | 1.67 % | 2.9 % | 1957–1963 alone: 1.04 / 3.19 % (IGY-era instrument) |
| McMurdo (Bartol) | 445,643 | 0.44 % | 1.52 % | 2.5 % | |
| Thule + McMurdo mean | 472,350 (1957–2012) | 0.38 % | 1.43 % | 2.5 % | 1964–1999: 0.33 / 1.07 %; amplitude scale vs the program on deep hours 0.994 (no rescaling needed) |
| South Pole (Bartol) | 356,740 | 0.48 % | 1.61 % | 2.5 % | mountain station: deep hours scale 0.78, GLE spikes much larger |
| Oulu + Thule + McMurdo | 591,461 | 0.35 % | 1.30 % | 2.4 % | the longest cover |

Both Oulu and the Thule + McMurdo pair meet the acceptance on the whole overlap (median under 0.5 %, p95 under 2 %).

Big events (hours of the listed days; median and max |difference| of the ratio, program's minimum ratio vs the source's):

| event | Oulu | Thule + McMurdo |
|---|---|---|
| 29 Oct – 1 Nov 2003 (Kp 9, Forbush decrease to 0.757) | median 0.63 %, max 2.19 %; min 0.761 | median 0.85 %, max 7.1 %; min 0.763 |
| 20–22 Jan 2005 (GLE 69 spike, ratio 2.19 at 07 UT in the program's file) | median 0.26 %, max 11.9 % (the spike hour) | max 113 % (polar stations see a much larger GLE) |
| 13–15 Dec 2006 (GLE 70) | median 0.31 %, max 2.3 % | max 33 % (GLE) |
| 12–14 Jul 1982 | median 1.2 %, max 6.0 % | median 0.78 %, max 4.2 % |
| 13–15 Mar 1989 | median 0.70 %, max 4.1 % | median 0.51 %, max 1.9 % |
| 24–25 Mar 2024 | median 0.25 %, max 1.1 % | no data (Bartol files end 2012) |
| 10–13 May 2024 (decrease to 0.901) | median 0.44 %, max 1.4 %; min 0.915 | — |
| 10–12 Oct 2024 | median 0.23 %, max 1.0 % | — |
| 1–2 Jun 2025 (decrease to 0.851) | median 0.92 %, max 2.0 %; min 0.856 | — |

The program's file keeps the GLE spikes (its author's note that no modulation is used during solar proton events does not describe the 2005 and 2006 files), and Oulu reproduces them; polar stations overstate them, so a Bartol combination would need a GLE guard that the program does not have.

Dose check on the sweep's 180 storm-hour cases (29 Oct 2003 and 10–11 May 2024, six places, three altitudes, hour codes 0, 1, 7, 13, 19) and the 90 quiet-day cases, engine with the Oulu-built factor against the engine with the program's file:

| day | median | p95 | max |
|---|---:|---:|---:|
| 29 Oct 2003 | +1.41 % | 2.26 % | 2.26 % |
| 10–11 May 2024 | +0.54 % | 1.38 % | 1.38 % |
| 15 Jun 2020 (quiet) | −0.11 % | 0.50 % | 0.50 % |

The storm-day flight of the sweep (BOS–LHR, 29 Oct 2003, 20 UT, 6.5 h): 22.483 µSv with the program's file, 22.699 with Oulu (+0.96 %), 23.542 with Thule + McMurdo (+4.7 %) (values from engine 0.2.9, 21 Dec 2026; earlier engines gave 22.515, 22.731 and 23.576). The 1.4 % offset of 29 Oct 2003 is a normalization difference between today's Oulu series and the older processing in the program's file for that month; it is within the acceptance for the flight (1 %) and just above it for the worst hourly points (2.26 %).

## What the feed does and does not reach

- Kp (GFZ): ready. Definitive where published, nowcast for the latest weeks, labeled; CC BY 4.0.
- Forbush (Oulu): meets the numbers, but Oulu's data terms (https://cosmicrays.oulu.fi/readme.html) allow research, educational and public non-commercial use and ask commercial users to contact the station. The feed code is complete and tested, and ships disabled (`OPENCARI_FEED_FORBUSH=0`) until Oulu's written answer; the request to send is in `docs/oulu-permission-email.md`. Until then, hours after 31 Jul 2026 get factor 1 and the result says so.
- Bartol (NSF): the NCEI files stop at 2012, the institute's yearly files for 2013–2017 are behind an FTP server that no longer answers (4 Dec 2026), and nothing checked exists on the web for 2018 onward (only the real-time plots, which the brief excludes). Validation only.
- The sources were downloaded once for this validation and are not kept in the repo (the Oulu yearly files and the NCEI files are re-fetchable with the scripts' URLs).
