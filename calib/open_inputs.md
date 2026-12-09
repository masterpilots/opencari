# Open solar inputs after the FAA package's data (8 December 2026)

Summary of the work behind `opencari/openinputs.py`, `tools/openfeed_update.py` and `data/derived/open_inputs.json`
(METHODS section 1c). The analysis of the potential table is script s24 of the paper's dataset (Zenodo 10.5281/zenodo.24905456);
the Mawson cleaning is implemented in the engine (`openinputs.py`); first passes in `calib/solarmod_open*.py`,
`calib/forbush_open*.py`, `calib/mawson_*.py`.

## What the program's solar inputs are
- **Monthly potential U (SOLARMOD/MV-DATES.L99):** a fixed curve of one monitor's monthly mean count.
  - 1958-01 to 1995-09: Deep River's published monthly means (NOAA NGDC series). The curve is
    U = 668.5 [(8057.7/N)^3.1438 − 1] (N in counts/h / 300); 0.29 MV median over 444 months, 99 % within 1 MV.
  - 1995-10 onward: Apatity rescaled to the Deep River scale. 1995–2013 reproduces only to 1–2 %, because the
    archived Apatity data differ from what was used then.
  - From 2013-08: U is an exact function of column 6 of FORBUSH.DAT (R, the month's mean hourly Apatity count).
    2016-11 to 2026-07: 0.23 MV median.
  - Table months not refreshed after their count changed: 2024-05, 2024-06, 2024-11 (+188 MV), 2022-08, 2025-05.
    2024-01 and 2026-03 have two reference counts in the file.
  - Sources: FAA reports DOT/FAA/AM-11/9 (p. 6, "Deep River equivalent count rate") and AM-21/04 (p. 8: new values
    from Apatity, tuned to Deep River count rates with LUIN2000); the package README names the data providers.
    No document prints the curve.
- **Hourly Forbush factor:** Deep River's hourly counts to 1995-09, then Apatity's, as hour / month mean
  (proven earlier, the paper's Forbush section).
- Oulu tracks U well only because it sits near Apatity in latitude and cutoff.

## The open replacement
- **First choice since 9 Dec 2026: Apatity itself, through NMDB (src Y).** The Polar Geophysical Institute allows
  this use with credit to the Apatity NM station and the Institute (Y. Balabin, email of 9 Dec 2026).
  - NMDB's Apatity (hourly, corrected for pressure and efficiency) is not the program's feed of the same monitor:
    the FAA/NMDB monthly ratio moves from 41.5 (2011) to 43.2 (2026), 0.62 % month to month. Hourly factor (hour /
    month mean): 0.12 % median, 0.54 % p95 over 134,848 hours (0.007 % in 2011–2013, 0.13–0.21 % a year in 2014–2025, 0.39 % in 2026; paper script s26).
  - Monthly: R = NMDB month mean × median FAA/NMDB ratio of the Forbush file's last 6 months with hourly data (run time, from the package).
    With the gain frozen at a cut and applied 1–12 months ahead (2014–2026): 0.12–0.25 % median, 0.8–1.5 % p95,
    3.8 % max. Aug–Oct 2026 (the FAA's first months after the package):
    663/659/636 MV against 642/639/622 (+14 to +21 MV; sigma 28–29 MV). The ACE/GOES fallback that was in use for
    those months (Mawson down) gave 683/667/654.
  - The NMDB download and the comparison scripts are kept private (not part of the release).
- **Monthly (src M, Apatity under 70 % of the month):** Mawson 17-tube count, cleaned tube by tube (no outside input in the tube era), then
  ln R = −0.67066 + ln M + seasonal terms (−0.54 % in January to +0.78 % in April), U = curve(R).
  - Held out: R within 0.25–0.36 % median, 0.86 % p95; U 9–19 MV median, about 2 %.
  - Backtest of the tool, Oct 2024 – Jul 2026 (in-sample constants): 12 Mawson months, 20 MV median (2.4 %),
    38.6 MV max; 9 of 12 within sigma.
- **Monthly fallback (src A, both monitors under 70 % of the month):** ACE/CRIS + GOES-19 SGPS (GOES-16 scale).
  - Held out: R within 0.8–1.4 % median, U within 5–7 %.
  - Backtest: 10 months, 40 MV median (4.0 %), 119 MV max (2026-01, Mawson 16 %); 9 of 10 within sigma.
- **Hourly:** the same monitor's hour / month mean (Apatity above); Mawson: 0.42 % median, 1.37 % p95 since 2016-11; backtest 0.45 % and 1.63 %
  over 9,219 hours.
- **Mawson eras (the Bureau's quick-look files):**
  - 2013-02/03: 12 tubes.
  - 2017-07-30 to 2018-02-26: 17 tubes.
  - 2020-02-14: new recorder.
  - From 2020-09-21: 17 tubes (tube 14 dead).
  - 2020-11 to 2021-03: unusable.
  - From 2024-10-06: per-tube counts (37-column files).
- **Server gaps:**
  - No files from 2024-10-24 to 2025-04-30.
  - Zero counts from 2025-12-10 to 2026-01-14 and from 2026-07-02 to 2026-11-03.
  - 13 of the 26 months from Oct 2024 to Nov 2026 lack 70 % coverage.
- **Barometer: checked (8 Dec 2026).** Mawson's monitor pressure against the Mawson weather station's station pressure
  (NOAA global hourly, WMO 89564; Jan 2016 to Aug 2025, 71,311 hours): a steady −1.74 mmHg (the height difference),
  monthly medians within about ±0.1 mmHg every year, no drift or step. That is under 0.1 % in count. NOAA's 2026 file
  is not posted yet; repeat when it is.

## What limits it
- Apatity scatters 0.44–0.70 % month to month against every other station; Mawson against Oulu, Kerguelen and
  Terre Adélie scatters 0.33–0.36 %. The FAA/Mawson misfit follows Apatity, and is worst Dec–Mar.
- Weather tests (GHCN-Daily, Kandalaksha and Lovozero; daily misfit, 14 winters):
  - Ground snow depth: no relation (r 0.00–0.11).
  - Snowfall cleared after L calendar or business days: r −0.10 to −0.12.
  - A roof load reset by a mild day (high > +1 °C): r −0.29. Held out: r −0.25 / −0.34, monthly spread
    3–7 % smaller. It reproduces the Jan–Feb 2019 sag and recovery.
  - Inside the monthly model (leave-one-year-out): 2011-2025, the term cuts the winter error from 0.49 to 0.35 %
    (p95 in R 1.10 to 0.89 %; coefficient −1.5 % per 100 mm water, 6 standard errors). But 2021-2026, the era that
    matters going forward, it does not help: 0.28 % without, 0.31 % with a coefficient learned on 2011-2021. Apatity's
    winter error is already small since 2020 (0.27 %).
  - GHCN-Daily and NOAA's global hourly archive stopped receiving these Russian stations in August 2025. NOAA GFS
    analyses at Apatity's grid point (public domain, AWS) reproduce the station roof load (monthly correlation 0.96,
    scale 0.833), so a current weather source exists.
  - Decision: not in the engine. Re-test each winter; add it if Apatity's winter errors return.
- Model 1's sunspot input: NOAA SWPC's own sunspot number × 0.973 in place of SILSO. Model-1 dose 2016–2026
  within 0.4 % median (polar 40,000 ft), 2.0 % p95. The constant is refitted yearly on the latest five years. Not wired in: model 1 is not the default.
