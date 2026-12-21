# Provenance of the data behind the opencari engine

All numerical inputs come from the public FAA CARI-7A package `cari_7Aexe.zip` (SHA-256 `6e330e8b8aac148be8a5f2c68898a6750dd9d5a311407b73a7eaa7a3964fc0cf`, 21,541,742 bytes, downloaded from https://www.faa.gov/sites/faa.gov/files/data_research/research/med_humanfacs/aeromedical/cari_7Aexe.zip as linked on the FAA CARI-7 page), unpacked in the project at `cari/extract/CARI_7A_DVD/`, plus two derived tables made from that program's own output (section 2). No FAA source code was used; none is public.

## 1. Shipped files read by the engine

| file | bytes | SHA-256 | role |
|---|---|---|---|
| `cari7a_4.2.0(intel_linux)` | 1812133 | `7546c66edfb030dd00608761f211c816db07e41ce334b3359f71000d8bdd5bfe` | reference executable (not run by the engine) |
| `cari7a420.exe` | 1677312 | `9637539555482f428ad23482c0ea75657e57985c3a887e1802556e2018305879` | reference executable (not run by the engine) |
| `README.TXT` | 27910 | `a5a3e94288de1cb6da2dd22dc5cf493b776287bf52d9c57c9d48041928341771` | documentation |
| `Linux_user_note.txt` | 986 | `85a955321316d1d44b41f85d651c450e904260eb52f81b67e7329c658a855d64` | documentation |
| `ATMOSPHERE/FT-GM.DAT` | 10527 | `11cd7dc8f836cc829d16f410cf03855493760e9e219fc99b869898cf634fe421` | feet to depth table (1976 US Standard Atmosphere) |
| `SOLARMOD/MV-DATES.L99` | 16000 | `dc50b7ba84973bc43aa55e2089b7a0d97b230dcb2b44e463177b53c24589d87d` | monthly heliocentric potentials (CARI-6 series, FAA) |
| `SOLARMOD/MORDATES.2K` | 53 | `29c5cf10776a467f5b8b4dede343e474cdbbc793b5e499ba5698ee7f4bfee523` | user overrides of potentials |
| `KP_INDEX/KP_INDEX.TXT` | 1450712 | `b83e8c81165a6c82174efa8cb1f0b04004a1bdd472a6539f62892872ef93f6f3` | Kp index 1958-2026 (NGDC/GFZ format) |
| `FORBUSH/FORBUSH.DAT` | 28645631 | `7a7cd5bcfe5071108ed683a3503607b76e4b6d3e61c53d8a22b92b1cda301107` | hourly neutron-monitor ratios 1957-2026 (WDCCR data, FAA processed) |
| `AIRPORTS/AIRPORTS.DAT` | 463764 | `bfce8ff3726364b1d50df500c9e7606f95da1be6a7dbafb3d9ddd2c0525e6dea` | airport coordinates; 117 entries with a wrong sign or digit are corrected by default from OurAirports (public domain) in `opencari/airport_corrections.py`, see `docs/AIRPORTS-AUDIT.md` |
| `AIRPORTS/NEWPORTS.DAT` | 4914 | `073e86fcea5ebb031a05a7e56f61ec5438f55ff5d7a1cc767cdad9a40dcc5c23` | user airports |
| `CUTOFFS/DGRF1990.1X1` | 447804 | `568be10a007ea318779fdd8552ac1f90c8dac135ec8a80ee27ca377f15aefce1` | vertical cutoff grid (Smart and Shea) |
| `CUTOFFS/IGRF1980.1X1` | 447804 | `f48705c6b647caea63ca757aa274fb35b1b6b2c96428bc7233af36459a1ca3d5` | vertical cutoff grid (Smart and Shea) |
| `CUTOFFS/IGRF1995.1X1` | 447804 | `dc2a7c86eb9822345d9cad7316ce8da4e16702e7533293cb63376ab7739f30fa` | vertical cutoff grid (Smart and Shea) |
| `CUTOFFS/IGRF2000.1X1` | 441198 | `3e85017cffc700a8f26a3ccf0501de2c34cf361bc6938991530fdd31e8689d7f` | vertical cutoff grid (Smart and Shea) |
| `CUTOFFS/IGRF2010.1X1` | 441144 | `27c4978273bd8684b0e44595c4fa4486c6b1ddb957a63fe04f8e95c021bcbe4a` | vertical cutoff grid (Smart and Shea) |
| `CUTOFFS/WGRC1965.1X1` | 445285 | `fa42057249a5f26f3cb1cac07e59e0f17b5bfa5cfc8b2a2d5edeb6891417dd4e` | vertical cutoff grid (Smart and Shea) |
| `SHOWERS/Alshower.dat` | 2499032 | `6dcf586b34be946a7d46741c87157b7b00997076f4f2de0e915de7962647bdfe` | MCNPX shower response table |
| `SHOWERS/Arshower.dat` | 2499032 | `fb3a0600c1cc16e3f92b8933f6de9bcd6333e942927fe472678affe566aa3260` | MCNPX shower response table |
| `SHOWERS/B_shower.dat` | 2499032 | `347ea61beffd498aebe87952ab98a9c569756872d111ad8b12b2251f15ecaa68` | MCNPX shower response table |
| `SHOWERS/Beshower.dat` | 2499032 | `99ecef544674c401eba9f54dd06e0690dc9396898195ee0f46a56ea3d490cd27` | MCNPX shower response table |
| `SHOWERS/C_shower.dat` | 2499032 | `93a6ea38487b396c19799589bafb6b9bcf07d5e76b4f2d84bfbbbcf39ab86f9e` | MCNPX shower response table |
| `SHOWERS/Cashower.dat` | 2499032 | `1bb97a9612bf15da3420bf88f5d2c6ed9d4f00cfc93999a051ffbda459daf798` | MCNPX shower response table |
| `SHOWERS/Clshower.dat` | 2499032 | `599e8af88c23fbf577b8da3150313b5e29f4cd95d3b104d18d9591b258d03f35` | MCNPX shower response table |
| `SHOWERS/Crshower.dat` | 2499032 | `fdb04ffe204bc5b913c5765a28badcb5e0cdba2cf89fc384dac9f15b8e89fadd` | MCNPX shower response table |
| `SHOWERS/F_shower.dat` | 2499032 | `2d85ccdeb78acd2140f336644e86f41c635f928cdedf3cb53d045afd6db14fc1` | MCNPX shower response table |
| `SHOWERS/Feshower.dat` | 2499032 | `04dd9bd5b2baff8daa5b5f524b7d7203773d9fce543a2b2f74ce134cb0e303d6` | MCNPX shower response table |
| `SHOWERS/H_shower.dat` | 2499032 | `6f244173e3298422a893daddfb6e03fe08470046d8d1c0a7a98fbdd9d5accdfa` | MCNPX shower response table |
| `SHOWERS/Heshower.dat` | 2499032 | `3ac19a6c9a9cacf5846dc783119f771594aa22d30b1d8b8f445de15233b3595c` | MCNPX shower response table |
| `SHOWERS/K_shower.dat` | 2499032 | `3e5b29f759bfd8ab39196060236685eca7afecfadcf491d3989bf29ad5d7494d` | MCNPX shower response table |
| `SHOWERS/Lishower.dat` | 2499032 | `204f74b0cc26fb1f0da1d54014cdac32ba77d09cddd2692a6690501fb2458a72` | MCNPX shower response table |
| `SHOWERS/Mgshower.dat` | 2499032 | `a7224cd44329fb7ec157c22718dde91a37f9e8a16b955340af7c7a08964bf54d` | MCNPX shower response table |
| `SHOWERS/Mnshower.dat` | 2499032 | `7bb4a11fa29d4583f358826ffc51776ee16c493f54ada3567e39e4d8e0aeea9d` | MCNPX shower response table |
| `SHOWERS/N_shower.dat` | 2499032 | `1a3f5dcae0a1fc1e98d52b1219652acd54f032030a8073d41153d3bbf6a5ec7d` | MCNPX shower response table |
| `SHOWERS/Nashower.dat` | 2499032 | `d9f16466c8476093634086ee2d32aaf92b74e53d94c0fbf7d33ec1cde697919e` | MCNPX shower response table |
| `SHOWERS/Neshower.dat` | 2499032 | `33c02aea0be2a8efa32fa37b6bce9f25454b4965a6361fa9bfbeabd6396e55b5` | MCNPX shower response table |
| `SHOWERS/O_shower.dat` | 2499032 | `d8881b3433cfed26d39b762ffc196edbf773392afee98379e9f933b60ca20b90` | MCNPX shower response table |
| `SHOWERS/P_shower.dat` | 2499032 | `75002272543838aa93f010298c28b36b24c67d15b12b4aec74cbb78e2e52c61f` | MCNPX shower response table |
| `SHOWERS/S_shower.dat` | 2499032 | `5ce6da92f391c004913a27282d8b53a1bffa1200b33380daedfe2c7af6608285` | MCNPX shower response table |
| `SHOWERS/Scshower.dat` | 2499032 | `65264f03f548fd17becaf0a3223ae8334f86458d4a76719b20ddbb7dbe619690` | MCNPX shower response table |
| `SHOWERS/Sishower.dat` | 2499032 | `2d04ec32c54e553a564fd9ee02a9e1da2b90d987a12c9b97baf77b67ab35cb58` | MCNPX shower response table |
| `SHOWERS/Tishower.dat` | 2499032 | `7a0e832bd8650cfe3f8589ee4460638d0bdbb1bf21a3a2949e3455ca9fb2e02c` | MCNPX shower response table |
| `SHOWERS/V_shower.dat` | 2499032 | `a1306e07a3d7fde1d9776d50626e6909416b13587a9be0dc3270a86ed4c0bec5` | MCNPX shower response table |
| `SHOWERS/nushower.dat` | 2499032 | `a16bfac6eadce67f107eea26407bd1c7f41e96184d4326e13872a07d277706ff` | MCNPX shower response table |

## 2. Derived tables (in `data/derived/`)

| file | made from | how |
|---|---|---|
| `iso_lis_model4.csv` | the program's `GCR_MODELS/ISO_GCR2.OUT` written during a run with the heliocentric potential set to 1 MV | inverted to U = 0 with the force-field equations of AM-21/4 (findings F-SPECTRUM); cross-checked against six other potentials |
| `ext_final_table.csv` | the program run twice at 377 depths with `EXT_FINAL = YES` and `NO!` (`calib/derive_ext_dense.py`) | difference, eight total quantities (findings F-EXT) |
| `ext_final_particles.csv` | same, per secondary particle 1-13 for FLUX, E103, E60, H*(10), WBD | difference (findings F-EXT) |
| `ext_final_table_model3.csv` | same, eight totals, with `GCR_MODEL = 3` | difference (findings F-BON14) |
| `bon14_flux_phi_table.npz` | the NASA BON2014 executable shipped in the package (`GCR_MODELS/BO14_lnx/BON2014`, April 2015) run for 49 months whose average φ spans 425–1404 MV | its `allflux.dat` (particles/(m² sr s MeV/n), Z = 1–28) per φ node; ln flux interpolated linearly in φ (findings F-BON14) |
| `bon14_phi_monthly.csv` | the same executable's `OUT/running_month_phi.dat` | copied; φ for a month = mean over its days of the linearly interpolated series |
| `usoskin2017_phi_monthly.csv` | the published monthly modulation potential φ (MV), `Phi_Table_2017.txt` from https://cosmicrays.oulu.fi/phi/ (University of Oulu), fetched 4 Dec 2026, 10:05 PM EST; 1951-02 to 2025-12 | copied as published, with the citation in the header; not program data |
| `data/feed/kp_feed.txt` (written on the server, not in the repo) | GFZ Potsdam Kp JSON service, https://kp.gfz.de/app/json/ (CC BY 4.0) | `tools/spaceweather_update.py`, daily; definitive + nowcast with status; the engine reads it only after 31 Jul 2026 (the program's KP_INDEX.TXT ends there) |
| `data/feed/forbush_feed.txt` (same) | Oulu NM hourly corrected count rate, https://cosmicrays.oulu.fi/webform/onlinequery.cgi | ratio to the calendar month's mean (provisional for the running month); disabled until Oulu's permission (OPENCARI_FEED_FORBUSH) |
| `solarmod_reconstructed.csv` | the file above and the program's `SOLARMOD/MV-DATES.L99` over 1958–1975 (`calib/derive_solarmod_1951.py`) | U = a φ² + b φ + c fitted on the overlap, applied to 1951–1957 with a per-month σ (19–44 MV); an estimate, labeled in every result (METHODS §1a, `calib/solarmod-1951-fit.md`) |

Neither derived table reproduces any text, table or formula of ISO 15390 or ISO 20785; the LIS is a numerical product of the FAA program.

## 3. Published sources used for the method

- Copeland, K. (2017). CARI-7A: Development and validation. Radiat. Prot. Dosim. 175(4), 419-431. doi:10.1093/rpd/ncw369 (copy shipped in the FAA package).
- Copeland, K. (2021). CARI-7 Documentation: Particle Spectra. DOT/FAA/AM-21/4. https://rosap.ntl.bts.gov/view/dot/57223
- Copeland, K. (2021). CARI-7 Documentation: Radiation Transport in the Atmosphere. DOT/FAA/AM-21/5. https://rosap.ntl.bts.gov/view/dot/57224
- Copeland, K. (2021). CARI Documentation: User's Guide. DOT/FAA/AM-21/6. https://rosap.ntl.bts.gov/view/dot/57225
- Copeland, K. (2018). CARI-7 Documentation: Geomagnetic Cutoff Rigidity Calculations and Tables for 1965-2010. DOT/FAA/AM-19/04. https://rosap.ntl.bts.gov/view/dot/57079
- Copeland, K. (2025). CARI-7: Software for Calculating Cosmic Radiation Flight Doses (presentation). DOT/FAA/AM-26/12. https://rosap.ntl.bts.gov/view/dot/89892
- Copeland, K. A. (2014). Cosmic ray particle fluences in the atmosphere resulting from primary cosmic ray heavy ions ... PhD thesis, Royal Military College of Canada. https://hdl.handle.net/11264/182
- Vincenty, T. (1975). Direct and inverse solutions of geodesics on the ellipsoid. Survey Review 23(176), 88-93 (the NOAA FORWARD/INVERSE method).
- Al Anid, H. et al. (2009). Radiat. Prot. Dosim. 136, 311-316 (storm correction); Dorman, L. et al. (2008) (apparent cutoff, via AM-19/04); Lantos, P. (2005). Radiat. Prot. Dosim. 117(4), 357-364 (Forbush factor); Gleeson and Axford (1967) (force field).

- O'Neill, P. M., Golge, S., Slaba, T. C. (2015). Badhwar–O'Neill 2014 Galactic Cosmic Ray Flux Model Description. NASA/TP-2015-218569. https://ntrs.nasa.gov/citations/20150003026 (public use permitted).
- Matthiä, D., Berger, T., Mrigakshi, A. I., Reitz, G. (2013). A ready-to-use galactic cosmic ray model. Adv. Space Res. 51(3), 329–338 (the ISO LIS parameters, used only to confirm the derived LIS).
- Usoskin, I. G., Gil, A., Kovaltsov, G. A., Mishev, A. L., Mikhailov, V. V. (2017). Heliospheric modulation of cosmic rays during the neutron monitor era: Calibration using PAMELA data for 2006–2010. J. Geophys. Res. Space Phys. 122, 3875–3887. doi:10.1002/2016JA023819. Data: `Phi_Table_2017.txt`, https://cosmicrays.oulu.fi/phi/ ("continuously updated"; the page states no license and asks only that the dataset be cited with the paper; written permission for use in a commercial product has been requested, see below). Vos, E. E., Potgieter, M. S. (2015). Astrophys. J. 815, 119, doi:10.1088/0004-637X/815/2/119 (the LIS that series refers to; not used by the engine).
- Matzka, J., Stolle, C., Yamazaki, Y., Bronkalla, O., Morschhauser, A. (2021). The geomagnetic Kp index and derived indices of geomagnetic activity. Space Weather 19, e2020SW002641, doi:10.1029/2020SW002641; data publication doi:10.5880/Kp.0001. GFZ Helmholtz Centre for Geosciences, https://kp.gfz.de/en/data, license CC BY 4.0 (stated in the file headers and the JSON `meta`). Retrieved 4 Dec 2026, 9:05 PM EST (`Kp_ap_since_1932.txt`, for the validation) and daily by the feed script.
- Oulu neutron monitor, Sodankylä Geophysical Observatory, University of Oulu, https://cosmicrays.oulu.fi (online query, hourly pressure-corrected count rate, efficiency-normalized series since 1964). Terms (https://cosmicrays.oulu.fi/readme.html, read 4 Dec 2026): "intended strictly for research/educational purposes and public non-commercial services; in a case of commercial use, please contact the station manager"; users acknowledge the web site and the Sodankylä Geophysical Observatory. Retrieved 4 Dec 2026, 9:10–9:20 PM EST (1964–2026, one request per year) for the validation only; the live feed stays off: commercial-use permission was requested and is assumed not granted (Carlos, 6 Dec 2026).
- Bartol Research Institute neutron monitors (McMurdo, Newark, South Pole, Thule), University of Delaware, supported by the National Science Foundation. Yearly files `bri1957.txt`–`bri2012.txt` from NOAA NCEI, https://www.ngdc.noaa.gov/stp/space-weather/interplanetary-data/cosmic-rays/bartol-neutron-monitor/, retrieved 4 Dec 2026, 9:12 PM EST. Conditions in each file's header: acknowledge the NSF grant in any published use, send a copy of papers to the institute, pass the conditions on when sharing. Validation only (the institute's own files for 2013–2017 are behind an FTP server that no longer answers; nothing checked is published after that).
- Lantos, P. (2005). Radiat. Prot. Dosim. 117(4), 357–364 (the Forbush factor as the neutron-monitor ratio).
- Das, T. (2008). Computer subroutine TDSpline (the Numerical Recipes cubic spline the thesis cites for CARI-7).

Copies of the FAA reports, the thesis and the NASA TP are in `refs/` (public documents).

### License note on the Usoskin et al. (2017) series

The Oulu page gives no license text; its only condition is to cite the paper, which the data file, this file and METHODS §1a do. The series is used only to estimate seven years of a single scalar input (the potential), through our own calibration, and the published values are not redistributed in any output of the engine. The series is used under its only stated term (cite the paper); a courtesy request to its author was sent and no answer is assumed (Carlos, 6 Dec 2026). If an answer ever forbids commercial use, the answer forbids commercial use, delete `usoskin2017_phi_monthly.csv` and `solarmod_reconstructed.csv` (the engine then refuses dates before 1958 with the same clear error) and, if 1951–1957 are still wanted, fit the package's own sunspot table (the one GCR model 1 reads) against the overlap years instead, reporting its residuals the same way.
