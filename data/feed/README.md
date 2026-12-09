Feed folder (default OPENCARI_FEED_DIR): tools/spaceweather_update.py writes kp_feed.txt, forbush_feed.txt,
feed_status.json and its raw caches here. Nothing in it is part of the package; the engine reads the program's
own files first and these only for later dates (METHODS §1b). On the server the folder is ~/opencari-feed/.

tools/openfeed_update.py (run after spaceweather_update.py) writes potential_feed.txt, forbush_open_feed.txt,
open_status.json and openfeed_cache/ here: the monthly potential and hourly Forbush factor rebuilt from open data
(Apatity neutron monitor through NMDB, Mawson neutron monitor, ACE, GOES) for months after the program's data (METHODS section 1c). Needs numpy; the
ACE/GOES fallback also needs pyhdf and netCDF4 (without them, months neither monitor covers are left out).
