Feed folder (default OPENCARI_FEED_DIR): tools/spaceweather_update.py writes kp_feed.txt, forbush_feed.txt,
feed_status.json and its raw caches here. Nothing in it is part of the package; the engine reads the program's
own files first and these only for later dates (METHODS §1b). On the server the folder is ~/opencari-feed/.
