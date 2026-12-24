# OpenCARI public API

Base URL: `https://opencari.org/v1`. Full documentation, a calculator and key sign-up: https://opencari.org.
Every request but `/health` and `/options` needs `Authorization: Bearer <key>`. JSON in, JSON out. CORS is open.

Model estimates, not measurements; not a dosimeter. OpenCARI is an open, independent implementation of the FAA's CARI-7A model;
it is not an FAA product and is not endorsed by the FAA. Every answer carries `engine`, `notice` and,
where they apply, `warnings`; `/options` lists the credits a user must show.

## Defaults are the most accurate settings

| Setting | Default | Other values |
|---|---|---|
| `quantity` | `E103` (ICRP 103 effective dose) | `E60`, `H10` (ambient dose equivalent), `WBD`, `DSI5`, `DSI3`, `N64`, `FLUX` |
| `particle` | `0` (all) | `1`..`37` (neutrons, photons, ... iron) |
| `field` | `current` (cutoff grids of today's field, IGRF-14) | `2010` (the FAA program's grids, held at 2010; matches CARI-7A 4.2.0) |
| storms | the hour's Kp and Forbush factor when `day` and `ut_hour` are given | `kp`, `forbush`, `rv` overrides, for studies |
| solar potential | the FAA table through its last month, then the open estimate (Apatity NM via NMDB, then Mawson, then ACE/GOES), labeled with a sigma | none |

## Endpoints

- `GET /health`: engine version, last month of the FAA table, last month of the open estimate.
- `GET /options`: every option, its default, the limits and the credits.
- `POST /point`: `{lat, lon, alt_ft | alt_km | depth, year, month, day?, ut_hour?, quantity?, particle?, field?, detail?}`
  → `{value, unit, quantity, source, potential_source, cutoff_source, warnings, engine, notice}` (rate in µSv/h for doses).
- `POST /points`: `{points: [...]}`, up to 1000 → `{results: [...]}` (a bad point gives an `error` in its slot).
- `POST /flight`: `{waypoints: [{lat, lon, alt_ft, t_min}, ...], year, month, day?, ut_hour?, quantity?, field?, steps?}`
  (2 to 5000 waypoints, `t_min` from takeoff, increasing) → total dose and, with `steps`, the minute-by-minute rates.
- `GET /usage`: today's units used and the daily quota for the key.

Errors come back as `{"error": "..."}` with the HTTP status below; in `/points`, a bad point gives `{"error": "..."}`
in a separate slot and the rest are answered.

## Credits

Software that shows OpenCARI's numbers must show the credits that `GET /options` lists (`credits`): OpenCARI and its
DOI, the GFZ Kp index, the Apatity NM station and NMDB (NMDB's acknowledgment word for word), the Mawson monitor,
ACE and GOES, IGRF-14, and Usoskin et al. (2017) for 1951 to 1957. The answers are model estimates (`notice`).

## Getting a key

Sign up at https://opencari.org/signup: confirm your email, accept the terms, and the key is shown once. Manage your keys
(add, revoke, see the use) at https://opencari.org/account. Keys run the same engine as this package; you can also
run the API yourself (see Keys below).

## Limits

5 requests a second per key (bursts of 20). Daily quota per key, 2000 units by default: a point is 1 unit, a flight
is 1 per started hour of flight time. Over the quota: HTTP 429 until 00:00 UTC. Errors: 400 bad input, 401 no or
bad key, 413 too large, 429 rate or quota.

## Keys (admin)

Keys are stored hashed in `~/opencari/keys.json` on the server; the admin token is in `~/.opencari-admin`
(mode 600, never printed). With `Authorization: Bearer <admin token>`:
`POST /admin/keys {name, email, daily?, note?}` → `{id, key}` (the key is shown once);
`GET /admin/keys` → the keys without their hashes, with today's use; `POST /admin/keys/revoke {id}`.

## Example

```
curl -s -H "Authorization: Bearer $OPENCARI_KEY" -H "Content-Type: application/json" \
  -d '{"lat":60,"lon":-30,"alt_ft":37000,"year":2024,"month":6,"day":15,"ut_hour":12}' \
  https://opencari.org/v1/point
```

## Running it

`python3 -m opencari.public_api` (port 8791; `OPENCARI_KEYS`, `OPENCARI_ADMIN_FILE`, `OPENCARI_DATA`, `OPENCARI_FEED_DIR`).
Unit: `deploy/opencari-api.service`; Caddy route: `deploy/Caddyfile.snippet`. Tests: `tests/test_public_api.py`.
