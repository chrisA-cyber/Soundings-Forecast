# Soundings forecast

This feed contains a reduced global grid derived from [NOAA/NCEP GFS and GFS-Wave](https://registry.opendata.aws/noaa-gfs-bdp-pds/). The data are modified for a game. NOAA has no affiliation with this project and does not endorse it. **Never use this feed for navigation or safety decisions.**

The scheduled workflow checks for complete model runs at 05:17, 11:17, 17:17 and 23:17 UTC. It reads public byte ranges from NOAA on AWS, validates the fields and verifies the compressed file before publishing. A failed run leaves the previous forecast intact. To retry, run **Refresh NOAA forecast** manually on `main`.

The client downloads `latest.sndwx` from GitHub only when the player opts in. Both the map and the sailing option use the same file for all locations. The download sends no boat coordinates, account ID or game progress. GitHub receives the ordinary connection information, including the IP address.

## Data format

The 16-byte header holds the eight bytes `SNDWX01\0`, the model run's Unix time in seconds and the CRC32 of the first 12 bytes followed by the compressed payload. Both integers are unsigned little-endian. Inflate the zlib stream to 25 × 6 × 181 × 360 unsigned bytes. The first time step is absolute. Add each later step to its predecessor modulo 256.

Forecast times run from 0 to 144 hours in six-hour steps. The extra day leaves a five-day preview as each run ages. Latitude decreases from 90° to −90°, longitude increases from 0° to 359°. Each time contains six whole planes in this order.

| Plane | Interpretation of byte b |
| --- | --- |
| Eastward 10 m wind | (b − 128) / 2 m/s |
| Northward 10 m wind | (b − 128) / 2 m/s |
| Mean sea level pressure | b + 850 hPa |
| Precipitation intensity | r = b / 255, equivalent to (3 + 65r)r mm/h |
| Significant wave height | b / 10 m, with 255 marking unavailable cells |
| Total cloud cover | b / 255 |
