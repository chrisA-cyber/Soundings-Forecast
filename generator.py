"""Generate one complete worldwide forecast from NOAA GFS and GFS-Wave."""

import datetime as dt
import struct
import time
import urllib.error
import urllib.request
import zlib
from pathlib import Path

import numpy as np


ROOT = "https://noaa-gfs-bdp-pds.s3.amazonaws.com"
HOURS = range(0, 145, 6)
MAGIC = b"SNDWX01\0"
SHAPE = (len(HOURS), 6, 181, 360)


def fetch(url, bounds=None):
    headers = {"User-Agent": "Soundings-Forecast/1"}
    if bounds is not None:
        begin, end = bounds
        headers["Range"] = f"bytes={begin}-{end - 1}"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=headers), timeout=35) as response:
                if bounds is not None and (response.status != 206 or not
                        response.headers.get("Content-Range", "").startswith(f"bytes {begin}-{end - 1}/")):
                    raise ValueError("Incomplete range response")
                data = response.read(4_000_001)
                if len(data) > 4_000_000 or (bounds is not None and len(data) != end - begin):
                    raise ValueError("Unexpected field length")
                return data
        except (OSError, ValueError) as error:
            if attempt == 2 or getattr(error, "code", 0) in (403, 404):
                raise
            time.sleep(2 ** (attempt + 1))


def source(run, hour, waves=False):
    prefix = f"{ROOT}/gfs.{run:%Y%m%d/%H}"
    if waves:
        return f"{prefix}/wave/gridded/gfswave.t{run:%H}z.global.0p25.f{hour:03d}.grib2"
    return f"{prefix}/atmos/gfs.t{run:%H}z.pgrb2.1p00.f{hour:03d}"


def latest():
    now = dt.datetime.now(dt.timezone.utc)
    run = now.replace(hour=now.hour // 6 * 6, minute=0, second=0, microsecond=0)
    for age in range(3):
        candidate = run - dt.timedelta(hours=6 * age)
        try:
            for waves in (False, True):
                fetch(source(candidate, HOURS[-1], waves) + ".idx")
        except urllib.error.HTTPError as error:
            if error.code in (403, 404):
                continue
            raise
        return candidate
    raise RuntimeError("No recent complete NOAA cycle found")


def inventory(url, run, hour):
    records = [line.split(":") for line in fetch(url + ".idx").decode("ascii").splitlines()]
    time_code = "anl" if hour == 0 else f"{hour} hour fcst"
    # Do not accidentally substitute interval means for instantaneous rain.
    return {(row[3], row[4]): (int(row[1]), int(after[1]))
            for row, after in zip(records, records[1:])
            if row[2] == f"d={run:%Y%m%d%H}" and row[5] == time_code}


def unpack(data, run, hour):
    import eccodes

    message = eccodes.codes_new_from_message(data)
    try:
        def get(key):
            return eccodes.codes_get(message, key)

        if (get("dataDate") != int(run.strftime("%Y%m%d")) or get("dataTime") != run.hour * 100
                or get("endStep") != hour or get("gridType") != "regular_ll"
                or get("jPointsAreConsecutive") or get("iScansNegatively")
                or get("longitudeOfFirstGridPointInDegrees") != 0):
            raise ValueError("Unexpected NOAA time or grid")

        # Sample integer degrees. The wave grid need not reach both poles.
        n, m = get("Nj"), get("Ni")
        stride = round(1.0 / get("iDirectionIncrementInDegrees"))
        if m != 360 * stride or get("jDirectionIncrementInDegrees") * stride != 1.0:
            raise ValueError("Unexpected NOAA grid spacing")
        lat = get("latitudeOfFirstGridPointInDegrees")
        indices = np.rint((np.arange(90, -91, -1) - lat) * stride).astype(int)
        if not get("jScansPositively"):
            indices *= -1
        values = eccodes.codes_get_values(message).reshape(n, m)
        field = values[np.clip(indices, 0, n - 1), ::stride]
        field[(indices < 0) | (indices >= n)] = np.nan
        field[field == get("missingValue")] = np.nan
        return field
    finally:
        eccodes.codes_release(message)


def frame(run, hour):
    atmosphere = source(run, hour)
    waves = source(run, hour, True)
    atmos_idx = inventory(atmosphere, run, hour)
    wave_idx = inventory(waves, run, hour)

    def field(key, level):
        url, idx = (waves, wave_idx) if key == "HTSGW" else (atmosphere, atmos_idx)
        return unpack(fetch(url, idx[key, level]), run, hour)

    east = field("UGRD", "10 m above ground")
    north = field("VGRD", "10 m above ground")
    pressure = field("PRMSL", "mean sea level") / 100
    rain = np.clip(field("PRATE", "surface") * 3600, 0, 68)
    cloud = field("TCDC", "entire atmosphere")
    wave = field("HTSGW", "surface")
    if (not 950 < pressure.mean() < 1050 or not 0 <= cloud.mean() <= 100
            or not np.isfinite(wave).mean() > .35 or not 0 < np.nanmean(wave) < 12):
        raise ValueError(f"Inconsistent field values in f{hour:03d}")
    # Match SoundSky::RainFraction, the inverse of mm/hour = (3 + 65r)r.
    wet = 2 * rain / (3 + np.sqrt(9 + 260 * rain))
    layers = np.stack([128 + 2 * east, 128 + 2 * north, pressure - 850,
                       wet * 255, np.where(np.isfinite(wave), np.clip(wave * 10, 0, 254), 255),
                       cloud * 2.55])
    if not np.isfinite(layers).all():
        raise ValueError("Missing atmospheric values")
    return np.rint(layers).clip(0, 255).astype(np.uint8)


def encode(run, layers):
    if layers.shape != SHAPE or layers.dtype != np.uint8:
        raise ValueError("Incomplete forecast")
    delta = np.empty_like(layers)
    delta[0] = layers[0]
    np.subtract(layers[1:], layers[:-1], out=delta[1:])
    body = zlib.compress(delta.tobytes(), level=6)
    header = struct.pack("<8sI", MAGIC, int(run.timestamp()))
    return header + struct.pack("<I", zlib.crc32(body, zlib.crc32(header))) + body


def main():
    run = latest()
    print("Forecast cycle", run, flush=True)
    path = Path("latest.sndwx")
    if path.exists():
        existing = path.read_bytes()
        if (len(existing) > 16 and existing.startswith(MAGIC)
                and zlib.crc32(existing[16:], zlib.crc32(existing[:12])) == struct.unpack_from("<I", existing, 12)[0]
                and struct.unpack_from("<I", existing, 8)[0] >= int(run.timestamp())):
            print("Current forecast already published.")
            return
    layers = np.empty(SHAPE, dtype=np.uint8)
    for i, hour in enumerate(HOURS):
        print(f"Reading f{hour:03d}", flush=True)
        layers[i] = frame(run, hour)
    payload = encode(run, layers)
    decoded = np.frombuffer(zlib.decompress(payload[16:]), np.uint8).reshape(SHAPE)
    if not np.array_equal(decoded.cumsum(axis=0, dtype=np.uint8), layers):
        raise ValueError("Forecast failed its round trip")
    path.with_suffix(".tmp").write_bytes(payload)
    path.with_suffix(".tmp").replace(path)
    print(f"Published {len(payload):,} bytes through {run + dt.timedelta(hours=HOURS[-1])}")


if __name__ == "__main__":
    main()
