#!/usr/bin/env python3
"""Fetch the CDIP buoy spectra for the Columbia River case into a small file.

The three CDIP Datawell buoys of the case (179 Astoria Canyon, 162 Clatsop
Spit, 036 Grays Harbor) publish their spectra in deployment files of 0.3 to
1.5 GB, most of which is raw displacement data. This script reads only the
30-minute energy spectra of the storm window through OPeNDAP and writes them
to validation/data/columbia_river_cdip_2015-12.json, which is committed, so
that a validation run needs no access to the CDIP server. Run it again only
to check or renew that file.

CDIP asks users to acknowledge the source: "Data were furnished by the
Coastal Data Information Program (CDIP), Integrative Oceanography Division,
operated by the Scripps Institution of Oceanography, under the sponsorship
of the U.S. Army Corps of Engineers and the California Department of Parks
and Recreation."
"""

from __future__ import annotations

import datetime as dt
import json
import sys
from pathlib import Path

import netCDF4
import numpy as np

URL = "https://thredds.cdip.ucsd.edu/thredds/dodsC/cdip/archive/{buoy}p1/{buoy}p1_d{deployment:02d}.nc"
BUOYS = {"cdip179": ("179", 5), "cdip162": ("162", 7), "cdip036": ("036", 42)}
START = dt.datetime(2015, 12, 9, 9, tzinfo=dt.UTC)
END = dt.datetime(2015, 12, 12, 3, tzinfo=dt.UTC)
TARGET = Path(__file__).resolve().parents[1] / "data" / "columbia_river_cdip_2015-12.json"


def main() -> int:
    out = {"source": "CDIP THREDDS archive, read through OPeNDAP",
           "acknowledgement": __doc__.split('"')[1],
           "retrieved": dt.date.today().isoformat(),
           "window": [START.isoformat(), END.isoformat()],
           "time_note": "waveTime of CDIP: start of the 30-minute record, seconds since 1970 UTC",
           "buoys": {}}
    for name, (buoy, deployment) in BUOYS.items():
        url = URL.format(buoy=buoy, deployment=deployment)
        data = netCDF4.Dataset(url)
        time = np.asarray(data.variables["waveTime"][:], dtype=float)
        keep = np.nonzero((time >= START.timestamp()) & (time <= END.timestamp()))[0]
        flags = np.asarray(data.variables["waveFlagPrimary"][keep])
        energy = np.asarray(data.variables["waveEnergyDensity"][keep[0]:keep[-1] + 1, :], dtype=float)
        out["buoys"][name] = {
            "url": url,
            "latitude": float(data.variables["metaDeployLatitude"][0]),
            "longitude": float(data.variables["metaDeployLongitude"][0]),
            "depth": float(data.variables["metaWaterDepth"][0]),
            "frequency": [round(float(f), 6) for f in data.variables["waveFrequency"][:]],
            "records": [{"time": int(time[k]), "flag": int(flags[i]),
                         "energy": [float(f"{e:.6g}") for e in energy[k - keep[0]]]}
                        for i, k in enumerate(keep)],
        }
        print(f"{name}: {len(keep)} records from {url}")
    TARGET.parent.mkdir(parents=True, exist_ok=True)
    TARGET.write_text(json.dumps(out, separators=(",", ":")) + "\n", encoding="utf-8")
    print(f"written {TARGET}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
