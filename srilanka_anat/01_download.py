#!/usr/bin/env python3
"""Download day-long continuous vertical-component data + StationXML for the
Sri Lanka array, from whichever FDSN data centre holds them.

Run (long; use nohup or tmux):
    nohup python3 01_download.py > logs/01_download.log 2>&1 &

Resumable: ObsPy's MassDownloader skips files that already exist.
At the end it prints a per-station day count and writes
    reports/download_summary.csv
"""
import csv
import glob
import os
from collections import Counter

from obspy import UTCDateTime
from obspy.clients.fdsn.mass_downloader import (MassDownloader, Restrictions,
                                                RectangularDomain)

import config as C


def main():
    os.makedirs(C.RAW, exist_ok=True)
    os.makedirs(C.STAXML, exist_ok=True)
    os.makedirs(C.REPORT, exist_ok=True)
    domain = RectangularDomain(**C.DL_BOX)

    for net, sta, cha in C.SELECTION:
        print(f"=== {net}.{sta}.{cha}  {C.T_START} -> {C.T_END}", flush=True)
        r = Restrictions(
            starttime=UTCDateTime(C.T_START), endtime=UTCDateTime(C.T_END),
            chunklength_in_sec=86400, network=net, station=sta, location="*",
            channel=cha, reject_channels_with_gaps=False,
            minimum_length=0.5, minimum_interstation_distance_in_m=0,
            sanitize=False)  # Night 1: True deleted ~3000 1A day files when EIDA StationXML failed
        # providers=None -> all known FDSN providers (GFZ/GEOFON, IRIS, ...)
        mdl = MassDownloader(providers=None)
        mdl.download(
            domain, r,
            mseed_storage=os.path.join(
                C.RAW, "{network}.{station}.{location}.{channel}__"
                       "{starttime}__{endtime}.mseed"),
            stationxml_storage=os.path.join(C.STAXML, "{network}.{station}.xml"),
            threads_per_client=3)

    # summary
    days = Counter()
    for f in glob.glob(os.path.join(C.RAW, "*.mseed")):
        key = ".".join(os.path.basename(f).split("__")[0].split(".")[:2])
        days[key] += 1
    xmls = {os.path.basename(f)[:-4] for f in glob.glob(os.path.join(C.STAXML, "*.xml"))}
    out = os.path.join(C.REPORT, "download_summary.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["net_sta", "n_days", "has_stationxml"])
        for k in sorted(days):
            w.writerow([k, days[k], k in xmls])
    print(f"{len(days)} stations with data; summary -> {out}")
    for k in sorted(days):
        print(f"  {k:12s} {days[k]:4d} days  xml={k in xmls}")


if __name__ == "__main__":
    main()
