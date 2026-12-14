#!/usr/bin/env python3
"""Fill gaps left by 01_download.py: fetch missing station-days directly from the
data centre that holds each network, a few requests in parallel, and keep every file
(no 'sanitize' step).

Why: on Night 1 the MassDownloader run got the 1A waveforms from EIDA, then failed to
get their StationXML (EIDA errors) and, with sanitize=True, deleted ~3000 day files.
StationXML for 1A was then fetched directly from GEOFON (see NIGHT1_REPORT.md).

Run:  nohup python3 01b_fetch_missing.py --threads 6 > $ANAT_ROOT/logs/01b.log 2>&1 &
"""
import argparse
import os
import time
from concurrent.futures import ThreadPoolExecutor

from obspy import UTCDateTime, read_inventory
from obspy.clients.fdsn import Client

import config as C

CENTRE = {"1A": "GEOFON", "GE": "GEOFON", "II": "IRIS"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=6)
    a = ap.parse_args()
    t0, t1 = UTCDateTime(C.T_START), UTCDateTime(C.T_END)
    days = [t0 + 86400 * i for i in range(int((t1 - t0) / 86400))]
    jobs = []
    for net, sta_pat, cha in C.SELECTION:
        xmls = [f for f in os.listdir(C.STAXML) if f.startswith(net + ".")]
        stas = sorted(f.split(".")[1] for f in xmls if sta_pat in ("*", f.split(".")[1]))
        for sta in stas:
            inv = read_inventory(os.path.join(C.STAXML, f"{net}.{sta}.xml"))
            locs = sorted({ch.location_code for n in inv for s in n for ch in s if ch.code == cha}) or [""]
            for d in days:
                if not inv.select(channel=cha, time=d + 43200):
                    continue
                for loc in locs:
                    fn = os.path.join(C.RAW, f"{net}.{sta}.{loc}.{cha}__{d.strftime('%Y%m%dT%H%M%SZ')}"
                                             f"__{(d + 86400).strftime('%Y%m%dT%H%M%SZ')}.mseed")
                    if not os.path.exists(fn):
                        jobs.append((net, sta, loc, cha, d, fn))
    print(f"{len(jobs)} station-days to fetch", flush=True)
    clients = {}

    def one(j):
        net, sta, loc, cha, d, fn = j
        name = CENTRE.get(net, "GEOFON")
        for attempt in range(3):
            try:
                c = clients.setdefault((name, os.getpid(), attempt), Client(name, timeout=120))
                st = c.get_waveforms(net, sta, loc, cha, d, d + 86400)
                tmp = fn + ".part"
                st.write(tmp, format="MSEED")
                os.replace(tmp, fn)
                return "ok"
            except Exception as e:
                msg = str(e).splitlines()[0][:80]
                if "No data" in msg or "204" in msg:
                    return "nodata"
                time.sleep(5 * (attempt + 1))
        print(f"  FAILED {net}.{sta} {d.date}: {msg}", flush=True)
        return "fail"

    cnt = {}
    with ThreadPoolExecutor(a.threads) as ex:
        for i, r in enumerate(ex.map(one, jobs), 1):
            cnt[r] = cnt.get(r, 0) + 1
            if i % 100 == 0:
                print(f"{time.strftime('%H:%M:%S')} {i}/{len(jobs)} {cnt}", flush=True)
    print("done", cnt, flush=True)


if __name__ == "__main__":
    main()
