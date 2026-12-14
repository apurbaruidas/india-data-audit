#!/usr/bin/env python3
"""Inventory of broadband seismic stations in the Indian plate region that are
archived at FDSN data centres, with each network's access status.

Run on a machine with internet (e.g. wave1):
    python3 india_open_stations.py            # Indian plate box
    python3 india_open_stations.py --south    # South India box only

Uses only the Python standard library. Writes:
    india_stations.csv   one row per station (network, station, lat, lon,
                         start, end, data centre, restricted status)
    india_networks.csv   one row per network with station counts and status

How it works:
 1. The IRIS federated catalog (fedcatalog) lists every BH?/HH? channel in the
    box across all FDSN data centres, and says which centre holds each one.
 2. For each network it then asks that centre's station service for
    StationXML and reads the restrictedStatus attribute ("open", "closed",
    "partial"); a missing attribute is reported as "unknown" (usually open).
"""
import csv
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import defaultdict

BOX_PLATE = dict(minlat=5, maxlat=36, minlon=66, maxlon=98)   # Indian plate region
BOX_SOUTH = dict(minlat=8, maxlat=18, minlon=73, maxlon=84)   # South India
FED = "https://service.iris.edu/irisws/fedcatalog/1/query"


def get(url, params, timeout=300):
    q = url + "?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(q, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def fedcatalog(box):
    txt = get(FED, dict(**box, level="channel", channel="BH?,HH?",
                        format="text", includeoverlaps="false", nodata=404))
    rows, dc, stsvc = [], None, None
    for line in txt.splitlines():
        if line.startswith("DATACENTER="):
            dc = line.split("=", 1)[1].split(",")[0]
        elif line.startswith("STATIONSERVICE="):
            stsvc = line.split("=", 1)[1].strip()
        elif line and not line.startswith("#") and "|" in line:
            f = line.split("|")
            if len(f) < 17:
                continue
            rows.append(dict(net=f[0], sta=f[1], chan=f[3], lat=float(f[4]),
                             lon=float(f[5]), start=f[15][:10], end=f[16][:10] or "open",
                             datacenter=dc, stsvc=stsvc))
    return rows


def restricted(stsvc, net, box):
    """restrictedStatus per station (falls back to the network's)."""
    if not stsvc:
        return {}
    url = stsvc.rstrip("/") + "/query"
    try:
        xml = get(url, dict(**box, net=net, level="station"), timeout=120)
    except Exception as e:  # noqa: BLE001
        print(f"  {net}: station service failed ({e})", file=sys.stderr)
        return {}
    ns = {"s": "http://www.fdsn.org/xml/station/1"}
    out = {}
    for n in ET.fromstring(xml).findall("s:Network", ns):
        nst = n.get("restrictedStatus", "unknown")
        for s in n.findall("s:Station", ns):
            out[s.get("code")] = s.get("restrictedStatus", nst)
    return out


def main():
    box = BOX_SOUTH if "--south" in sys.argv else BOX_PLATE
    print("box:", box)
    chans = fedcatalog(box)
    print(f"{len(chans)} broadband channels")

    st = {}
    for c in chans:  # collapse channels to stations, keep widest time span
        k = (c["net"], c["sta"], c["start"][:4])
        s = st.setdefault(k, dict(c))
        s["start"] = min(s["start"], c["start"])
        s["end"] = "open" if "open" in (s["end"], c["end"]) else max(s["end"], c["end"])

    bynet = defaultdict(list)
    for s in st.values():
        bynet[(s["net"], s["stsvc"])].append(s)
    for (net, svc), ss in sorted(bynet.items()):
        r = restricted(svc, net, box)
        for s in ss:
            s["restricted"] = r.get(s["sta"], "unknown")
        print(f"  {net:3s} {len(ss):4d} stations  {ss[0]['datacenter']}")

    cols = ["net", "sta", "lat", "lon", "start", "end", "datacenter", "restricted"]
    with open("india_stations.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(sorted(st.values(), key=lambda s: (s["net"], s["sta"])))

    with open("india_networks.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["net", "datacenter", "n_stations", "first", "last",
                    "n_open", "n_closed", "n_unknown"])
        for (net, _), ss in sorted(bynet.items()):
            rs = [s["restricted"] for s in ss]
            w.writerow([net, ss[0]["datacenter"], len(ss),
                        min(s["start"] for s in ss),
                        "open" if any(s["end"] == "open" for s in ss) else max(s["end"] for s in ss),
                        rs.count("open"), rs.count("closed"), rs.count("unknown")])
    print("wrote india_stations.csv and india_networks.csv")


if __name__ == "__main__":
    main()
