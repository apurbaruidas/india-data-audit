#!/usr/bin/env python3
"""Inventory of broadband seismic stations in the Indian plate region that are
archived at FDSN data centres, with each network's access status.

Run on a machine with internet (e.g. wave1), from the data/ folder:
    python3 ../scripts/india_open_stations.py            # Indian plate box
    python3 ../scripts/india_open_stations.py --south    # South India box only

Uses only the Python standard library. Writes:
    india_stations.csv   one row per station: network (+ its start year, which
                         tells apart temporary networks that share a code),
                         station, lat, lon, start, end, data centre, access,
                         region tag
    india_networks.csv   one row per network with station counts by region
                         and access

How it works:
 1. The IRIS federated catalog (fedcatalog) lists every BH?/HH? channel in the
    box across all FDSN data centres, and says which centre holds each one.
 2. For each network and data centre it asks that centre's station service for
    StationXML: the network's description, start/end, and restrictedStatus
    ("open", "closed", "partial"; missing = "unknown", usually open).

Region tags (rough boxes, not borders):
    south_india  8-18N, 73-84E
    peninsula    8-24N, 68-89E   (shield south of the Ganga plain)
    other        everything else in the box (Himalaya, Tibet, Myanmar, ...)
"""
import csv
import sys
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict

BOX_PLATE = dict(minlat=5, maxlat=36, minlon=66, maxlon=98)
BOX_SOUTH = dict(minlat=8, maxlat=18, minlon=73, maxlon=84)
FED = "https://service.iris.edu/irisws/fedcatalog/1/query"
NS = {"s": "http://www.fdsn.org/xml/station/1"}


def get(url, params, timeout=300):
    q = url + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(q, headers={"User-Agent": "india-data-audit/0.2"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8", "replace")


def region(lat, lon):
    if 8 <= lat <= 18 and 73 <= lon <= 84:
        return "south_india"
    if 8 <= lat <= 24 and 68 <= lon <= 89:
        return "peninsula"
    return "other"


def fedcatalog(box):
    """Channels with coordinates and the data centre that holds them."""
    common = dict(**box, level="channel", channel="BH?,HH?",
                  includeoverlaps="false", nodata=404)
    # 'request' format carries the DATACENTER/STATIONSERVICE blocks;
    # 'text' format carries coordinates. Join them on net.sta.
    where = {}
    dc = svc = None
    for line in get(FED, dict(common, format="request")).splitlines():
        s = line.strip().lstrip("#").strip()
        if s.startswith("DATACENTER="):
            dc, svc = s.split("=", 1)[1].split(",")[0], None
        elif s.startswith("STATIONSERVICE="):
            svc = s.split("=", 1)[1].strip()
        elif s and "=" not in s:
            f = s.split()
            if len(f) >= 2:
                where[(f[0], f[1])] = (dc, svc)
    rows = []
    for line in get(FED, dict(common, format="text")).splitlines():
        if not line or line.startswith("#") or "|" not in line:
            continue
        f = line.split("|")
        if len(f) < 17:
            continue
        d, sv = where.get((f[0], f[1]), (None, None))
        rows.append(dict(net=f[0], sta=f[1], lat=float(f[4]), lon=float(f[5]),
                         start=f[15][:10], end=f[16][:10] or "open",
                         datacenter=d, stsvc=sv))
    return rows


def network_info(stsvc, net, box):
    """{station: (net_start_year, net_description, restrictedStatus)}"""
    if not stsvc:
        return {}
    try:
        xml = get(stsvc.rstrip("/") + "/query", dict(**box, net=net, level="station"),
                  timeout=120)
    except Exception as e:  # noqa: BLE001
        print(f"  {net}: station service failed ({e})", file=sys.stderr)
        return {}
    if not xml.strip():  # HTTP 204: the centre has no metadata for this query
        print(f"  {net}: no StationXML from {stsvc}", file=sys.stderr)
        return {}
    try:
        root = ET.fromstring(xml)
    except ET.ParseError as e:
        print(f"  {net}: unreadable StationXML from {stsvc} ({e})", file=sys.stderr)
        return {}
    out = {}
    for n in root.findall("s:Network", NS):
        yr = (n.get("startDate") or "")[:4]
        desc = (n.findtext("s:Description", "", NS) or "").strip()
        nst = n.get("restrictedStatus", "unknown")
        for s in n.findall("s:Station", NS):
            out[(s.get("code"), (s.get("startDate") or "")[:4])] = (
                yr, desc, s.get("restrictedStatus", nst))
            out.setdefault((s.get("code"), None), (yr, desc, s.get("restrictedStatus", nst)))
    return out


def main():
    box = BOX_SOUTH if "--south" in sys.argv else BOX_PLATE
    print("box:", box)
    chans = fedcatalog(box)
    print(f"{len(chans)} broadband channels")

    st = {}
    for c in chans:  # collapse channels to stations (one row per station epoch year)
        k = (c["net"], c["sta"], c["start"][:4])
        s = st.setdefault(k, dict(c))
        s["start"] = min(s["start"], c["start"])
        s["end"] = "open" if "open" in (s["end"], c["end"]) else max(s["end"], c["end"])

    groups = defaultdict(list)
    for s in st.values():
        groups[(s["net"], s["stsvc"])].append(s)
    for (net, svc), ss in sorted(groups.items(), key=lambda kv: kv[0][0]):
        info = network_info(svc, net, box)
        for s in ss:
            yr, desc, r = info.get((s["sta"], s["start"][:4]),
                                   info.get((s["sta"], None), ("", "", "unknown")))
            s.update(net_year=yr, net_desc=desc, access=r,
                     region=region(s["lat"], s["lon"]))

    stations = sorted(st.values(), key=lambda s: (s["net"], s["net_year"], s["sta"]))
    cols = ["net", "net_year", "sta", "lat", "lon", "start", "end",
            "datacenter", "access", "region", "net_desc"]
    with open("india_stations.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(stations)

    nets = defaultdict(list)
    for s in stations:
        nets[(s["net"], s["net_year"])].append(s)
    with open("india_networks.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["net", "net_year", "description", "datacenter", "n_stations",
                    "n_south_india", "n_peninsula", "first", "last", "access"])
        for (net, yr), ss in sorted(nets.items()):
            reg = Counter(s["region"] for s in ss)
            acc = Counter(s["access"] for s in ss)
            w.writerow([net, yr, ss[0]["net_desc"][:60], ss[0]["datacenter"], len(ss),
                        reg["south_india"], reg["peninsula"],
                        min(s["start"] for s in ss),
                        "open" if any(s["end"] == "open" for s in ss) else max(s["end"] for s in ss),
                        ";".join(f"{k}:{v}" for k, v in acc.items())])

    reg = Counter(s["region"] for s in stations)
    acc = Counter((s["region"], s["access"]) for s in stations)
    print(f"\n{len(stations)} stations: south_india {reg['south_india']}, "
          f"peninsula {reg['peninsula']}, other {reg['other']}")
    for r in ("south_india", "peninsula"):
        print(f"  {r}: " + ", ".join(f"{a} {n}" for (rr, a), n in acc.items() if rr == r))
    print("\nNetworks with stations in the peninsula (incl. South India):")
    for (net, yr), ss in sorted(nets.items()):
        n = sum(s["region"] != "other" for s in ss)
        if n:
            print(f"  {net} {yr or '????'}  {n:3d}  {ss[0]['access']:8s} "
                  f"{ss[0]['datacenter']}  {ss[0]['net_desc'][:50]}")
    print("\nwrote india_stations.csv and india_networks.csv")


if __name__ == "__main__":
    main()
