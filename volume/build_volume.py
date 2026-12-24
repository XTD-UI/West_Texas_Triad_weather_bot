#!/usr/bin/env python3
"""HRRR volume builder for the WeatherBot page (GitHub Actions lane).

Fetches HRRR analysis (f00) pressure-level records from NOAA AWS Open Data
(noaa-hrrr-bdp-pds) via .idx + HTTP byte-range, decodes with eccodes, and
writes data/volume-latest.json (schema uniserve-volume/1): 19 stations x
7 levels (850..200 hPa), TMP/UGRD/VGRD, nearest grid point, no interpolation.
Model air, labeled "HRRR analysis (model)" — not observations.

Discipline: idx date string verified against intended cycle before decode
(wrong-year guard, 2026-12-09). Holes are named in the JSON, never filled.
On failure the script exits nonzero and writes nothing, so the page keeps
showing the last good volume with its age/STALE badge — silence over stale.
"""
import json, math, os, sys, urllib.request
from datetime import datetime, timedelta, timezone

import eccodes
from pyproj import Proj

STATIONS = [  # id, city, lat, lon — WeatherBot mesh order
    ("KROW","Roswell",33.31,-104.51),("KCVS","Clovis",34.38,-103.32),
    ("KPPA","Pampa",35.61,-101.00),("KAMA","Amarillo",35.22,-101.72),
    ("KCNM","Carlsbad",32.34,-104.26),("KHOB","Hobbs",32.68,-103.22),
    ("KINK","Wink",31.78,-103.20),("KPVW","Plainview",34.17,-101.72),
    ("KCDS","Childress",34.43,-100.28),("KLBB","Lubbock",33.67,-101.82),
    ("KLLN","Levelland",33.55,-102.37),("KLUV","Lamesa",32.76,-101.92),
    ("KSNK","Snyder",32.69,-100.95),("KBPG","Big Spring",32.20,-101.52),
    ("KDYS","Abilene",32.42,-99.86),("KSJT","San Angelo",31.35,-100.49),
    ("KMAF","Midland",31.95,-102.21),("KPEQ","Pecos",31.38,-103.51),
    ("KFST","Fort Stockton",30.91,-102.92),
]
LEVELS = [850,700,500,400,300,250,200]
VARS = ["TMP","UGRD","VGRD"]
SOURCE = "HRRR analysis (model)"
TEMP_RANGE = {850:(-30,45),700:(-35,35),500:(-50,20),400:(-60,5),
              300:(-75,-5),250:(-80,-15),200:(-85,-25)}
WIND_MAX = 120.0
MIN_CELLS = 120  # below this, fail rather than publish a mostly-hole volume
NI, NJ, DX = 1799, 1059, 3000.0
PROJ = Proj(proj="lcc", lat_1=38.5, lat_2=38.5, lat_0=38.5, lon_0=-97.5,
            a=6371229, b=6371229)
X0, Y0 = PROJ(-122.719528, 21.138)
OUT = os.environ.get("VOLUME_OUT", "data/volume-latest.json")

def fetch(url, range_header=None):
    req = urllib.request.Request(url)
    if range_header: req.add_header("Range", range_header)
    with urllib.request.urlopen(req, timeout=120) as r: return r.read()

def parse_idx(b):
    recs=[]
    for line in b.decode().splitlines():
        p=line.split(":")
        if len(p)>=6: recs.append({"off":int(p[1]),"date":p[2],"var":p[3],"lev":p[4]})
    for i,r in enumerate(recs):
        r["end"]=recs[i+1]["off"]-1 if i+1<len(recs) else None
    return recs

def candidates(now):
    """Most recent 00Z/12Z cycles first, allowing ~1h publication lag."""
    t = now - timedelta(hours=1)
    base = t.replace(hour=12 if t.hour>=12 else 0, minute=0, second=0, microsecond=0)
    return [base - timedelta(hours=12*i) for i in range(4)]

def pick_cycle(now):
    for cyc in candidates(now):
        compact, hh = cyc.strftime("%Y%m%d"), cyc.strftime("%H")
        base=(f"https://noaa-hrrr-bdp-pds.s3.amazonaws.com/hrrr.{compact}"
              f"/conus/hrrr.t{hh}z.wrfprsf00.grib2")
        try: idx=fetch(base+".idx")
        except Exception as e:
            print(f"{compact} {hh}Z: idx fetch failed ({e})"); continue
        recs=parse_idx(idx)
        if {r["date"] for r in recs} != {f"d={compact}{hh}"}:
            print(f"{compact} {hh}Z: idx date guard FAILED; skipping"); continue
        have={(r["var"],r["lev"]) for r in recs}
        need={(v,f"{l} mb") for v in VARS for l in LEVELS}
        if need-have:
            print(f"{compact} {hh}Z: {len(need-have)} records missing; earlier cycle"); continue
        print(f"{compact} {hh}Z: idx complete, date verified")
        return cyc, base, recs
    raise SystemExit("no complete HRRR cycle found; writing nothing")

def decode(blob):
    gid=eccodes.codes_new_from_message(blob)
    ni=eccodes.codes_get(gid,"Ni"); nj=eccodes.codes_get(gid,"Nj")
    si=eccodes.codes_get(gid,"iScansNegatively"); sj=eccodes.codes_get(gid,"jScansPositively")
    vals=list(eccodes.codes_get_values(gid)); eccodes.codes_release(gid)
    assert (ni,nj)==(NI,NJ) and si==0 and sj==1, f"grid {ni}x{nj} scan {si}/{sj}"
    return vals

def main():
    now=datetime.now(timezone.utc)
    cyc,base,recs=pick_cycle(now)
    by={(r["var"],r["lev"]):r for r in recs}
    fields,holes={},[]
    for lev in LEVELS:
        for var in VARS:
            r=by[(var,f"{lev} mb")]
            rng=f"bytes={r['off']}-{r['end']}" if r["end"] is not None else f"bytes={r['off']}-"
            try: fields[(var,lev)]=decode(fetch(base,rng))
            except Exception as e:
                fields[(var,lev)]=None; holes.append(f"{var} {lev} hPa: {e}")
    cells,filled=[],0
    for sid,city,lat,lon in STATIONS:
        x,y=PROJ(lon,lat); i=int(round((x-X0)/DX)); j=int(round((y-Y0)/DX))
        for lev in LEVELS:
            T,U,V=(fields[("TMP",lev)],fields[("UGRD",lev)],fields[("VGRD",lev)])
            if T is None or U is None or V is None:
                cells.append({"station":sid,"level_hpa":lev,"hole":True}); continue
            k=j*NI+i; temp_c=float(T[k])-273.15; u,v=float(U[k]),float(V[k])
            wind=math.hypot(u,v); wdir=math.degrees(math.atan2(-u,-v))%360.0
            lo,hi=TEMP_RANGE[lev]
            if not (lo<=temp_c<=hi) or not (0<=wind<=WIND_MAX):
                cells.append({"station":sid,"level_hpa":lev,"hole":True})
                holes.append(f"{sid} {lev} hPa: implausible temp {temp_c:.1f}C wind {wind:.1f}m/s")
                continue
            cells.append({"station":sid,"level_hpa":lev,
                          "temp_c":round(temp_c,1),"wind_ms":round(wind,1),
                          "wind_dir_deg":round(wdir)})
            filled+=1
    total=len(STATIONS)*len(LEVELS)
    if filled<MIN_CELLS:
        raise SystemExit(f"only {filled}/{total} cells; refusing to publish")
    doc={"schema":"uniserve-volume/1",
         "cycle_utc":cyc.strftime("%Y-%m-%dT%H:00Z"),
         "generated_utc":now.strftime("%Y-%m-%dT%H:%M:%SZ"),
         "source":SOURCE,
         "stations":[{"id":s,"city":c} for s,c,_,_ in STATIONS],
         "levels_hpa":[200,250,300,400,500,700,850],
         "cells":cells,"cells_filled":filled,"cells_total":total,"holes":holes}
    os.makedirs(os.path.dirname(OUT) or ".",exist_ok=True)
    tmp=OUT+".tmp"
    with open(tmp,"w") as f: json.dump(doc,f,indent=1)
    os.replace(tmp,OUT)
    print(json.dumps({"cycle_utc":doc["cycle_utc"],"cells_filled":filled,
                      "cells_total":total,"holes":holes,"out":OUT}))

if __name__=="__main__": main()
