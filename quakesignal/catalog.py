"""USGS FDSN GeoJSON catalog ingestion and descriptive statistics."""
from __future__ import annotations
from dataclasses import dataclass, asdict
from datetime import datetime, timezone, timedelta
import collections
import json
import math
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import Request, urlopen

USGS_URL="https://earthquake.usgs.gov/fdsnws/event/1/query"
MAX_BYTES=64*1024*1024
MAX_EVENTS=20_000

def finite(x,name,minimum=None,maximum=None):
    if type(x) not in (int,float) or not (-1e200<x<1e200):
        raise ValueError(f"{name} must be a finite number")
    if minimum is not None and x<minimum or maximum is not None and x>maximum:
        raise ValueError(f"{name} outside permitted range")
    return float(x)

def utc(value):
    if not isinstance(value,str):raise ValueError("UTC timestamp must be an ISO 8601 string")
    dt=datetime.fromisoformat(value.replace("Z","+00:00"))
    if dt.tzinfo is None:raise ValueError("Timestamp must include time zone (e.g. Z)")
    return dt.astimezone(timezone.utc)

def iso(dt):return dt.astimezone(timezone.utc).isoformat().replace("+00:00","Z")

@dataclass(frozen=True)
class Event:
    id:str
    time:datetime
    magnitude:float
    magnitude_type:str
    latitude:float
    longitude:float
    depth_km:float
    place:str
    def as_dict(self):return {**asdict(self),"time":iso(self.time)}

def parse_catalog(doc):
    if not isinstance(doc,dict) or doc.get("type")!="FeatureCollection" or not isinstance(doc.get("features"),list):
        raise ValueError("Expected USGS-style GeoJSON FeatureCollection")
    features=doc["features"]
    if len(features)>MAX_EVENTS:raise ValueError("Catalog exceeds 20,000-event cap; split date ranges")
    events={};rejected=duplicates=0
    for feature in features:
        try:
            p=feature["properties"];g=feature["geometry"];coords=g["coordinates"];ident=feature["id"]
            if g["type"]!="Point" or len(coords)!=3 or p.get("type","earthquake")!="earthquake" or not isinstance(ident,str) or not ident:
                raise ValueError("Invalid event")
            time_ms=finite(p["time"],"time",0,253402300799000)
            ev=Event(ident,datetime.fromtimestamp(time_ms/1000,timezone.utc),
                     finite(p["mag"],"magnitude",-10,12),str(p.get("magType") or "unknown"),
                     finite(coords[1],"latitude",-90,90),finite(coords[0],"longitude",-180,180),
                     finite(coords[2],"depth",-20,800),str(p.get("place") or ""))
            if ident in events:duplicates+=1;continue
            events[ident]=ev
        except (KeyError,TypeError,ValueError,IndexError,OverflowError,OSError,AttributeError):rejected+=1
    meta=doc.get("metadata",{})
    source=str(meta.get("source","USGS-style catalog (provenance not independently verified)")) if isinstance(meta,dict) else "USGS-style catalog (provenance not independently verified)"
    return sorted(events.values(),key=lambda e:(e.time,e.id)),{"source":source,"input_features":len(features),"rejected":rejected,"duplicates":duplicates}

def load_catalog(path):
    p=Path(path)
    if not p.is_file() or p.stat().st_size>MAX_BYTES:raise ValueError("Catalog input is missing or exceeds 64 MiB")
    return parse_catalog(json.loads(p.read_text(encoding="utf-8")))

def query_url(start,end,min_magnitude=2.5,bounds=None):
    a,b=utc(start),utc(end)
    if b<=a or b-a>timedelta(days=366):raise ValueError("Query interval must be positive and at most 366 days")
    params={"format":"geojson","starttime":iso(a),"endtime":iso(b),"minmagnitude":finite(min_magnitude,"minimum magnitude",-2,10),"eventtype":"earthquake","orderby":"time-asc","limit":MAX_EVENTS}
    if bounds:
        if len(bounds)!=4:raise ValueError("Bounds are minlat,maxlat,minlon,maxlon")
        minlat,maxlat,minlon,maxlon=map(lambda x:finite(x,"bound"),bounds)
        if not -90<=minlat<maxlat<=90 or not -180<=minlon<maxlon<=180:raise ValueError("Invalid bounds; crossing antimeridian not supported")
        params.update(minlatitude=minlat,maxlatitude=maxlat,minlongitude=minlon,maxlongitude=maxlon)
    return USGS_URL+"?"+urlencode(params)

def fetch_catalog(start,end,min_magnitude=2.5,bounds=None):
    """Explicit historical query. No polling, alerting, or automatic background network use."""
    url=query_url(start,end,min_magnitude,bounds)
    req=Request(url,headers={"User-Agent":"QuakeSignal-Lab/0.1 research tool","Accept":"application/json"})
    with urlopen(req,timeout=25) as resp:
        if not resp.geturl().startswith(USGS_URL+"?"):raise ValueError("Unexpected response redirect")
        raw=resp.read(MAX_BYTES+1)
    if len(raw)>MAX_BYTES:raise ValueError("Response too large")
    doc=json.loads(raw)
    events,meta=parse_catalog(doc)
    if meta["input_features"]>=MAX_EVENTS:raise ValueError("Query hit event cap; use smaller intervals rather than assuming completeness")
    metadata=doc.get("metadata")
    if not isinstance(metadata,dict):doc["metadata"]={}
    doc["metadata"]["source"]="USGS FDSN Event Web Service"
    doc["metadata"]["query_url"]=url
    return doc

def haversine_km(lat1,lon1,lat2,lon2):
    a,b,c,d=map(math.radians,(lat1,lon1,lat2,lon2))
    h=math.sin((c-a)/2)**2+math.cos(a)*math.cos(c)*math.sin((d-b)/2)**2
    return 6371.0088*2*math.asin(min(1,math.sqrt(max(0,h))))

def select(events,start=None,end=None,min_magnitude=None,mag_type=None,center=None,radius_km=None):
    a=utc(start) if start else None;b=utc(end) if end else None
    if a and b and a>=b:raise ValueError("start must be before end")
    if min_magnitude is not None:finite(min_magnitude,"minimum magnitude",-10,12)
    if (center is None)!=(radius_km is None):raise ValueError("center and radius must be supplied together")
    if center is not None:
        if len(center)!=2:raise ValueError("Center must be latitude,longitude")
        finite(center[0],"latitude",-90,90);finite(center[1],"longitude",-180,180)
        finite(radius_km,"radius",0.001,20015)
    return [e for e in events if (a is None or e.time>=a) and (b is None or e.time<b)
            and (min_magnitude is None or e.magnitude>=min_magnitude) and (mag_type is None or e.magnitude_type==mag_type)
            and (center is None or haversine_km(*center,e.latitude,e.longitude)<=radius_km)]

def summarize(events,mc=None,bin_width=.1):
    """Descriptive catalog summary. Completeness magnitude is user-specified, not inferred."""
    by_day=collections.Counter(e.time.date().isoformat() for e in events)
    by_mag=collections.Counter(str(math.floor(e.magnitude))+" to <"+str(math.floor(e.magnitude)+1) for e in events)
    types=collections.Counter(e.magnitude_type for e in events)
    result={"count":len(events),"first_event":iso(min(e.time for e in events)) if events else None,
            "last_event":iso(max(e.time for e in events)) if events else None,
            "magnitude_range":[min(e.magnitude for e in events),max(e.magnitude for e in events)] if events else None,
            "depth_range_km":[min(e.depth_km for e in events),max(e.depth_km for e in events)] if events else None,
            "by_observed_day":dict(sorted(by_day.items())),"by_magnitude_bin":dict(sorted(by_mag.items())),"magnitude_types":dict(sorted(types.items())),
            "gutenberg_richter":None}
    if mc is not None:
        finite(mc,"completeness threshold",-10,12);finite(bin_width,"magnitude bin width",.001,1)
        complete=[e for e in events if e.magnitude>=mc]
        known={e.magnitude_type for e in complete}
        if len(complete)<20 or len(known)!=1 or "unknown" in known:
            result["gutenberg_richter"]={"status":"insufficient","n":len(complete),"reason":"Requires at least 20 events above user-specified Mc and a single known magnitude type"}
        else:
            mean=math.fsum(e.magnitude for e in complete)/len(complete)
            delta=mean-(mc-bin_width/2)
            result["gutenberg_richter"]={"status":"descriptive","n":len(complete),"mc_user_assumed":mc,"bin_width":bin_width,"magnitude_type":next(iter(known)),
              "b_value":math.log10(math.e)/delta,"note":"Binned maximum-likelihood estimate; no completeness inference, parameter uncertainty or hazard prediction."}
    return result
