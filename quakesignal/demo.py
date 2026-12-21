"""Seeded, entirely synthetic validation inputs. Never represents current seismicity."""
from __future__ import annotations
from datetime import datetime,timezone,timedelta
import math
import random
from . import RESEARCH_NOTICE
from .catalog import parse_catalog,summarize
from .waveform import detect,evaluate
from .forecast import backtest,integral
from .eew import simulate

def synthetic_waveform(seed=87):
    rng=random.Random(seed);fs=100;seconds=30;truth=[8.0,19.0];samples=[]
    for i in range(fs*seconds):
        t=i/fs;y=rng.gauss(0,.025)
        for event in truth:
            d=t-event
            if 0<=d<.7:
                y+=.8*math.exp(-d*2)*math.sin(2*math.pi*9*d)
            ds=d-1.3
            if 0<=ds<1.5:
                y+=.25*math.exp(-ds*1.8)*math.sin(2*math.pi*4*ds)
        samples.append(y)
    return samples,fs,truth

def synthetic_sequence(seed=168):
    # Simulate a nonhomogeneous Poisson process by exponential interarrival
    # increments in cumulative intensity, inverted by bisection. No actual observed data.
    rng=random.Random(seed);k=35;c=.1;p=1.1;start=.1;end=14
    maximum=k*integral(start,end,c,p);level=0.0;times=[]
    while True:
        level+=rng.expovariate(1)
        if level>maximum:break
        lo,hi=start,end
        for _ in range(55):
            mid=(lo+hi)/2
            if k*integral(start,mid,c,p)<level:lo=mid
            else:hi=mid
        times.append((lo+hi)/2)
    return times

def synthetic_catalog():
    rng=random.Random(81);base=datetime(2020,1,1,tzinfo=timezone.utc);features=[{"type":"Feature","id":"synthetic-mainshock","geometry":{"type":"Point","coordinates":[0,0,10]},"properties":{"time":int(base.timestamp()*1000),"mag":6.0,"magType":"synthetic","type":"earthquake","place":"Fictional demonstration region"}}]
    for i,t in enumerate(synthetic_sequence()):
        event=base+timedelta(days=t)
        # Fictional event coordinates near the equator, not a named risk location.
        mag=round(2.5+min(3,rng.expovariate(2.3)),1)
        features.append({"type":"Feature","id":f"synthetic-{i:04d}","geometry":{"type":"Point","coordinates":[round(rng.uniform(-.4,.4),3),round(rng.uniform(-.4,.4),3),round(rng.uniform(4,20),2)]},
          "properties":{"time":int(event.timestamp()*1000),"mag":mag,"magType":"synthetic","type":"earthquake","place":"Fictional demonstration region"}})
    return {"type":"FeatureCollection","metadata":{"source":"SYNTHETIC; seeded demonstration only"},"features":features}

def report():
    catalog,meta=parse_catalog(synthetic_catalog())
    waveform,fs,truth=synthetic_waveform()
    detection=detect(waveform,fs,on=3.2,off=1.3,sta_s=.15,lta_s=2,min_duration_s=.05)
    benchmark=evaluate(detection["picks"],truth,.35,len(waveform)/fs)
    # Plot only demonstration-sized arrays; preserve full-resolution detector outputs separately.
    demo={"notice":RESEARCH_NOTICE,"data_provenance":"All catalog, waveform, sequence and station inputs are synthetic, not historical or live.",
       "catalog":{"metadata":meta,"summary":summarize(catalog,mc=2.5),"events":[e.as_dict() for e in catalog]},
       "waveform":{"samples":waveform,"truth_seconds":truth,"detection":detection,"benchmark":benchmark},
       "aftershock":backtest(synthetic_sequence(),.1,7,7),
       "early_warning":simulate([10,16,23,40],[0,10,20,30,50,75,100],min_stations=3)}
    return demo
