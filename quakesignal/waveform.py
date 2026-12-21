"""Causal energy STA/LTA onset detector for replay and benchmark research."""
from __future__ import annotations
import math
import csv
from pathlib import Path
from .catalog import finite
MAX_SAMPLES=2_000_000

def load_csv(path,column="amplitude"):
    p=Path(path)
    if p.stat().st_size>64*1024*1024:raise ValueError("Waveform CSV exceeds 64 MiB")
    values=[]
    with p.open(newline="",encoding="utf-8") as f:
        reader=csv.DictReader(f)
        if column not in (reader.fieldnames or []):raise ValueError("Amplitude column not found")
        for row in reader:
            values.append(finite(float(row[column]),"sample",-1e99,1e99))
            if len(values)>MAX_SAMPLES:raise ValueError("Waveform exceeds sample cap")
    if not values:raise ValueError("Empty waveform")
    return values

def load_mseed(path,trace_index=0):
    """Optional ObsPy adapter; no fetching, interpolation or instrument correction."""
    try:from obspy import read
    except ImportError as exc:raise ValueError("Install optional waveform extra: pip install .[waveform]") from exc
    p=Path(path)
    if not p.is_file() or p.stat().st_size>64*1024*1024:raise ValueError("MiniSEED missing or exceeds 64 MiB")
    st=read(str(p),format="MSEED")
    if type(trace_index) is not int or not 0<=trace_index<len(st):raise ValueError("Trace index outside range")
    tr=st[trace_index]
    if len(tr.data)>MAX_SAMPLES:raise ValueError("Trace exceeds sample cap")
    if getattr(tr.data,"mask",False) is not False and hasattr(tr.data,"mask") and bool(tr.data.mask.any()):raise ValueError("Gapped/masked trace unsupported; preprocess explicitly")
    values=[finite(float(x),"sample",-1e99,1e99) for x in tr.data]
    return values,float(tr.stats.sampling_rate),{"trace_id":tr.id,"start_utc":str(tr.stats.starttime)}

def sta_lta(samples,sample_rate,sta_s=.2,lta_s=2.0,epsilon=1e-12):
    """Ratio of trailing mean squared amplitude (STA/LTA). First LTA window is warm-up."""
    fs=finite(sample_rate,"sample rate",0.1,100_000)
    sta=max(1,round(finite(sta_s,"STA seconds",.001,1000)*fs))
    lta=max(1,round(finite(lta_s,"LTA seconds",.001,10000)*fs))
    finite(epsilon,"epsilon",1e-100,1e100)
    if not sta<lta<=len(samples)<=MAX_SAMPLES:raise ValueError("Require 1 <= STA < LTA <= sample count")
    history=[0.0];result=[None]*len(samples)
    for i,x in enumerate(samples):
        v=finite(x,"sample",-1e99,1e99)
        history.append(history[-1]+v*v)
        if i+1>=lta:
            short=max(0,(history[i+1]-history[i+1-sta])/sta)
            long=max(0,(history[i+1]-history[i+1-lta])/lta)
            result[i]=short/max(long,epsilon)
    return result

def detect(samples,sample_rate,sta_s=.2,lta_s=2.0,on=3.0,off=1.3,min_duration_s=.08):
    fs=finite(sample_rate,"sample rate",0.1,100_000)
    finite(on,"on",1.001,1000);finite(off,"off",0.01,1000)
    if off>=on:raise ValueError("Off threshold must be below on threshold")
    minimum=max(1,math.ceil(finite(min_duration_s,"minimum duration",0,100)*fs-1e-10))
    ratios=sta_lta(samples,fs,sta_s,lta_s);picks=[];start=None;confirmed=None;peak=0.0
    for i,r in enumerate(ratios):
        if r is None:continue
        if start is None and r>=on:start=i;confirmed=None;peak=r
        if start is not None:
            peak=max(peak,r)
            if confirmed is None:
                if r<on:
                    start=None;continue
                if i-start+1>=minimum:confirmed=i
            if confirmed is not None and (r<=off or i==len(ratios)-1):
                picks.append({"onset_s":start/fs,"confirmed_s":confirmed/fs,"end_s":i/fs,"peak_ratio":peak,"open_at_trace_end":i==len(ratios)-1 and r>off})
                start=None;confirmed=None
    return {"sample_rate_hz":fs,"samples":len(samples),"duration_s":len(samples)/fs,
            "parameters":{"sta_s":sta_s,"lta_s":lta_s,"on":on,"off":off,"confirmation_s":min_duration_s},
            "picks":picks,"ratios":ratios,
            "note":"Amplitude-change candidates only, not confirmed earthquake P phases. Single-station noise can trigger false picks."}

def evaluate(picks,truth_seconds,tolerance_s,duration_s):
    """One-to-one chronological matching; compute timing at confirmed pick, not hindsight onset."""
    tolerance_s=finite(tolerance_s,"tolerance",0,60);duration_s=finite(duration_s,"duration",.001,1e9)
    truth=sorted(finite(t,"label time",0,duration_s) for t in truth_seconds)
    observed=sorted((p for p in picks),key=lambda p:p["onset_s"])
    # Earliest feasible chronological match maximizes matches for sorted equal-width windows.
    matches=[];i=j=0
    while i<len(observed) and j<len(truth):
        t=truth[j];p=observed[i];onset=p["onset_s"]
        if onset<t-tolerance_s:i+=1
        elif onset>t+tolerance_s:j+=1
        else:
            matches.append({"truth_s":t,"onset_s":onset,"confirmed_s":p["confirmed_s"],"confirmation_latency_s":p["confirmed_s"]-t})
            i+=1;j+=1
    tp=len(matches);fp=len(observed)-tp;fn=len(truth)-tp
    return {"true_positive":tp,"false_positive":fp,"false_negative":fn,
            "precision":tp/len(observed) if observed else None,"recall":tp/len(truth) if truth else None,
            "false_picks_per_hour":fp/(duration_s/3600),"matches":matches,
            "mean_confirmation_latency_s":math.fsum(m["confirmation_latency_s"] for m in matches)/tp if tp else None,
            "note":"Benchmark on supplied labels only; not validated real earthquake detection performance."}
