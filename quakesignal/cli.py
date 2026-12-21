"""Scientific research CLI. No automatic notifications or operational forecasts."""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import sys
from . import RESEARCH_NOTICE
from .catalog import fetch_catalog,load_catalog,summarize,select,utc
from .waveform import load_csv,load_mseed,detect,evaluate
from .forecast import fit_omori,forecast,backtest
from .eew import simulate
from .demo import report as demo_report

def _load(path):
    p=Path(path)
    if not p.is_file() or p.stat().st_size>64*1024*1024:raise ValueError("Input missing or exceeds limit")
    return json.loads(p.read_text(encoding="utf-8"))

def _out(result,destination,inputs=()):
    text=json.dumps(result,indent=2,allow_nan=False,ensure_ascii=False)
    if destination=="-":print(text)
    else:
        p=Path(destination)
        if p.suffix.lower()!=".json" or p.resolve() in {Path(i).resolve() for i in inputs if i}:raise ValueError("Choose a separate .json output")
        p.parent.mkdir(parents=True,exist_ok=True);p.write_text(text+"\n",encoding="utf-8")

def main(argv=None):
    ap=argparse.ArgumentParser(prog="quakesignal",description=RESEARCH_NOTICE)
    sub=ap.add_subparsers(dest="command",required=True)
    f=sub.add_parser("fetch",help="Explicit USGS historical catalog query")
    f.add_argument("--start",required=True);f.add_argument("--end",required=True);f.add_argument("--min-magnitude",type=float,default=2.5);f.add_argument("--bounds",type=float,nargs=4)
    a=sub.add_parser("catalog",help="Descriptive local catalog analysis");a.add_argument("path")
    a.add_argument("--start");a.add_argument("--end");a.add_argument("--min-magnitude",type=float);a.add_argument("--mag-type")
    a.add_argument("--center",type=float,nargs=2);a.add_argument("--radius",type=float);a.add_argument("--mc",type=float)
    d=sub.add_parser("detect",help="Replay a CSV or MiniSEED trace, detect signal changes")
    d.add_argument("path");d.add_argument("--sample-rate",type=float);d.add_argument("--trace-index",type=int,default=0)
    d.add_argument("--sta",type=float,default=.2);d.add_argument("--lta",type=float,default=2)
    d.add_argument("--on",type=float,default=3);d.add_argument("--off",type=float,default=1.3);d.add_argument("--confirm",type=float,default=.08)
    d.add_argument("--labels",help="JSON list of reference onset times (seconds)");d.add_argument("--tolerance",type=float,default=.5)
    m=sub.add_parser("aftershock",help="Experimental, retrospective selected sequence fit")
    m.add_argument("path");m.add_argument("--mainshock",required=True,help="Exact event ID in input catalog")
    m.add_argument("--radius",type=float,required=True);m.add_argument("--mc",type=float,required=True)
    m.add_argument("--mag-type",required=True,help="Single magnitude type, e.g. ml")
    m.add_argument("--train-start",type=float,required=True);m.add_argument("--cutoff",type=float,required=True);m.add_argument("--horizon",type=float,required=True)
    m.add_argument("--coverage-end",required=True,help="User-attested end of historical catalog coverage (UTC ISO time)");m.add_argument("--holdout",action="store_true",help="Require catalog covers entire test window")
    e=sub.add_parser("simulate-eew",help="Idealized post-origin early warning geometry only")
    e.add_argument("--stations",nargs="+",type=float,required=True);e.add_argument("--targets",nargs="+",type=float,required=True)
    e.add_argument("--depth",type=float,default=10);e.add_argument("--vp",type=float,default=6);e.add_argument("--vs",type=float,default=3.5)
    e.add_argument("--station-delay",type=float,default=.5);e.add_argument("--processing",type=float,default=2);e.add_argument("--transmission",type=float,default=.5);e.add_argument("--quorum",type=int,default=3)
    sub.add_parser("demo",help="Seeded synthetic demonstration")
    for parser in (f,a,d,m,e,sub.choices["demo"]):parser.add_argument("-o","--output",default="-")
    args=ap.parse_args(argv);inputs=[]
    try:
        if args.command=="fetch":
            result=fetch_catalog(args.start,args.end,args.min_magnitude,args.bounds)
            result["metadata"]["research_notice"]=RESEARCH_NOTICE
        elif args.command=="catalog":
            inputs=[args.path];events,meta=load_catalog(args.path)
            filtered=select(events,args.start,args.end,args.min_magnitude,args.mag_type,args.center,args.radius)
            result={"notice":RESEARCH_NOTICE,"catalog_metadata":meta,"summary":summarize(filtered,args.mc)}
        elif args.command=="detect":
            inputs=[args.path,args.labels]
            if Path(args.path).suffix.lower() in (".mseed",".miniseed",".ms"):
                data,fs,meta=load_mseed(args.path,args.trace_index)
            else:
                if args.sample_rate is None:raise ValueError("CSV input requires --sample-rate")
                data,fs,meta=load_csv(args.path),args.sample_rate,{"source":"local CSV; timing origin is first sample"}
            det=detect(data,fs,args.sta,args.lta,args.on,args.off,args.confirm)
            result={"notice":RESEARCH_NOTICE,"trace":meta,"detection":det}
            if args.labels:result["benchmark"]=evaluate(det["picks"],_load(args.labels),args.tolerance,len(data)/fs)
        elif args.command=="aftershock":
            inputs=[args.path];events,meta=load_catalog(args.path)
            main=next((x for x in events if x.id==args.mainshock),None)
            if main is None:raise ValueError("Mainshock event ID absent")
            from datetime import timedelta
            coverage=utc(args.coverage_end)
            needed=args.cutoff+(args.horizon if args.holdout else 0)
            if coverage<main.time+timedelta(days=needed):raise ValueError("Attested catalog coverage does not cover requested analysis window")
            if args.train_start<0 or args.cutoff<=args.train_start:raise ValueError("Invalid analysis window")
            if args.mag_type=="unknown":raise ValueError("Use a known magnitude type")
            sequence=select(events,min_magnitude=args.mc,mag_type=args.mag_type,center=(main.latitude,main.longitude),radius_km=args.radius)
            # Respect provided coverage and cutoff; exclude mainshock; select by geometry/time, not causal attribution.
            times=[(x.time-main.time).total_seconds()/86400 for x in sequence if x.id!=main.id and main.time<x.time<coverage]
            if args.holdout:analysis=backtest(times,args.train_start,args.cutoff,args.horizon)
            else:
                train=[t for t in times if args.train_start<=t<args.cutoff];model=fit_omori(train,args.train_start,args.cutoff)
                analysis={"model":model,"forecast":forecast(model,args.horizon)}
            result={"notice":RESEARCH_NOTICE,"mode":"research_only","source":meta,"mainshock_id":main.id,"minimum_magnitude":args.mc,"magnitude_type":args.mag_type,"radius_km":args.radius,
                    "coverage_end_user_attested":args.coverage_end,"selection_note":"Space-time selected candidates, not proven aftershocks; caller must assess completeness and catalog coverage.","analysis":analysis}
        elif args.command=="simulate-eew":
            result={"notice":RESEARCH_NOTICE,**simulate(args.stations,args.targets,args.depth,args.vp,args.vs,args.station_delay,args.processing,args.transmission,args.quorum)}
        else:result=demo_report()
        _out(result,args.output,inputs);return 0
    except (ValueError,OSError,OverflowError,KeyError,TypeError,AttributeError,RecursionError) as exc:
        print(f"quakesignal: {exc}",file=sys.stderr);return 2

if __name__=="__main__":raise SystemExit(main())
