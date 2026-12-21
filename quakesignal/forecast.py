"""Experimental Omori-Utsu temporal point-process baseline and time-split validation."""
from __future__ import annotations
import math
import itertools
from .catalog import finite

def integral(start,end,c,p):
    """Integral of (t+c)^(-p) over a day-based interval; stable near p=1."""
    start=finite(start,"start days",0,10000);end=finite(end,"end days",0,10000)
    c=finite(c,"c days",.00001,100);p=finite(p,"p",.05,5)
    if end<start:raise ValueError("end precedes start")
    a=start+c;b=end+c
    if abs(p-1)<1e-8:return math.log1p((end-start)/a)
    q=1-p
    return a**q*math.expm1(q*math.log1p((end-start)/a))/q

def fit_omori(times_days,train_start,train_end,c_grid=(.01,.03,.1,.3,1.0),p_grid=(.6,.8,1.0,1.2,1.4,1.6)):
    """Grid MLE of c,p, with analytic productivity K=N/integral. No regional priors."""
    start=finite(train_start,"training start days",0,3650);end=finite(train_end,"training end days",0,3650)
    if end<=start:raise ValueError("positive training window required")
    times=sorted(finite(t,"event time days",0,3650) for t in times_days)
    if any(t<start or t>=end for t in times):raise ValueError("Training events must be within [start,end)")
    if not 10<=len(times)<=20_000:raise ValueError("Research fit requires 10–20,000 training events")
    if not c_grid or not p_grid or len(c_grid)*len(p_grid)>500:raise ValueError("Grid must contain 1–500 parameter pairs")
    best=None;n=len(times)
    for c,p in itertools.product(c_grid,p_grid):
        integ=integral(start,end,c,p)
        if integ<=0:continue
        k=n/integ
        loglike=n*math.log(k)-p*math.fsum(math.log(t+c) for t in times)-k*integ
        row={"k":k,"c_days":float(c),"p":float(p),"train_n":n,"train_start_days":start,"train_end_days":end,"log_likelihood":loglike}
        if best is None or loglike>best["log_likelihood"]:best=row
    if best is None:raise ValueError("No valid model")
    best["grid_edge"]=best["c_days"] in (min(c_grid),max(c_grid)) or best["p"] in (min(p_grid),max(p_grid))
    return best

def _poisson_interval(lam,low=.05,high=.95):
    """Central conditional count interval using stable log PMF. Limited to modest means."""
    if lam==0:return [0,0]
    if lam>100_000:return None
    limit=math.ceil(lam+12*math.sqrt(lam+1)+20)
    floor=max(0,math.floor(lam-12*math.sqrt(lam+1)-20))
    cumulative=0.0;lo=None;hi=None
    log_lam=math.log(lam)
    for k in range(floor,limit+1):
        cumulative+=math.exp(k*log_lam-lam-math.lgamma(k+1))
        if lo is None and cumulative>=low:lo=k
        if cumulative>=high:hi=k;break
    return [lo,hi] if lo is not None and hi is not None else None

def forecast(model,horizon_days):
    """Forward from training cutoff; conditional on same threshold, selection and model."""
    h=finite(horizon_days,"horizon days",.001,365)
    start=model["train_end_days"];end=start+h
    m=finite(model["k"],"productivity",0,1e100)*integral(start,end,model["c_days"],model["p"])
    return {"mode":"experimental_conditional_aftershock_count","start_days_after_mainshock":start,"end_days_after_mainshock":end,
       "expected_count":m,"probability_at_least_one_same_threshold":-math.expm1(-m),
       "conditional_poisson_90pct_count_interval":_poisson_interval(m),
       "note":"Conditional on the fitted point-process model, same selection and magnitude threshold, and unchanged completeness. Interval reflects Poisson count variability only (not parameter uncertainty or catalog uncertainty). Not an official forecast or a prediction of exact time, location, magnitude, or damaging shaking."}

def poisson_log_score(observed,expected):
    if type(observed) is not int or observed<0:raise ValueError("Invalid observed count")
    expected=finite(expected,"expected count",0,1e100)
    if expected==0:return 0.0 if observed==0 else None
    return observed*math.log(expected)-expected-math.lgamma(observed+1)

def backtest(times_days,train_start,cutoff,horizon_days):
    """One temporal holdout; never fit on events at or after cutoff."""
    horizon=finite(horizon_days,"horizon days",.001,365)
    if not train_start<cutoff:raise ValueError("Invalid train window")
    seq=sorted(finite(t,"event time days",0,10000) for t in times_days)
    train=[t for t in seq if train_start<=t<cutoff]
    actual=sum(cutoff<=t<cutoff+horizon for t in seq)
    model=fit_omori(train,train_start,cutoff);f=forecast(model,horizon)
    baseline=len(train)/(cutoff-train_start)*horizon
    return {"model":model,"forecast":f,"holdout_observed":actual,
       "constant_rate_baseline":{"expected_count":baseline,"log_score":poisson_log_score(actual,baseline),"absolute_error":abs(actual-baseline)},
       "omori":{"expected_count":f["expected_count"],"log_score":poisson_log_score(actual,f["expected_count"]),"absolute_error":abs(actual-f["expected_count"])},
       "note":"Single temporal split; higher Poisson log score is better. Not prospective calibration or proof of forecasting skill."}
