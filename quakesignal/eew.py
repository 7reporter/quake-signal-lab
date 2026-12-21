"""Constant-velocity, point-source early-warning replay; NOT an alert system."""
from __future__ import annotations
import math
from .catalog import finite

def simulate(distances_km,targets_km,depth_km=10,p_speed=6,s_speed=3.5,station_delay_s=.5,
             processing_s=2,transmission_s=.5,min_stations=3):
    """Time from origin to modeled alert, then signed lead to modeled S-wave arrival."""
    depth=finite(depth_km,"depth",0,700)
    vp=finite(p_speed,"P speed",.1,15);vs=finite(s_speed,"S speed",.1,15)
    if vp<=vs:raise ValueError("P speed must exceed S speed")
    sdelay=finite(station_delay_s,"station delay",0,120)
    processing=finite(processing_s,"processing delay",0,120);transmit=finite(transmission_s,"transmission delay",0,120)
    stations=[finite(d,"station epicentral distance",0,2000) for d in distances_km]
    targets=[finite(d,"target epicentral distance",0,2000) for d in targets_km]
    if type(min_stations) is not int or not 1<=min_stations<=len(stations):raise ValueError("Need enough stations for quorum")
    if not targets or len(stations)>10000 or len(targets)>10000:raise ValueError("Provide 1–10000 targets and at most 10000 stations")
    arrivals=sorted(math.hypot(depth,d)/vp+sdelay for d in stations)
    alert=arrivals[min_stations-1]+processing+transmit
    blind=math.sqrt(max(0,(alert*vs)**2-depth**2))
    rows=[]
    for d in targets:
        s=math.hypot(depth,d)/vs
        lead=s-alert
        rows.append({"epicentral_distance_km":d,"modeled_s_arrival_s":s,"signed_lead_s":lead,
                     "modeled_advance_s":max(0,lead),"no_modeled_advance":lead<=0})
    return {"mode":"simulation_only","modeled_alert_after_origin_s":alert,"modeled_blind_radius_km":blind,
       "station_count":len(stations),"station_quorum":min_stations,"parameters":{"depth_km":depth,"p_km_s":vp,"s_km_s":vs,"station_delay_s":sdelay,"processing_s":processing,"transmission_s":transmit},
       "targets":rows,"note":"Homogeneous velocity and known point source assumptions. No real sensors, magnitude estimation, ground-motion prediction, network association, live notification or safety promise."}
