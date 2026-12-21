# Scientific method and validation boundaries

## 1. Catalogue analysis
The catalog adapter accepts GeoJSON point features and a single explicit historical request to the USGS FDSN endpoint. Deduplication uses event identifiers. Observed-day counts omit days without earthquakes; they do not infer exposure. The b-value uses a binned maximum-likelihood approximation, a user-assumed completeness magnitude Mc and a single magnitude type. Mixed scales are not silently combined for the estimate. A stationary detection threshold is an assumption, not established by this code.

## 2. Offline waveform detection
For each sample, the causal short and long windows contain only samples available at that time. STA/LTA is the ratio of mean squared amplitude in those windows. Threshold crossing begins a candidate, minimum duration confirms it and a lower threshold resets it. Onset and confirmation time are separate. A single trace trigger is not earthquake identification. Local machinery, noise, data gaps, instrument response and saturation can cause mistakes. The benchmark uses one-to-one matching to supplied onset labels, and records confirmation latency, misses and false picks. No station association or event magnitude inversion is included.

## 3. Conditional aftershock count model
Given a known mainshock and a selected catalog, use lambda(t)=K/(t+c)^p for t>0 (days). For each c,p grid point, maximize the finite-window Poisson-process likelihood with K=N/integral((t+c)^(-p)) on the training window. Select the best likelihood and report whether it lies on a grid boundary. Integrate the fitted intensity over the future interval. The probability of at least one selected event, 1-exp(-Lambda), and the conditional count interval are model-dependent, conditional on fixed fitted parameters. These are not probabilities of destructive shaking. Uncertainty in parameters, nonstationary completeness and regional model error are omitted. The baseline estimates a constant rate from the same training exposure. A chronological holdout reports observed count, absolute error and Poisson log score. One synthetic split cannot establish real-world accuracy. The generator has an Omori-like decay by construction. Operational USGS models use additional modeling choices and regional calibration; this is not a clone or substitute.

## 4. Idealized early-warning simulation
For a known source at depth d and epicentral distance r, the toy travel time is sqrt(r²+d²)/v. Take the quorum-th earliest modeled P arrival, then add station detection, processing and transmission delays. Subtract that time from each target's modeled S arrival. A negative result means no modeled advance; the blind radius is idealized. Actual shaking onset, wave paths, station availability, magnitude, rupture evolution, telemetry and site effects are not modeled. This is event-after-origin simulation, not prediction before an earthquake begins.

## 5. Future validation (not yet achieved)
- Versioned, attributed public catalogs; documented spatial/time coverage, magnitude completeness and catalog revision handling.
- Independent labeled seismograms with non-event noise, temporal and station-separated splits; characterize performance across noise and signal strength.
- Multiple historical, held-out mainshock sequences, with fixed preregistered windows; compare constant-rate and established calibrated baselines; interval coverage and proper scoring.
- Realistic velocity models, station coverage, measured telemetry and fault injection in a lab-only replay system.
- Independent review by seismologists and a separate safety/operational assessment before any real-warning application is contemplated.

## 6. Data and ethics
The included sample files are synthetic and intentionally not representative of a populated location. Do not use this research tool for personal safety, evacuation, emergency response, financial or site-specific decisions. Consult official civil-protection guidance and authorized alerts. Never advertise synthetic benchmark performance as prospective forecasting skill.
