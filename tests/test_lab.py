import json
import math
from pathlib import Path
import tempfile
import unittest
from quakesignal.catalog import parse_catalog, select, summarize, haversine_km, query_url
from quakesignal.waveform import sta_lta, detect, evaluate
from quakesignal.forecast import integral, fit_omori, forecast, backtest, poisson_log_score
from quakesignal.eew import simulate
from quakesignal.demo import synthetic_waveform, synthetic_sequence, synthetic_catalog, report
from quakesignal.cli import main

class CatalogTest(unittest.TestCase):
    def test_catalog_provenance_and_dedup(self):
        data=synthetic_catalog()
        data["features"]+=[data["features"][0],{"type":"Feature","id":"broken"}]
        events,meta=parse_catalog(data)
        self.assertEqual(meta["duplicates"],1);self.assertEqual(meta["rejected"],1)
        self.assertIn("SYNTHETIC",meta["source"])
        self.assertEqual(len(events),len(data["features"])-2)
        self.assertEqual(events[0].id,"synthetic-mainshock")
    def test_catalog_geography_and_summary(self):
        events,meta=parse_catalog(synthetic_catalog())
        self.assertAlmostEqual(haversine_km(0,0,0,1),111.195,places=2)
        local=select(events,min_magnitude=2.5,center=(0,0),radius_km=100)
        self.assertEqual(len(local),len(events))
        r=summarize(local,mc=2.5)
        self.assertEqual(r["count"],len(events));self.assertGreater(r["gutenberg_richter"]["b_value"],0)
        self.assertEqual(summarize(events[:2],mc=2.5)["gutenberg_richter"]["status"],"insufficient")
        with self.assertRaises(ValueError):select(events,center=(91,0),radius_km=10)
    def test_usgs_url_and_window(self):
        url=query_url("2020-01-01T00:00:00Z","2020-02-01T00:00:00Z",3,(35,43,25,45))
        self.assertTrue(url.startswith("https://earthquake.usgs.gov/fdsnws/event/1/query?"))
        self.assertIn("minlatitude=35.0",url)
        with self.assertRaises(ValueError):query_url("2020-01-01T00:00:00Z","2022-01-01T00:00:00Z")
        with self.assertRaises(ValueError):query_url("2020-02-01T00:00:00Z","2020-01-01T00:00:00Z")

class DetectionTest(unittest.TestCase):
    def test_causal_sta_lta(self):
        x=[1.0]*200+[3.0]*200;prefix=sta_lta(x[:300],100,.1,1)
        full=sta_lta(x+[8]*200,100,.1,1)
        self.assertEqual(prefix,full[:300]);self.assertIsNone(full[98]);self.assertAlmostEqual(full[99],1)
    def test_zero_noise_finite(self):
        out=sta_lta([0]*1000,100,.1,1)
        self.assertEqual(out[-1],0)
        with self.assertRaises(ValueError):sta_lta([1,float("nan")]*100,100,.1,1)
    def test_seeded_replay(self):
        x,fs,truth=synthetic_waveform()
        r=detect(x,fs,.15,2,3.2,1.3,.05)
        b=evaluate(r["picks"],truth,.35,len(x)/fs)
        self.assertEqual(b["true_positive"],2);self.assertEqual(b["false_negative"],0)
        for m in b["matches"]:self.assertGreaterEqual(m["confirmed_s"],m["onset_s"])
    def test_matching_and_false_picks(self):
        p=[{"onset_s":1,"confirmed_s":1.1},{"onset_s":3,"confirmed_s":3.1},{"onset_s":8,"confirmed_s":8.1}]
        r=evaluate(p,[1,5],.2,10)
        self.assertEqual((r["true_positive"],r["false_positive"],r["false_negative"]),(1,2,1))
        self.assertAlmostEqual(r["mean_confirmation_latency_s"],.1)
    def test_confirmation_and_open_end(self):
        # Two consecutive threshold samples are needed; a one-sample spike is rejected.
        x=[.1]*100+[50]+[.1]*100
        # With a one-sample STA and 10-sample LTA, impulse lasts one sample.
        r=detect(x,10,.1,1,3,1.5,.2)
        self.assertEqual(len(r["picks"]),0)

class ForecastTest(unittest.TestCase):
    def test_omori_integral(self):
        self.assertAlmostEqual(integral(0,1,1,1),math.log(2))
        self.assertAlmostEqual(integral(1,2,.1,1.0),integral(1,2,.1,1.000000001),places=7)
        self.assertEqual(integral(1,1,1,1),0)
    def test_holdout_no_leakage(self):
        t=synthetic_sequence()
        a=backtest(t,.1,7,7);b=backtest(t+[8,9],.1,7,7)
        self.assertEqual(a["model"],b["model"])
        self.assertEqual(a["forecast"],b["forecast"])
        self.assertEqual(b["holdout_observed"],a["holdout_observed"]+2)
    def test_forecast_conditional(self):
        model=fit_omori([.1+i*.05 for i in range(20)],.1,2)
        f=forecast(model,1)
        self.assertGreater(f["expected_count"],0)
        self.assertAlmostEqual(f["probability_at_least_one_same_threshold"],1-math.exp(-f["expected_count"]))
        self.assertLessEqual(f["conditional_poisson_90pct_count_interval"][0],f["conditional_poisson_90pct_count_interval"][1])
        self.assertIsNone(poisson_log_score(2,0))
        with self.assertRaises(ValueError):fit_omori([1,2],0,3)
    def test_fit_exposure_not_event_end(self):
        # Fixed shape: integrated train intensity equals count by construction.
        m=fit_omori([.2+i*.1 for i in range(20)],0,5,c_grid=(.1,),p_grid=(1,))
        self.assertAlmostEqual(m["k"]*integral(0,5,m["c_days"],m["p"]),20)

class EarlyWarningTest(unittest.TestCase):
    def test_blind_zone_and_delay(self):
        r=simulate([10,20,30],[0,10,50,100],10,6,3.5,.5,2,.5,3)
        self.assertEqual(r["mode"],"simulation_only")
        self.assertTrue(r["targets"][0]["no_modeled_advance"]);self.assertGreater(r["targets"][-1]["modeled_advance_s"],0)
        slow=simulate([10,20,30],[100],10,6,3.5,.5,4,.5,3)
        self.assertAlmostEqual(r["targets"][-1]["signed_lead_s"]-slow["targets"][0]["signed_lead_s"],2)
        self.assertGreater(slow["modeled_blind_radius_km"],r["modeled_blind_radius_km"])
    def test_station_quorum(self):
        with self.assertRaises(ValueError):simulate([10],[100],min_stations=3)
        with self.assertRaises(ValueError):simulate([10],[100],p_speed=3,s_speed=4,min_stations=1)

class CLITest(unittest.TestCase):
    def test_demo_and_not_overwriting_source(self):
        with tempfile.TemporaryDirectory() as d:
            f=Path(d)/"demo.json";self.assertEqual(main(["demo","-o",str(f)]),0)
            r=json.loads(f.read_text());self.assertIn("RESEARCH ONLY",r["notice"]);self.assertIn("synthetic",r["data_provenance"])
            cat=Path(d)/"cat.json";cat.write_text(json.dumps(synthetic_catalog()))
            self.assertEqual(main(["catalog",str(cat),"-o",str(cat)]),2)
    def test_aftershock_holdout_requires_coverage(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"catalog.json";p.write_text(json.dumps(synthetic_catalog()));out=Path(d)/"aftershock.json"
            args=["aftershock",str(p),"--mainshock","synthetic-mainshock","--radius","100","--mc","2.5","--mag-type","synthetic","--train-start",".1","--cutoff","7","--horizon","7","--holdout","-o",str(out)]
            self.assertEqual(main(args+["--coverage-end","2020-01-09T00:00:00Z"]),2)
            self.assertEqual(main(args+["--coverage-end","2020-01-15T00:00:00Z"]),0)
            r=json.loads(out.read_text());self.assertEqual(r["analysis"]["holdout_observed"],17)
