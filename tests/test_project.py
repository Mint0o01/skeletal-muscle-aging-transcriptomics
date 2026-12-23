"""Offline tests. Mock API data exercise the HTTP contract only."""
import json
import tempfile
import unittest
from pathlib import Path

import httpx
import numpy as np
import pandas as pd
import statsmodels.api as sm
from fastapi.testclient import TestClient
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
from pydantic import ValidationError

from aging.api import app, create_app
from aging.geo import DATA, RESULTS, summarize_probes, verify_samples
from aging.literature import make_packet, interpret
from aging.stats import (fit, bh, design, overrepresentation, panel_scores, pca,
                         permutation_test, jackknife)


class Models(unittest.TestCase):
    def setUp(self):
        self.s = pd.read_csv(DATA/"cohort.csv", index_col="gsm")
        self.y = pd.DataFrame(np.random.default_rng(8).normal(size=(6,36)), columns=self.s.index)
        self.y.iloc[0] += self.s.age_group.eq("Old") * 2

    def test_design_and_orientation(self):
        result = fit(self.y, self.s)
        self.assertGreater(result.effect.iloc[0], 1)
        for i, row in result.iterrows():
            model = sm.OLS(self.y.loc[i].to_numpy(),design(self.s)).fit()
            np.testing.assert_allclose([row.effect,row.p],[model.params[1],model.pvalues[1]])
            robust = model.get_robustcov_results(cov_type="HC3", use_t=True)
            self.assertAlmostEqual(row.hc3_p,robust.pvalues[1])

    def test_reject_misalignment(self):
        with self.assertRaises(ValueError):
            fit(self.y, self.s.iloc[::-1])
        with self.assertRaises(ValueError):
            verify_samples({"!Sample_geo_accession":[["GSM1"]],"!Sample_title":[["title"]]}, ["GSM1"])

    def test_rank(self):
        with self.assertRaises(ValueError):
            design(self.s.assign(sex="F"))

    def test_bh(self):
        p = [.011,.6,.001,.05,.05]
        np.testing.assert_allclose(bh(p),multipletests(p,method="fdr_bh")[1])
        with self.assertRaises(ValueError):
            bh([-.01])

    def test_summary(self):
        mapped = pd.Series({0:"A",1:"A",2:"B"})
        expr, alt, _ = summarize_probes(self.y,mapped)
        np.testing.assert_allclose(expr.loc["A"],self.y.iloc[:2].mean())
        np.testing.assert_allclose(alt.loc["A"],self.y.iloc[0])
        self.assertEqual(len(expr),2)

    def test_permutations(self):
        a = permutation_test(self.y, self.s, n=999)
        b = permutation_test(self.y, self.s, n=999)
        np.testing.assert_array_equal(a,b)
        self.assertGreaterEqual(a.min(), .001)
        self.assertLess(a[0], .05)
        self.assertEqual(jackknife(self.y,self.s).loo_same_sign[0],36)

    def test_pca(self):
        scores, variance = pca(self.y)
        self.assertAlmostEqual(variance.sum(),1)
        np.testing.assert_allclose(scores.mean(axis=0),0,atol=1e-12)

    def test_coverage(self):
        with self.assertRaises(ValueError):
            panel_scores(self.y,{"empty":["absent"]})

    def test_fisher_equivalence(self):
        d = pd.DataFrame({"q":[.001,.01,.5,.5,.6], "effect":[1,1,1,1,-1]},index=list("ABCDE"))
        ora = overrepresentation(d,{"x":["A","B","C","X"]})
        self.assertAlmostEqual(ora.p.iloc[0],fisher_exact([[2,1],[0,2]],alternative="greater").pvalue)
        self.assertEqual(ora.p.iloc[1],1)


class Results(unittest.TestCase):
    def setUp(self):
        self.c = TestClient(app)

    def tearDown(self):
        self.c.close()

    def test_saved_bundle(self):
        info = json.loads((RESULTS/"run.json").read_text())
        self.assertEqual(info["n_samples"],36)
        self.assertEqual(info["tested_genes"],20843)
        self.assertEqual(info["q_lt_0_05"],877)
        self.assertTrue((pd.read_csv(RESULTS/"statsmodels_check.csv").max_abs_error < 1e-9).all())
        self.assertEqual(self.c.get("/health").json()["tested_genes"],20843)

    def test_all_markers_vs_csv(self):
        markers = pd.read_csv(RESULTS/"markers.csv",index_col=0)
        names = list(markers.index)
        response = self.c.post("/v1/genes",json={"genes":names+["cdkn1a","GLB1"]})
        self.assertEqual(response.status_code,200)
        doc = response.json()
        self.assertEqual(doc["missing"],["GLB1"])
        self.assertEqual(len(doc["results"]),31)
        for row in doc["results"]:
            ref = markers.loc[row["gene"]]
            for k in ["effect","p","q","hc3_q"]:
                self.assertAlmostEqual(row[k],ref[k],places=12)
            np.testing.assert_allclose(row["ci95"],[ref.ci_low,ref.ci_high])
            self.assertEqual(row["passes_fdr"],ref.q < .05)

    def test_bad_requests(self):
        for body in [{"genes":[]},{"genes":["A"]*51},{"genes":["C D"]},
                     {"genes":["C1QB"],"fdr":0},{"genes":["CDKN1A"],"extra":1}]:
            self.assertEqual(self.c.post("/v1/genes",json=body).status_code,422)
        self.assertEqual(self.c.get("/v1/evidence/GLB1").status_code,404)
        with tempfile.TemporaryDirectory() as tmp, TestClient(create_app(Path(tmp))) as c:
            self.assertEqual(c.get("/health").status_code,503)

    def test_panel_and_evidence(self):
        panels = self.c.get("/v1/panels").json()
        self.assertEqual(len(panels),3)
        self.assertEqual([p["panel"] for p in panels if p["perm_q"] < .05],["respiratory_chain"])
        packet = self.c.get("/v1/evidence/CDKN1A").json()
        self.assertIn("36516485",{p["pmid"] for p in packet["papers"]})


class Literature(unittest.TestCase):
    def setUp(self):
        self.packet = make_packet("CDKN1A")
        self.fake = dict(gene="CDKN1A", evidence="indirect", interpretation="Test only",
                         limitation="Test only", next_question="Test?", pmids=["36147777"])

    def send(self, data, kind="output_text", status="completed"):
        def handler(req):
            self.assertEqual(str(req.url),"https://api.openai.com/v1/responses")
            body = json.loads(req.content)
            self.assertTrue(body["text"]["format"]["strict"])
            self.assertFalse(body["store"])
            self.assertEqual(json.loads(body["input"]),self.packet)
            return httpx.Response(200,json={"status":status,"output":[{"type":"message",
                     "content":[{"type":kind, "text":json.dumps(data)}]}]})
        with httpx.Client(transport=httpx.MockTransport(handler)) as c:
            return interpret(self.packet,c,"test-only","mock")

    def test_success(self):
        self.assertTrue(self.send(self.fake)["review_required"])

    def test_untrusted_outputs(self):
        for changes in [dict(gene="IL6"),dict(pmids=[]),dict(pmids=["99999999"]),
                        dict(evidence="unknown"),dict(limitation=" "),dict(extra="wrong")]:
            with self.assertRaises((ValueError,ValidationError)):
                self.send(self.fake|changes)

    def test_refusal_and_incomplete(self):
        with self.assertRaises(ValueError):
            self.send(self.fake,kind="refusal")
        with self.assertRaises(ValueError):
            self.send(self.fake,status="incomplete")

    def test_missing_key(self):
        with self.assertRaises(ValueError):
            interpret(self.packet,None,None,"mock")
