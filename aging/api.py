"""Read-only access to computed statistics. Never triggers paid model calls."""
from functools import lru_cache
import json
from pathlib import Path
from typing import Annotated

import pandas as pd
from fastapi import FastAPI, HTTPException
from pydantic import BaseModel, ConfigDict, Field, field_validator

from .geo import RESULTS, PANELS
from .literature import make_packet

Gene = Annotated[str, Field(pattern=r"^[A-Za-z0-9][A-Za-z0-9_.-]{0,39}$")]


class Query(BaseModel):
    model_config = ConfigDict(extra="forbid")
    genes: list[Gene] = Field(min_length=1, max_length=50)
    fdr: float = Field(default=.05, gt=0, le=1, strict=True)

    @field_validator("genes")
    @classmethod
    def unique_symbols(cls, genes):
        return list(dict.fromkeys(g.upper() for g in genes))


class Result(BaseModel):
    gene: str
    effect: float
    ci95: tuple[float, float]
    p: float
    q: float
    hc3_q: float
    passes_fdr: bool
    panels: list[str]


class Response(BaseModel):
    dataset: str
    contrast: str
    scale: str
    n_samples: int
    fdr: float
    results: list[Result]
    missing: list[str]


def create_app(folder=RESULTS):
    app = FastAPI(title="Human muscle aging", version="1.0.0",
                  description="Explore precomputed GSE25941 associations. Research use only.")
    folder = Path(folder)

    @lru_cache(maxsize=1)
    def read():
        try:
            meta = json.loads((folder/"run.json").read_text())
            genes = pd.read_csv(folder/"genes.csv", index_col="gene", keep_default_na=False,
                                float_precision="round_trip")
            if len(genes) != meta["tested_genes"] or not genes.index.is_unique:
                raise ValueError("Inconsistent result bundle")
            return meta, genes
        except (OSError, ValueError, KeyError) as exc:
            raise HTTPException(503, "Rebuild results and restart the API") from exc

    @app.get("/health")
    def health():
        meta, genes = read()
        return {"status":"ok", "dataset":meta["accession"], "tested_genes":len(genes)}

    @app.post("/v1/genes", response_model=Response)
    def lookup(query: Query):
        meta, genes = read()
        results, missing = [], []
        for g in query.genes:
            if g not in genes.index:
                missing.append(g)
                continue
            r = genes.loc[g]
            results.append(Result(gene=g, effect=r.effect, ci95=(r.ci_low,r.ci_high),
                                  p=r.p, q=r.q, hc3_q=r.hc3_q, passes_fdr=r.q < query.fdr,
                                  panels=[k for k,v in PANELS.items() if g in v]))
        return Response(dataset=meta["accession"], contrast=meta["contrast"], scale=meta["scale"],
                        n_samples=meta["n_samples"], fdr=query.fdr, results=results, missing=missing)

    @app.get("/v1/panels")
    def panels():
        read()
        try:
            return pd.read_csv(folder/"panels.csv").to_dict("records")
        except OSError as exc:
            raise HTTPException(503, "Missing panel table") from exc

    @app.get("/v1/evidence/{gene}")
    def evidence(gene: Gene):
        read()
        try:
            return make_packet(gene,folder)
        except ValueError as exc:
            raise HTTPException(404,str(exc)) from exc
        except OSError as exc:
            raise HTTPException(503,"Missing marker table") from exc
    return app


app = create_app()
