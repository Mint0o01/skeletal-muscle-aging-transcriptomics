# Gene lookup and evidence workflow

[OpenAPI schema](openapi.json) · [Example response](example_response.json)

## Local service

Run the analysis once or use the committed result bundle. From the project root, start `python -m uvicorn aging.api:app --host 127.0.0.1 --port 8000`. Open [the interactive API docs](http://127.0.0.1:8000/docs). Restart the service after regenerating results because the gene table is cached. Keep the development server local. It has no authentication.

| Method | Path | Input and output |
|---|---|---|
| GET | /health | Dataset ID and number of gene rows, or 503 if unavailable |
| POST | /v1/genes | 1–50 symbols and optional FDR threshold. Returns estimated contrasts and a list of missing symbols |
| GET | /v1/panels | Panel effects, intervals, permutation p and q, coverage and leave-one-out summaries |
| GET | /v1/evidence/CDKN1A | Preselected marker statistics and curated PubMed notes. An unmeasured or out-of-panel symbol returns 404 |

```json
{"genes":["cdkn1a","UQCRC1","CDKN1A","GLB1"],"fdr":0.05}
```

Symbols are normalized to uppercase and deduplicated in order. GLB1 is returned in `missing`. Changing the threshold changes the flag `passes_fdr` only. The reference family remains all tested genes. Invalid symbols, unknown fields or thresholds outside (0,1] return 422. Per gene the response contains `effect`, `ci95`, `p`, `q`, `hc3_q`, `passes_fdr` and `panels`. Positive effects indicate higher expression in older adults.

## Optional model request

The local API never initiates model requests. To inspect the input without sending it anywhere, run

```bash
python -m aging.literature CDKN1A
```

To send one request, set OPENAI_API_KEY through a local secret manager or a masked shell prompt. In macOS zsh, use the commands below. A live request may incur API charges. Do not place credentials in the repository or notebook.

```zsh
read -rs 'OPENAI_API_KEY?API key (hidden) '
export OPENAI_API_KEY
python -m aging.literature CDKN1A --live --model gpt-5.4-mini
unset OPENAI_API_KEY
```

The client sends a gene symbol, panel names, contrast, transformed effect, CI, BH q, threshold flag, titles, PMIDs and concise evidence notes. The data contain no donor records. A strict JSON schema requests a gene, evidence classification, interpretation, limitation, next question and PMID list. See [Structured Outputs](https://developers.openai.com/api/docs/guides/structured-outputs/) and the [Responses endpoint](https://developers.openai.com/api/reference/resources/responses/methods/create).

The code rejects missing keys, unlisted citations, duplicates, refusals, incomplete responses, mismatched genes and unsupported fields. The live file is written to `results/live/GENE.json` only after validation, with a mandatory review flag and the request packet. Check citations against the source manually before using generated prose. A valid schema alone cannot establish scientific accuracy.

The offline tests use `httpx.MockTransport`. They exercise request serialization and response validation without contacting the provider. A successful mock test does not establish authentication, live model availability, cost, latency or scientific fidelity.
