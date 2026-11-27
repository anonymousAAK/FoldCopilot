# FoldCopilot Deploy Manifests

Reference setups for running Boltz-2 inference on a GPU. FoldCopilot is client-only — it
connects to these backends but never hosts them.

## Options

| Option | What runs | GPU | Best for |
|---|---|---|---|
| **foldcopilot-worker** | `deploy/Dockerfile.worker` (Rust HTTP worker + Boltz-2) | A10G / L40S / A100 | RunPod, any cloud GPU VM, Kubernetes |
| **NVIDIA NIM** | NVIDIA's Boltz-2 container | Any NVIDIA >= 24 GB | Self-hosted, on-prem, or persistent cloud VM |
| **Local** | `boltz` on the same machine as FoldCopilot | Local GPU | Workstations |

## Cost Estimates

| Platform | GPU | Per-prediction (20s) | Hourly |
|---|---|---|---|
| RunPod | A10G | ~$0.006 | ~$1.10 |
| RunPod | A100 | ~$0.015 | ~$2.70 |
| Cloud VM (spot) | A10G | VM cost | ~$0.60-1.00 |
| NIM (on-prem) | Any | Electricity | -- |

## foldcopilot-worker

A small Rust service (`src/worker.rs`) that wraps `boltz predict`:

- `POST /predict` — `{"sequence": "...", "name": "query", "recycling_steps": 3, "sampling_steps": 200, "diffusion_samples": 1}`
  (RunPod-style `{"input": {...}}` bodies are accepted too). Returns
  `{"error": false, "name", "pdb_content", "pdb_files", "num_residues", "num_samples"}`.
- `GET /health`, `GET /ping` — readiness.

Build and run:

```bash
docker build -f deploy/Dockerfile.worker -t foldcopilot-worker .
docker run --gpus all -p 8000:8000 -v boltz-cache:/cache foldcopilot-worker
```

Worker settings (environment): `WORKER_HOST` (0.0.0.0), `WORKER_PORT` (8000),
`WORKER_CACHE_DIR` (/cache — best PDB of each job is kept there), `WORKER_MAX_CONCURRENT` (1),
`WORKER_TIMEOUT_SECS` (540), `BOLTZ_BIN` (boltz on PATH).

**RunPod:** push the image to a registry, create a Serverless endpoint of type *Load
Balancer* (HTTP) with container port 8000 and health path `/ping`, choose an A10G (24 GB) or
A100, and use `https://<endpoint-id>.api.runpod.ai` as the endpoint URL. Send the RunPod API
key as a bearer token (FoldCopilot does this when `BOLTZ2_ENDPOINT_TOKEN` is set).

## NVIDIA NIM

```bash
export NGC_API_KEY="your-key"   # https://org.ngc.nvidia.com/setup/api-key
echo "$NGC_API_KEY" | docker login nvcr.io -u '$oauthtoken' --password-stdin
docker run -d --name boltz2-nim --gpus all -p 8000:8000 \
  -v "$HOME/.cache/boltz2-nim:/opt/nim/.cache" -e NGC_API_KEY \
  nvcr.io/nim/mit/boltz2:1.6.0
curl -sf http://localhost:8000/v1/health/ready && echo ready
```

Single-sequence request:

```bash
curl -s http://localhost:8000/v1/structure/predict \
  -H "Content-Type: application/json" \
  -d '{"sequences": [{"protein": {"id": "A", "sequence": "MKTVRQERLKSIVRILERSKEPVSGAQLAEELSVSRQVIVQDIAYLRSLGYNIVATPRGYVLAGG"}}],
       "recycling_steps": 3, "sampling_steps": 200, "diffusion_samples": 1}' \
  -o prediction.zip
```

Logs and cleanup: `docker logs -f boltz2-nim`, `docker rm -f boltz2-nim`.

NVIDIA's hosted NIM API can also be used without any GPU by setting `NVIDIA_API_KEY`.

## Connecting to FoldCopilot

FoldCopilot auto-detects a local `boltz` installation. To use a remote worker instead:

```bash
export BOLTZ2_ENDPOINT="http://localhost:8000"   # foldcopilot-worker base URL
export BOLTZ2_ENDPOINT_TOKEN="..."                # optional bearer token (e.g. RunPod API key)
```

When `BOLTZ2_ENDPOINT` is set and `boltz` is not installed locally, `predict_structure`
with `backend="boltz2"` sends single-chain jobs to the worker and stores the returned PDB
plus a reproducibility manifest under `~/.cache/foldcopilot/predictions/`.

## These are reference configs

Not production infrastructure. Adjust GPU types, timeouts, scaling, and auth to your needs.
