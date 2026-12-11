# Serving publicly

[日本語](../../ja/setup/05-serve.md)

How to open a DB locally, and settings for serving it from a lab server or the cloud. The viewer opens the SQLite files directly; no database server is needed.

## Opening locally

```bash
docker run --rm -p 3001:3001 -v /path/to/graph.amipa:/data:ro ghcr.io/kamadahiroaki/amipa-viewer serve
# → http://localhost:3001
```

- One port serves both the page and the API.
- The DB can be mounted read-only.
- To offer several DBs, mount their parent directory as `/data`; switch between them with the selector at the top left of the page.

With Apptainer (`DB_DIR=/data` and `PORT=3001` are the image defaults):

```bash
apptainer exec --cleanenv -B /path/to/graph.amipa:/data:ro amipa-viewer.sif amipa serve
```

Check:

```bash
curl -s localhost:3001/healthz        # → ok
curl -s localhost:3001/api/version    # version stamp and read-only flag
```

`/healthz` does not touch the DB, so it answers even while heavy requests are running.

## Settings for a public instance

A public instance should at least do these three things. All settings are listed in [Viewer server settings](../reference/viewer-config.md).

1. Start with `AMIPA_READONLY=1` and mount the DB `:ro` (two layers of protection).
2. Keep the DB on block storage (a local disk).
3. Set limits for heavy requests (`AMIPA_MAX_ROWS`, `AMIPA_FETCH_MS`) and rate-limit in front.

### Preventing saved edits (`AMIPA_READONLY=1`)

The page has an edit mode for moving nodes, and the result can be saved to the DB. `AMIPA_READONLY=1` blocks only this save.

- At startup the page reads `readonly` from `/api/version` and shows Save in the Edit row as disabled from the start.
- Edit mode itself still works. Moving nodes to inspect connections works as usual; the result just is not stored in the DB. The moved state is included in shared URLs.
- The server also rejects `POST /api/save_edits` with 403, so a modified page cannot save either.
- Mounting the DB `:ro` adds a second layer.

On large graphs applying an edit (updating descendant nodes and their edges on all layers) can take impractically long. Always set it on public instances.

`SESSION_DIR`, where shared-URL states are stored, must remain writable (it is the viewer's only write location).

### Order of the DB list (`order.txt`)

If the DB directory contains `order.txt`, the DB list follows it. Write one DB file name per line (`.db` may be omitted; text after `#` is ignored). DBs not listed follow in name order. Without the file, DBs are listed in name order. First-time visitors see the first DB in the list, so put the one to show first at the top.

```
# order.txt
hprc-v1.0-mc-grch38
hprc-v2.0-mc-grch38
```

### Default node length (`display.node_scale`)

The node length factor used when a DB is opened comes from `display.node_scale` in that DB's `manifest.json` (1 if absent). The `nodescale` preprocessing step writes it, based on how often bars overlap in screen-sized windows. For an existing DB, add it with `amipa prep upgrade --out DIR --only nodescale`; to set it yourself, use `amipa prep relabel --out DIR --node-scale 0.5` (`auto` returns to the measured value). Viewers can change it with "node length" in the settings; clicking the number returns to this default.

### Disk and memory

Viewing is dominated by small random reads, so seek count and IOPS set the perceived speed.

- Put the DB on a local disk (a managed SSD in the cloud). Object storage (Blob, ...), network filesystems and FUSE mounts are orders of magnitude slower and not usable. Use object storage only for distribution.
- Memory acts as page cache. Even if the DB does not fit, frequently viewed regions stay cached.
- If the first view is slow, the cause is almost always random disk reads.

### Prewarming at startup

Right after startup, before anyone is looking, the viewer can scan the DB sequentially to load it into the OS page cache. On network filesystems, loading everything in order is much cheaper than fetching scattered pages one by one (for example, a 230 GB whole-genome DB on Lustre was loaded in 88 seconds).

- By default (`AMIPA_PREWARM` unset) it prewarms only when the DB directory is on a network filesystem (Lustre, NFS, GPFS, CIFS, FUSE, ...). On local disks it does not.
- `AMIPA_PREWARM=<DB name,...>` prewarms only those DBs; `off` disables it.
- Sidecars (`.tiled`, `.reads`, `.annot`) are loaded as well as the main DB.
- DBs under 4 GiB are skipped (they warm up on their own).
- It gives up if the sequential scan is slower than `AMIPA_PREWARM_MIN_MBPS` (default 300 MB/s).
- Progress: `GET /api/prewarm?db=<name>`.
- `AMIPA_PREWARM_ON_OPEN=1` also prewarms when switching DBs. It is off by default because starting a sequential scan the moment a user wants to see something competes with the first view and makes it slower.

For a DB larger than memory on a local disk, do not prewarm: the sequential scan takes disk bandwidth from users. Instead, open the frequently viewed regions a few times.

### Several users at once

When several people use one server at the same time, set `AMIPA_PROFILE` to put in the number of workers, the caches and the admission control at once. A variable you set yourself wins over the profile (each variable is described in [Viewer server settings](../reference/viewer-config.md#several-users-at-once)).

```bash
docker run --rm -p 3001:3001 -e AMIPA_PROFILE=demo-8c32g -e AMIPA_READONLY=1 \
  -v /path/to/bundles:/data:ro ghcr.io/kamadahiroaki/amipa-viewer serve
```

| Setting | `demo-8c32g` (8 cores, 32 GB) | `demo-16c64g` (16 cores, 64 GB) |
|---|---|---|
| Workers fetching graph tiles (`AMIPA_DB_WORKERS`) | 3 | 6 |
| Linear compute workers (`AMIPA_TRAV_WORKERS`), of which kept free for light requests (`AMIPA_TRAV_LIGHT_RESERVE`) | 3, 1 | 6, 2 |
| Workers for the other API requests that query the DB (`AMIPA_ROUTE_WORKERS`) | 2 | 3 |
| Python for the Bases level (`AMIPA_PY_RUNNERS`), read-lookup Python processes at once (`AMIPA_PY_EXEC_MAX`) | 2, 3 | 3, 4 |
| minimap2 comparisons at once (`AMIPA_CMP_MAX_RUNNING`) | 2 | 3 |
| SQLite page cache per connection (`AMIPA_CACHE_MB`) | 64 MB | 128 MB |
| Upper bound of the arrays shared between workers (`AMIPA_SHARED_MB`) | 10 GB | 16 GB |
| Heap limit per worker (`AMIPA_WORKER_HEAP_MB`) | 3 GB | 4 GB |
| Copy sidecars and distill arrays into memory (`AMIPA_SIDECAR_MEM_MAX`, `AMIPA_DISTILL_MEM_MAX`) | no (0) | no (0) |
| Admission control (`AMIPA_ADMIT`), saving disabled (`AMIPA_READONLY`) | on | on |

The profile works as follows.

- Work is split over workers by kind: graph tiles, Linear computation, the other API requests that query the DB (inspector, gene lists, node search and similar), and ribbons and dot plots. The main thread only hands requests over. SQLite reads are synchronous, so a read on the main thread stops every request of every user while it runs.
- The Linear workers share one copy of the large per-DB arrays (5.6 GB for the HPRC v2 whole genome, 2.7 GB for v1). More workers do not add copies. Above `AMIPA_SHARED_MB`, the arrays of the DB used least recently are dropped.
- Some Linear workers are kept free for light requests (range rows, going to a location, following the graph), so that heavy computations such as the gene lane or the Bases level cannot occupy every worker.
- Waiting requests are handed to the workers taking turns between people. Requests that the page cancelled by moving the view are not computed.
- The number of requests one person has in progress and the length of each worker queue are capped. A request over a cap gets 503 with `X-Amipa-Busy: 1` and `Retry-After`; the page waits and retries it by itself.

Memory example (six DBs: chrY, ecoli50, fly16, human chr20–22, and the HPRC release 1 and 2 whole genomes):

| Item | Size |
|---|---|
| Shared arrays (after all six DBs were opened) | about 8.8 GB (5.6 GB of it HPRC v2) |
| SQLite page cache (bounded by threads (main and workers) × open DBs × `AMIPA_CACHE_MB`) | up to about 3.8 GB with the 8-core profile (10 threads × 6 DBs × 64 MB) |
| JavaScript heap (all workers) | under 1 GB |
| The rest | OS page cache, which sets how fast the DB is accessed |

If the DB is served from a network filesystem (NFS, Lustre and similar), keep `AMIPA_SIDECAR_MEM_MAX` and `AMIPA_DISTILL_MEM_MAX` at their defaults (copy into memory). Without the copies, Linear's disk access becomes random access over the network; on Lustre, Linear on chrY became more than ten times slower.

Requests imitating users (zooming and panning the graph, zooming through the Linear tiers, gene search, inspector, comparison, reads) were sent to the six DBs above by 2 to 20 simulated users at once. The four small DBs were on a local NVMe disk and the two whole genomes on Lustre; without the profile (the default) and with it ran side by side on the same machine at the same time on separate cores. Absolute values depend on the machine, so treat them as indicative. 95th-percentile response time (seconds, without → with the profile):

| Machine and users | Graph tiles | Linear window | Inspector | Reads |
|---|---|---|---|---|
| 8 cores, 10 users | 1.4 → 0.8 | 11.0 → 2.9 | 3.0 → 0.6 | 10.7 → 1.8 |
| 8 cores, 20 users | 8.5 → 0.9 | 128.9 → 14.6 | 71.3 → 22.5 | 61.3 → 27.6 |
| 16 cores, 10 users | 1.8 → 0.6 | 72.1 → 2.2 | 26.6 → 0.6 | 71.9 → 1.3 |
| 16 cores, 20 users | 5.8 → 0.3 | 56.7 → 1.8 | 7.7 → 0.9 | 27.4 → 0.9 |

The process peaked at 12 GB with the 8-core profile and 17 GB with the 16-core profile. With 8 cores and 32 GB, Linear waits grow once more than about ten people use Linear at the same time (p95 15 seconds with 20). If you expect more, use 16 cores and 64 GB.

`AMIPA_MAX_ROWS` and `AMIPA_FETCH_MS` cap a single request; a capped view is returned partially. If you cannot predict the number of users, also put a CDN or reverse-proxy rate limit in front.

## Deploying on Azure

A single VM is enough:

```
[browser] ──HTTPS──▶ [reverse proxy (TLS)] ──▶ [amipa-viewer container]
                                                └─ DB (local disk, read-only)
```

The full procedure (create the VM → transfer data → start → update → monitor → pre-launch checks) and the configuration files (`compose.yml`, `Caddyfile`, `cloud-init.yaml`, `setup.sh`, `update.sh`, `sync-bundle.sh`) are in [deploy/azure/](../../../deploy/azure/). The same approach applies to other clouds.

### Choosing disk and VM

- Put the DB on a managed disk (Premium SSD) with host caching set to ReadOnly. A read-only DB suits it well, and the VM's local NVMe acts as a cache. Host caching requires a size with a local temporary disk (`*ds_v5`, `*ads_v5`).
- Do not put the DB on Blob Storage, Azure Files or a FUSE mount.

| Serving | Data | VM | Data disk |
|---|---|---|---|
| chrY | 0.34 GB | B2as_v2 (2 vCPU / 8 GiB) | 32 GB |
| One chromosome (chr22) | 8.4 GB | D2ads_v5 (2 vCPU / 8 GiB; fits in RAM) | 64 GB |
| One whole genome (HPRC Minigraph-Cactus) | about 276 GB | E8ads_v5 (8 vCPU / 64 GiB) | P30 (1 TB) |
| Two whole genomes | about 630 GB | E8ads_v5 to E16ads_v5 | P40 (2 TB) |

Prices change; check the Azure Pricing Calculator and always set a budget alert.

### Steps

1. Create the VM (`az vm create`) and attach the data disk with `--caching ReadOnly`. Open only ports 80 and 443 and restrict SSH to your IP.
2. `cloud-init.yaml` (or `setup.sh` after the VM exists) installs Docker and mounts the data disk at `/data`. An existing filesystem is not reformatted (the DB is not erased).
3. Put `compose.yml`, `Caddyfile`, `update.sh` and a `.env` (image tag, domain, e-mail for the certificate, DB location) in `/opt/amipa/`.
4. Send the DB with `sync-bundle.sh <DB directory> <user@host>`. It uses rsync, so rerun the same command after an interruption. `-journal`, `-wal` and `work/` are not sent. A whole genome takes hours, so run it from somewhere that survives disconnection (such as a scheduler job).
5. Check before going public:

```bash
docker compose run --rm viewer check          # do not go public until RESULT: OK
sudo systemctl enable --now amipa
curl -s localhost/healthz                     # → ok
```

When renaming a DB, rename its sidecars to match (they are associated by name, as in `<db>.tiled`). To exercise the API, use `tests/run.sh api <DB name> <host:port>` from the repository. The first run is slow because the cache is cold; it also serves as a warm-up.

### Updating

Updating means changing the image tag; the DB is not touched.

```bash
ssh <host> /opt/amipa/update.sh ghcr.io/kamadahiroaki/amipa-viewer:<tag>
```

It pulls, restarts and checks `/healthz`. If it fails, the old tag is in `.env.bak`: `cp -f .env.bak .env && docker compose up -d`.

To replace a DB, do not overwrite it under the same name (open connections would break). Put the new one under a new name, run `check`, point users to it, then delete the old one. Do not leave old sidecars behind.

### Pre-launch checklist

- `AMIPA_READONLY=1` is in effect (`curl -X POST https://<host>/api/save_edits` returns 403)
- The DB is mounted `:ro`
- SSH is restricted to your IP
- `check` reports `RESULT: OK`
- A budget alert is set
- `/api/version` returns the right tag (it is the version stamp printed on figures)
- `AMIPA_PROFILE` matches the VM size (`docker compose exec viewer env | grep AMIPA_PROFILE`), and `AMIPA_ADMIN` is not set (`curl https://<host>/api/admin/stats` returns 404)
- Response with several simultaneous users has been tried

Use `GET /healthz` for liveness monitoring. To stop, `az vm deallocate` (VM billing stops, disk billing continues); to remove everything, `az group delete` (this deletes the DB too).
