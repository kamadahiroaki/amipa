# Viewer server settings

[日本語](../../ja/reference/viewer-config.md)

The viewer server (`amipa serve`) is configured with environment variables: `-e NAME=value` for Docker, `--env NAME=value` (or `APPTAINERENV_NAME`) for Apptainer. For how to set up a public instance, see [Serving publicly](../setup/05-serve.md).

## Basics

| Variable | Default | Meaning |
|---|---|---|
| `DB_DIR` | `/data` (image) | Where DBs are. Every `*.db` in it is listed |
| `PORT` | `3001` | Listening port |
| `SESSION_DIR` | `/tmp/amipa-sessions` (image) | Where shared-URL states are stored; the viewer's only write location. Mount a writable volume to keep them |
| `AMIPA_READONLY` | off | `1` (or `true`) forbids saving node edits to the DB. Always set it on public instances |

## Speed and memory

| Variable | Default | Meaning |
|---|---|---|
| `AMIPA_PREWARM` | automatic | Scan DBs sequentially at startup to load them into the page cache. Unset (or `auto`): only when the DB directory is on a network filesystem. `<DB name>,...`: only those DBs. `off` (`0`, `false`): disabled |
| `AMIPA_PREWARM_ON_OPEN` | off | `1` also prewarms when switching DBs |
| `AMIPA_PREWARM_MIN_MBPS` | 300 | Give up if the sequential scan is slower than this (MB/s) |
| `AMIPA_PREWARM_MIN_BYTES` | 4 GiB | DBs smaller than this are not prewarmed |
| `AMIPA_TRAV_PREWARM` | `1` | Load a large Linear index (`.trav`) in the background before opening it. `0` disables |
| `AMIPA_CACHE_MB` | 64 (512 for DBs of 20 GB or more) | SQLite page cache per connection (MB). Lower it on small-memory machines |
| `AMIPA_DB_WORKERS` | 2 | Number of DB access workers. More allow parallel queries, but each has its own page cache |
| `AMIPA_MMAP_BYTES` | 0 (off) | SQLite mmap size (bytes) |
| `AMIPA_GZIP_LEVEL` | 1 | gzip level for responses (0 disables compression) |

## Several users at once

These decide how work is spread over threads when several people use one server. `AMIPA_PROFILE` sets all of them at once; a variable you set yourself always wins over the profile. The measurements behind the values are summarized in [Serving publicly](../setup/05-serve.md#several-users-at-once).

| Variable | Default | Meaning |
|---|---|---|
| `AMIPA_PROFILE` | unset | `demo-8c32g` (8 cores, 32 GB) or `demo-16c64g` (16 cores, 64 GB) fills in the variables of this section with the values in the table of [Serving publicly](../setup/05-serve.md#several-users-at-once). `local` (or unset) keeps the single-user defaults |
| `AMIPA_TRAV_WORKERS` | 1 | Number of Linear compute workers. The large per-DB arrays are shared between them, so more workers add little memory |
| `AMIPA_ROUTE_WORKERS` | 0 | Number of workers for the API requests that otherwise query the DB on the main thread (inspector, gene lists, node search and similar). 0 runs them on the main thread as before |
| `AMIPA_SHARED_MB` | 0 (no limit) | Upper bound (MB) for the per-DB arrays that the workers share. When it is exceeded, the arrays of the DB used least recently are dropped and loaded again when that DB is next opened |
| `AMIPA_WORKER_HEAP_MB` | unset | V8 heap limit per worker (MB). A worker that exceeds it stops and is recreated; the server keeps running, and the requests that were waiting on that worker get 503 |
| `AMIPA_SIDECAR_MEM_MAX` | 1,000,000,000 | Sidecars (`.trav`, `.genes`, `.refx`) up to this size (bytes) are copied into memory, once per worker. 0 keeps them on disk, accessed through the shared OS page cache. Use 0 on a local SSD with several workers |
| `AMIPA_DISTILL_MEM_MAX` | 2,000,000,000 | Same for the path token arrays of the distill directory (bytes). 0 keeps them on disk |
| `AMIPA_XTILES_CACHE_MB` | 64 | Decoded Linear tiles kept per DB and per worker (MB) |
| `AMIPA_PY_EXEC_MAX` | 4 | Number of read-lookup Python processes (`reads_query.py`) that may run at once; further requests wait their turn |
| `AMIPA_CMP_MAX_RUNNING` | 2 | Number of minimap2 comparisons that may run at once; further requests are answered "busy" |
| `AMIPA_ADMIT` | `1` | Admission control. Each person may have only a limited number of requests of each kind in progress, and new requests are refused while a worker queue is long. Refused requests get 503 with `X-Amipa-Busy: 1` and `Retry-After`, and the page retries them by itself. `0` only counts |
| `AMIPA_CLIENT_TILE_MAX`, `_TRAV_MAX`, `_BG_MAX`, `_CMP_MAX`, `_PY_MAX`, `_MAIN_MAX` | 24, 16, 6, 1, 3, 24 | Requests per person in progress at once, by kind (graph tiles, Linear, ribbons and routes, comparison, Python, everything else). 0 means no limit |
| `AMIPA_QUEUE_PER_WORKER` | 24 | Waiting requests per worker above which new requests of that kind are refused |
| `AMIPA_RETRY_AFTER_S` | 2 | Value of `Retry-After` on a refused request (seconds) |
| `AMIPA_TRUST_PROXY` | off | `1` identifies people by the first address in `X-Forwarded-For` when the page does not send its own tab identifier. Set it only behind your own reverse proxy |
| `AMIPA_ADMIN` | off | `1` opens `GET /api/admin/stats` and `GET /api/admin/mem` (see below). Do not open them on a public server, or block `/api/admin` at the reverse proxy |

The page sends a random identifier per browser tab in `X-Amipa-Client`. The server uses it only to take turns between people and to count their requests; it is not stored.

## Per-request limits

These keep one heavy request from blocking everything. A response that hits a limit is returned partially (Linear requests return 503 with the reason, which the panel shows in its status line).

| Variable | Default | Meaning |
|---|---|---|
| `AMIPA_MAX_ROWS` | 1,000,000 | Maximum rows returned per request (memory protection) |
| `AMIPA_FETCH_MS` | 300,000 (5 min) | Time limit per request (ms) |
| `AMIPA_TERMINATE_GRACE_MS` | 10,000 | Grace period before a worker is recreated when a cancelled request does not return (ms) |
| `AMIPA_TRAV_OP_MS` | 120,000 (2 min) | Compute time limit per Linear request (ms). A request over the limit is stopped and returns 503 with the reason. 0 disables the limit |
| `AMIPA_TRAV_BG_MS` | 120,000 | Limit for deferred Linear requests (whole-view range, gene density, atom counts and similar) (ms) |
| `AMIPA_TRAV_GRACE_MS` | 15,000 | Grace period before the Linear compute worker is recreated when a request does not stop after its limit or cancellation (ms) |
| `AMIPA_KEEPALIVE_MS` | 65,000 | Time before an idle keep-alive connection is closed (ms) |

`deploy/azure/compose.yml` uses `AMIPA_MAX_ROWS=400000` and `AMIPA_FETCH_MS=20000` as defaults for public serving.

## Base alignment

The alignment at the Bases level of Linear is computed by resident Python processes.

| Variable | Default | Meaning |
|---|---|---|
| `AMIPA_PY_RUNNERS` | 2 | Number of resident Python processes. They start with the server and import numpy in advance (on network filesystems the import alone can take tens of seconds) |
| `AMIPA_MSA_TIMEOUT_MS` | 30,000 | Time limit per alignment (ms) |
| `AMIPA_PYTHON` | `python3` (image) | Python to use |

## Logging

| Variable | Default | Meaning |
|---|---|---|
| `AMIPA_SLOWLOG_MS` | 500 | Log one line for each API request slower than this (ms). 0 disables |

## Status endpoints

| URL | Content |
|---|---|
| `GET /healthz` | Returns `ok`. Does not touch the DB, so it answers even while heavy requests are running |
| `GET /api/version` | Version stamp, read-only flag (`readonly`), available features per DB |
| `GET /api/prewarm?db=<name>` | Prewarm progress |
| `GET /api/admin/stats` | Only with `AMIPA_ADMIN=1`. Worker queues, requests in progress per kind, refused requests, main-thread time per route, event-loop delay. `?reset=1` resets the event-loop counters |
| `GET /api/admin/mem` | Only with `AMIPA_ADMIN=1`. Memory per thread and per DB (shared arrays, caches), and child processes. `?gc=1` collects garbage first (only when node runs with `--expose-gc`) |
