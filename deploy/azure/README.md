# Deploying AMIPA on Azure

[日本語](README.ja.md)

Steps and configuration files for serving the AMIPA viewer on the internet from a single Azure VM. They also work for whole-genome databases. A summary is in [Serving › Deploying on Azure](../../docs/en/setup/05-serve.md#deploying-on-azure).

- One VM. The viewer reads the SQLite files directly, so no database server is needed.
- Updating means replacing the image with `update.sh`; the databases are not touched.
- A public instance blocks writes twice: `AMIPA_READONLY=1` and a read-only (`:ro`) mount of the databases.

Creating the VM takes about 15 minutes; transferring a whole-genome database takes a few hours.

| File | Purpose |
|---|---|
| `cloud-init.yaml` | Installs Docker and mounts the data disk at `/data` when the VM is created |
| `setup.sh` | Does the same as `cloud-init.yaml` on an existing VM |
| `compose.yml` | The viewer container and Caddy (HTTPS) |
| `Caddyfile` | Automatic TLS certificates, compression, access log |
| `update.sh` | Switches the image tag and restarts |
| `sync-bundle.sh` | Sends a database directory to the VM with rsync |

## 0. Choosing storage

The viewer's load is dominated by 4 KB random reads, so the number of reads and the IOPS directly set the response time.

- Put the databases on a managed disk (Premium SSD) with host caching set to ReadOnly. The databases are read-only, so this works well and the VM's local NVMe acts as a cache. Host caching needs a size with a local temporary disk (`*ds_v5`, `*ads_v5`).
- Do not put the databases on Blob Storage, Azure Files or a FUSE mount. Every small read then pays a network round trip, which is orders of magnitude slower.
- RAM acts as page cache. The whole database need not fit; the frequently read pages stay.

## 1. Sizing

| What you serve | Data | VM | Data disk |
|---|---|---|---|
| chrY | 0.34 GB | B2as_v2 (2 vCPU / 8 GiB) | 32 GB |
| One chromosome (chr22) | 8.4 GB | D2ads_v5 (2 vCPU / 8 GiB; fits in RAM) | 64 GB |
| One whole genome (HPRC Minigraph-Cactus) | about 276 GB | E8ads_v5 (8 vCPU / 64 GiB) | P30 (1 TB) |
| Two whole genomes | about 630 GB | E8ads_v5 to E16ads_v5 | P40 (2 TB) |

Prices change; check the [Azure Pricing Calculator](https://azure.microsoft.com/pricing/calculator/). Always set a budget alert (§8).

## 2. Create the VM

```bash
# Variables (adjust)
RG=amipa-rg; LOC=japaneast; VM=amipa-vm; DNS=<dns-label>      # → <dns-label>.japaneast.cloudapp.azure.com
SIZE=Standard_E8ads_v5

az group create -n $RG -l $LOC

az vm create -g $RG -n $VM \
  --image Ubuntu2404 --size $SIZE \
  --admin-username azureuser --ssh-key-values ~/.ssh/id_ed25519.pub \
  --public-ip-address-dns-name $DNS \
  --public-ip-sku Standard \
  --os-disk-size-gb 64 \
  --custom-data cloud-init.yaml

# Data disk (Premium SSD, host caching = ReadOnly)
az disk create -g $RG -n amipa-data --size-gb 1024 --sku Premium_LRS
az vm disk attach -g $RG --vm-name $VM --name amipa-data --caching ReadOnly

# Open only 80 and 443; restrict SSH to your own IP
az vm open-port -g $RG -n $VM --port 80  --priority 1001
az vm open-port -g $RG -n $VM --port 443 --priority 1002
MYIP=$(curl -s https://api.ipify.org)
az network nsg rule update -g $RG --nsg-name ${VM}NSG -n default-allow-ssh --source-address-prefixes $MYIP
```

`cloud-init.yaml` installs Docker and mounts the data disk at `/data`. If the disk already has a filesystem it is not recreated (the databases are kept).

### If custom data is rejected

Pasting `cloud-init.yaml` into "Custom data" in the portal can fail validation. Create a plain VM and run the same steps afterwards:

```bash
scp deploy/azure/setup.sh azureuser@<host>:
ssh azureuser@<host> 'sudo bash setup.sh'
```

It does not run `mkfs` on a disk that already has a filesystem, so it is safe on a running VM.

## 3. Install the configuration

```bash
HOST=azureuser@${DNS}.${LOC}.cloudapp.azure.com
ssh $HOST 'sudo mkdir -p /opt/amipa && sudo chown azureuser /opt/amipa'
scp compose.yml Caddyfile update.sh $HOST:/opt/amipa/
ssh $HOST 'chmod +x /opt/amipa/update.sh'

# Create .env
ssh $HOST 'cat > /opt/amipa/.env' <<EOF
AMIPA_IMAGE=ghcr.io/kamadahiroaki/amipa-viewer:<tag>
AMIPA_DOMAIN=${DNS}.${LOC}.cloudapp.azure.com
AMIPA_ACME_EMAIL=<address for certificate notices>
AMIPA_DATA=/data/bundles
AMIPA_PROFILE=demo-8c32g
EOF
```

Match `AMIPA_PROFILE` to the VM (`demo-8c32g` for 8 cores and 32 GB or more, `demo-16c64g` for 16 cores and 64 GB or more); see [Serving › Several users at once](../../docs/en/setup/05-serve.md#several-users-at-once). The image is pulled from GitHub Container Registry (`ghcr.io/kamadahiroaki/amipa-viewer`) without authentication; for tags see [Installation](../../docs/en/setup/01-install.md).

## 4. Transfer the data

Use `sync-bundle.sh`. It uses rsync, so after an interruption the same command resumes. A whole genome takes hours, so run it from somewhere that survives disconnection (a scheduler job, `tmux`).

```bash
# Send the whole database directory (the --out of amipa prep); work/ is skipped
deploy/azure/sync-bundle.sh /path/to/graph.amipa azureuser@<host> /data/bundles
# If your key has a non-default name, prefix SSH_KEY=~/.ssh/<key>
```

- If you name a database file (`*.db`), its sidecars (`<db>.*` files and `.distill/`) and `reads/` are sent with it.
- `-journal`, `-wal` and `-shm` files are not sent (so no half-written state is carried over).
- At 30 MB/s, 276 GB takes about 2.6 hours; at 100 MB/s about 45 minutes.
- If you rename a database after sending it, rename its sidecars to match (they are associated by name, as in `<db>.tiled`).

## 5. Start and check

```bash
ssh $HOST
cd /opt/amipa
docker compose run --rm viewer check          # checks the databases and sidecars (seconds; no full scan)
sudo systemctl enable --now amipa             # docker compose up -d under systemd
curl -s localhost/healthz                     # → ok
curl -s https://<host>/api/version
```

Do not go public until `check` reports `RESULT: OK`. Common findings:

- `空間索引（.tiled サイドカー）が無い` (no `.tiled` sidecar): the database cannot be opened. A sidecar was not sent or not renamed
- `.distill が無い/不完全` (`.distill` missing or incomplete): Linear's Bases level is unavailable. Not sent

(The messages of `check` are in Japanese.)

## 6. Right after startup

- Leave `AMIPA_PREWARM` unset. By default the viewer prewarms only databases on network filesystems, not on managed disks. A whole-genome database does not fit in RAM, and prewarming would use disk bandwidth while users are working.
- Instead, open frequently viewed places a few times; the frequently read pages stay in page cache.
- A single-chromosome database fits in RAM, so `AMIPA_PREWARM=<db name>` is fine there.

## 7. Updating

```bash
ssh $HOST /opt/amipa/update.sh ghcr.io/kamadahiroaki/amipa-viewer:<tag>
```

It pulls, restarts and checks `/healthz`. If it fails, the old tag is in `.env.bak`: `cp -f .env.bak .env && docker compose up -d`. The databases are not touched.

To replace a database (after rebuilding it):

1. Send it under a new name to `/data/bundles` (keep the old one)
2. Check it with `docker compose run --rm viewer check <new db>`
3. Point users to the new database, then delete the old one with its sidecars (sidecars are matched by name; a stale one attached to another database shows wrong data)

Never overwrite a database under the same name (open connections break).

## 8. Monitoring and cost

```bash
# Budget alert
az consumption budget create --budget-name amipa-monthly --amount <monthly limit> --time-grain Monthly \
  --category Cost --resource-group $RG --start-date $(date +%Y-%m-01)
```

- Liveness: `GET /healthz` (does not touch the databases, so it answers even when heavy requests are queued)
- Logs: Caddy's access log (`access.log` in Caddy's data volume) and `docker compose logs`
- To pause: `az vm deallocate -g $RG -n $VM` (VM charges stop; disk charges continue)
- To remove everything: `az group delete -n $RG` (the databases are deleted too)

## 9. Pre-launch checklist

- [ ] `AMIPA_READONLY=1` is in effect (`curl -X POST https://<host>/api/save_edits` returns 403)
- [ ] The databases are mounted `:ro`
- [ ] SSH is restricted to your IP
- [ ] `check` reports `RESULT: OK`
- [ ] A budget alert is set
- [ ] `/api/version` returns the right tag (it is stamped on exported figures)
- [ ] `AMIPA_PROFILE` matches the VM size
- [ ] Response with several simultaneous users has been checked

## 10. Notes

- If you cannot predict the number of users, put a CDN (Cloudflare or similar) or a rate limit in front (see the comment at the end of `Caddyfile`). Per-request limits are `AMIPA_MAX_ROWS` and `AMIPA_FETCH_MS` ([Viewer configuration](../../docs/en/reference/viewer-config.md)).
- The first view of an uncached region of a whole genome can take hundreds of random reads. Host caching (ReadOnly) and RAM reduce this.
- A database cannot be replaced without downtime under the same name; always place it under a new name and switch.
