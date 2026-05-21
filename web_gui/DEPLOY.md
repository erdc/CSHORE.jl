# Deploying the CSHORE.jl Web GUI on Fly.io

About 15 minutes of your time + $5/month for the smallest viable VM
(2 vCPU / 2 GB RAM). You get a public HTTPS URL and a 24/7 instance.

## One-time setup

1. **Install flyctl**
   ```bash
   brew install flyctl                            # macOS
   # or:
   curl -L https://fly.io/install.sh | sh         # Linux / WSL
   ```

2. **Create a Fly account** and add a credit card (you won't be charged
   for a single small machine — the free tier covers this — but Fly
   requires a card on file for verification).
   ```bash
   fly auth signup    # or `fly auth login` if you already have an account
   ```

3. **Reserve an app name.** The default name in `fly.toml` is
   `cshore-web`, which is probably already taken. Pick something
   unique and edit `app = "..."` at the top of `fly.toml`. Example:
   ```toml
   app = "cshore-yourname"
   ```

## Deploy

From the repo root:

```bash
fly launch --copy-config --no-deploy
```

This reads your `fly.toml`, registers the app, and stages a build
configuration. Don't let it overwrite the config — that's what
`--copy-config` is for. When prompted to "Would you like to set up a
database?" choose **No**. Set the region to whatever's closest to your
users (`iad` = Virginia, `sjc` = San Jose, `ams` = Amsterdam,
`yyz` = Toronto).

You then have two ways to build the Docker image.

### Local Docker build (recommended)

Fly's free-tier remote builder caps at ~2 GB RAM. The full Makie /
CairoMakie precompile peaks around 6-8 GB during compile and SIGKILL-
crashes inside that builder. The reliable workflow is to build the
image **on your laptop** (where you have plenty of RAM) and push the
finished image to Fly's registry:

```bash
fly deploy --local-only
```

Prereqs:
- **Docker Desktop running locally** (or any Docker daemon)
- **At least ~10 GB free disk** for the build artifacts
- **At least ~8 GB free RAM** during the build
- ~30-60 min for the first build (Julia + every transitive package
  resolving and precompiling). Subsequent builds reuse Docker layer
  cache and finish in 5-10 min.

On Apple Silicon (M-series Macs), Docker will cross-build for the
linux/amd64 architecture Fly runs. That's slower than a native build
(maybe 50 % overhead) but works fine — `fly deploy --local-only`
sets the platform flag automatically.

When the build finishes locally it pushes the image and tells Fly
to deploy it. The output ends with the app URL:

```
==> Building image with Docker
…  ~30-60 min …
==> Pushing image to fly: registry.fly.io/cshore-jl:deployment-xxxxxxx
==> Verifying deployment
✔ Machine 1a2b3c started
App URL: https://cshore-jl.fly.dev
```

### Remote builder (only with the memory-bounded Dockerfiles)

If you can't run Docker locally, switch `fly.toml`'s
`build.dockerfile` to either:

- `web_gui/Dockerfile.lazy-precompile` — installs packages only, no
  precompile. Build succeeds easily on the 2-GB builder. First HTTP
  request takes 10–20 min while Julia lazily compiles on the runtime
  VM (which you've already scaled to 4 GB).
- `web_gui/Dockerfile.chunked-precompile` — precompiles in 5
  memory-bounded chunks (1 worker per chunk). Slower build than
  lazy but the runtime warm-start is instant.

Then plain `fly deploy` works.

## Day-to-day operations

```bash
# View live logs (Genie's @info lines stream here)
fly logs

# Check machine status / IPs / region
fly status

# Restart after a config-only change
fly machine restart

# Resize if simulations are getting OOM-killed
fly scale memory 4096        # bump to 4 GB
fly scale vm shared-cpu-4x   # bump to 4 vCPU

# Roll back to the previous deploy
fly releases
fly releases revert <version>

# Stop everything (you stop being billed for the VM-hours)
fly machine stop
# Resume:
fly machine start
```

## Cost expectations

| Tier (machine size + memory) | Hourly | Monthly (24/7) |
| --- | --- | --- |
| `shared-cpu-1x` 256 MB *(too small for CSHORE)* | $0.00254 | ~$1.85 |
| `shared-cpu-2x` 2 GB *(matches `fly.toml`)* | ~$0.007 | ~$5 |
| `shared-cpu-4x` 4 GB *(comfortable for big runs)* | ~$0.014 | ~$10 |
| `performance-2x` 8 GB *(if you need real performance)* | ~$0.05 | ~$35 |

Fly bills per-second; if you stop the machine when you don't need it,
you pay for hours actually running. For a "send a link to a colleague,
let them poke at it" use case, leave it on — $5/mo isn't worth the
operational hassle of starting and stopping.

## Limitations on Fly.io (vs. your laptop)

1. **`runs/` directory is ephemeral.** Every restart wipes outputs.
   The base64-inlined plot URLs work fine since they're embedded in
   the HTML response. The "Export…" button (`open` / `xdg-open`)
   doesn't work because there's no desktop session — clicking it just
   prints an error to the status pane. Disabling it on Fly is a one-
   line UI guard if it bothers you.

2. **MP4 export depends on ffmpeg** — installed by the Dockerfile, so
   this *does* work. The MP4 file lives in the ephemeral `runs/` dir,
   though, so if you want the user to download it you'd add a Fly-side
   route or push it to S3 as a follow-up.

3. **No persistent secret token across deploys.** The Dockerfile doesn't
   carry over `.secret_token` between builds, so browser cookies from
   the previous deploy will fail to decrypt on the next one. The user
   sees `400 Bad Request` until they reload (which issues a new cookie).
   To make tokens survive deploys, mount a Fly Volume at
   `/app/web_gui/.secret_token` — see Fly's volumes docs.

4. **Auto-stop is disabled on purpose.** Julia cold-start under our
   stack is 60–120 seconds; scaling to zero means every visitor after
   an idle period sees a totally broken-looking page. Leave it running.
   On top of Julia's depot load, the app runs a `_warmup_pipeline()`
   on boot that executes a tiny synthetic CSHORE simulation so the
   first real user request doesn't trigger 30–90 s of JIT compile.
   Total cold-start is ~2–3 min; `fly.toml`'s health check uses a
   `grace_period = '5m0s'` so Fly doesn't kill the machine mid-warmup.
   Set env `WEBGUI_SKIP_WARMUP=1` to bypass (useful in local dev).

5. **One process, multi-thread.** Stipple holds reactive state in
   process memory, so you can't horizontally scale to multiple
   machines — they'd have inconsistent state. Vertical scale (more
   cores, more RAM) is the only knob. That's fine up to ~50 concurrent
   users on a single shared-cpu-4x.

## Hardening before exposing the URL publicly

If you'll publish the link beyond a few trusted users:

- **Reject pathological parameters server-side.** The current
  validation pipeline catches typos but not abuse. Add a hard cap on
  `duration_h / dx_m^2` so a malicious user can't queue a 10-day run
  on a 1 cm grid and lock the VM for hours.
- **Add a rate limiter** — Genie has middleware support; even a basic
  "1 run per minute per IP" stops most abuse.
- **Janitor cron** — the `runs/` directory grows forever otherwise.
  A 10-line `fly ssh console`-launchable cleanup script handles it.

## If the deploy fails

| Symptom | Cause | Fix |
| --- | --- | --- |
| "fatal: lookup app: Could not find App" | App name not registered | `fly apps create cshore-yourname` |
| "Error: failed to fetch an image" | Builder ran out of disk | `fly machine create --region iad`, retry |
| Build hangs on "Pkg.instantiate" for > 25 min | Network slow | Wait. First-time precompile is genuinely slow. |
| **Build killed at "Precompiling CairoMakie"** / SIGKILL / no Julia error | **OOM on remote builder** — CairoMakie peaks at 3-4 GB | **Use one of the alternate Dockerfiles below** |
| `Failed to precompile [Pkg]` with a real Julia error | Genuine compatibility issue | Pin a different version in `Manifest.toml` |
| HTTP 500 on every request after deploy | App crashed at boot | `fly logs` — look for ERROR / LoadError near the top |
| Page loads but is blank | WebSocket blocked by proxy | Check `fly logs` for HTTP 101 (Switching Protocols). If absent, file an issue. |
| OOMKilled at runtime | Runtime 2 GB too small | `fly scale memory 4096` |

## Alternate Dockerfiles for build-memory issues

The default `Dockerfile` precompiles every dep at build time in one
shot, which peaks at 3-4 GB of memory. Fly's default remote builder
has only 2 GB, so on a fresh deploy you may see the build job killed
without a clear error message.

Two alternates are provided in this directory:

| File | When to use | Cost |
|---|---|---|
| `Dockerfile.chunked-precompile` | **Try this first.** Splits precompile into 5 sequential chunks so peak memory stays ~1.5 GB per chunk. Image still has fully-precompiled deps. | Build is ~2-3 min slower than the default; first request is fast. |
| `Dockerfile.lazy-precompile` | **Fallback if chunked also OOMs.** Skips precompile entirely; the first incoming request triggers all the compile work. | Build is ~10 min faster; first request after deploy takes 5-15 min, every subsequent request is fast. |

To switch, either:

```bash
# Option 1: replace the default Dockerfile
cp web_gui/Dockerfile.chunked-precompile web_gui/Dockerfile
fly deploy

# Option 2: point fly.toml at the alternate
# Edit fly.toml's [build] section:
#   dockerfile = "web_gui/Dockerfile.chunked-precompile"
fly deploy
```

If even the chunked version fails, use the lazy one. The first request
to the deployed app will hang for 5-15 minutes while Julia compiles in
the background, but after that the app is fully responsive and stays
warm as long as the machine doesn't restart.
