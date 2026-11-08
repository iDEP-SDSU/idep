# Hosting Shiny apps and other services behind one nginx: a playbook

A general framework for one server that hosts many Shiny apps (via ShinyProxy)
alongside static pages and non-Shiny services (an API, a FastAPI/Flask app, a
docs site), all under one domain with one TLS certificate. Names are
placeholders: `<app>`, `<svc>`, `example.org`, `stack.sh`.

## 1. Strategy

1. **One container per user session.** ShinyProxy (a JAR on the host) starts a
   Docker container for each visitor and reaps it after the tab closes. No shared
   R process, so one user's crash or OOM never touches another.
2. **nginx is the only way in.** It terminates TLS and routes by path to one of
   three kinds of backend (below). Everything else binds `127.0.0.1`.
3. **Three kinds of backend, one nginx:**
   - Shiny apps -> ShinyProxy on `127.0.0.1:8080`
   - Static pages -> files on disk
   - Other services (own compose, own repo) -> a loopback port, e.g. `127.0.0.1:8000`
4. **Two tiers of Shiny app.**
   - *current*: tracks the latest image, with a pre-warmed pool for fast starts.
   - *legacy*: pinned to a dated image, no pool, zero idle cost.
     Old versions stay reproducible when the current image is upgraded.
5. **Versioned URLs never change.** `/<app>250/` always serves that version;
   `/<app>/` is an nginx alias onto the current one. A release adds a spec and
   moves the alias; it never edits an old spec.
6. **One script is the entry point.** systemd runs the same script for reboot
   survival and crash recovery.
7. **Limits at three levels:** per-container memory and a global seat cap
   (ShinyProxy), a total memory budget (systemd slice), rate-limited session
   starts (nginx).

```
:443 nginx (container, --network host)          :80 -> https (+ ACME challenge)
   |  /                    -> static files on disk
   |  /<app>/, /<app>250/  -> 127.0.0.1:8080/app/<id>/      ShinyProxy
   |  /<svc>/              -> 127.0.0.1:8000/               any other service
   |  unmatched            -> 127.0.0.1:8080                ShinyProxy's own /js, /api
   v
:8080 ShinyProxy (JAR on host) --docker.sock--> one container per session
```

## 2. Layout

```
<repo>/
  Dockerfile                 webapp image (rocker/shiny + R packages)
  apps/<app>250/             one dir per app version
  site/                      static pages
  shinyproxy/
    application.yml          Shiny app specs: the source of truth for what runs
    nginx/nginx.conf         all routing, TLS, rate limits
    stack.sh                 only entry point: start|stop|status|check|pin|update|unit
    shinyproxy.service.in    systemd template
    memory-cap.sh            total-memory budget, once per host
    templates/               ShinyProxy page overrides
    shinyproxy-<ver>.jar     gitignored
```

Other services live in their own repo and compose file. nginx only needs their
loopback port.

## 3. ShinyProxy `application.yml`

### Global block

```yaml
proxy:
  title: My Apps
  port: 8080
  authentication: none
  hide-navbar: true
  template-path: ./templates/
  container-backend: docker
  docker:
    url: unix:///var/run/docker.sock
    internal-networking: false      # proxy is on the host; containers publish
                                    # a port and are reached on localhost
  container-wait-time: 180000
  heartbeat-rate: 10000
  heartbeat-timeout: 900000         # reclaim 15 min after the tab closes
  max-total-instances: 200          # counts SEATS (users) across all specs; the
                                    # only cap on concurrent sessions
  specs: [ ... ]

server:
  address: 127.0.0.1                # else the JAR listens on every interface
  forward-headers-strategy: native  # honour nginx's X-Forwarded-Proto
management:
  server:
    address: 127.0.0.1              # actuator on :9090, loopback only
logging:
  file:
    name: shinyproxy.log            # logback rolls, gzips and prunes it
```

### Current tier: warm pool, latest image

```yaml
- id: app250
  display-name: App 2.50
  container-image: webapp:latest
  container-cmd: [R, -e, 'myapp::run_app(options = list(host = "0.0.0.0", port = 3838))']
  port: 3838
  container-volumes:
    - ${STACK_ROOT}/<some-dir>:/srv/<some-dir>:ro   # bind-mount what the app needs
  container-memory-limit: 15g       # a cap, not a reservation
  minimum-seats-available: 6        # floor on FREE seats; setting it enables the pool
  seats-per-container: 1            # one user per R process
  allow-container-re-use: false     # fresh R process per user
  scale-down-delay: 5               # burst containers linger 5 min
```

### Legacy tier: a YAML anchor, then a few lines per app

```yaml
- &legacy
  id: app210
  display-name: App 2.10
  container-image: webapp:2026               # pinned on purpose
  container-cmd: [R, -e, 'shiny::runApp("/srv/apps/app210", host = "0.0.0.0", port = 3838)']
  port: 3838
  container-volumes:
    - ${STACK_ROOT}/apps:/srv/apps:ro        # whole tree, see below
  container-memory-limit: 15g
  seats-per-container: 1
  allow-container-re-use: false
  # no minimum-seats-available => no pool => zero idle cost

- <<: *legacy
  id: app20
  display-name: App 2.0
  container-cmd: [R, -e, 'shiny::runApp("/srv/apps/app20", host = "0.0.0.0", port = 3838)']
  minimum-seats-available: 2                 # a busy old version earns a small pool
```

Decisions behind this:

- **`${STACK_ROOT}`**: `stack.sh` exports it as the checkout path and Spring
  resolves it, so nothing hardcodes a path or user.
- **`seats-per-container` does nothing unless `minimum-seats-available` is set.**
  ShinyProxy only uses its sharing dispatcher when the latter is set. Keep it
  at 1, or a pooled spec would silently put several users on one R process.
- **`allow-container-re-use: false` is only valid with `seats-per-container: 1`.**
- **Spec ids carry the version** (`app250`) so nginx can alias `/app/` to one.
- **Env vars may not reach R.** If the image's `Renviron.site` sets a variable,
  it overrides the container env; set it with `Sys.setenv()` inside
  `container-cmd`.
- **Old apps with relative paths:** `shiny::runApp(dir)` sets the working
  directory to `dir`, as shiny-server did. Mounting the whole apps tree keeps
  relative paths such as `../shared/` working unchanged.

### Sizing pools from data, not peak concurrency

A pool only has to cover the boot of a *replacement* seat, so size it from the
arrival rate: replay a day of seat claims against a simulated pool, and check it
still holds with boot time tripled.

```sh
grep -c "Seat claimed.*specId=app250" shinyproxy.log
# apps that look idle but have traffic (discard health-check bursts first):
grep "Starting proxy" shinyproxy.log | grep -oP 'specId=\K\w+' | sort | uniq -c | sort -rn
```

## 4. nginx

nginx runs as a container with `--network host`.

```nginx
upstream shinyproxy { server 127.0.0.1:8080; keepalive 32; }
map $http_upgrade $connection_upgrade { default upgrade; '' close; }

server {                                       # :80
    listen 80 default_server;
    location /.well-known/acme-challenge/ { root /srv/acme; }   # before the redirect
    location / { return 301 https://$host$request_uri; }
}

server {                                       # :443
    listen 443 ssl default_server;
    http2 on;
    include /etc/nginx/tls.conf;               # written by stack.sh start
    add_header Strict-Transport-Security "max-age=31536000" always;
    client_max_body_size 1024m;

    # Shiny holds a websocket for the whole session
    proxy_http_version 1.1;
    proxy_set_header Upgrade           $http_upgrade;
    proxy_set_header Connection        $connection_upgrade;
    proxy_set_header Host              $host;
    proxy_set_header X-Forwarded-For   $proxy_add_x_forwarded_for;
    proxy_set_header X-Forwarded-Proto $scheme;
    proxy_read_timeout 3600s;
    proxy_send_timeout 3600s;
    proxy_buffering off;

    # --- Shiny apps: current alias + permanent versioned URL
    location = /app    { return 301 /app/; }
    location = /app250 { return 301 /app250/; }
    location /app/     { proxy_pass http://shinyproxy/app/app250/; }
    location /app250/  { proxy_pass http://shinyproxy/app/app250/; }

    # --- A non-Shiny service on a loopback port (prefix stripped)
    location = /svc { return 301 /svc/; }
    location /svc/  { proxy_pass http://127.0.0.1:8000/; }

    # --- Static pages, with fallthrough to ShinyProxy
    root /srv/site;
    location / { try_files $uri $uri/ $uri.html @shinyproxy; }
    location @shinyproxy { proxy_pass http://shinyproxy; }
}
```

Notes:

- **Per Shiny app, two lines:** a redirect so the trailing slash is always
  present, and a `proxy_pass` onto `/app/<id>/`. ShinyProxy has no per-app URL
  setting (`target-path` is the path inside the container), so nginx does the
  mapping.
- **Do not enable `track-app-url`.** `/app/` is a real proxy pass, not a
  redirect, and works because every asset ShinyProxy emits is rooted at `/`.
  That setting would rewrite the address bar to `/app/app250/`.
- **The `@shinyproxy` fallback** lets static files and ShinyProxy share the
  root. ShinyProxy's own `/js/`, `/css/` and `/api/` live in the JAR, never
  collide with files on disk, and never need listing.
- **Adding a non-Shiny service** is two nginx lines plus a reload (below). Its
  container publishes `127.0.0.1:<port>` only, and it needs to know its URL
  prefix if it builds links (for example a FastAPI `root_path` setting).
- **Websocket headers are set server-wide** so any service that needs them
  works without extra config. Per-location `proxy_set_header` lines would
  replace, not extend, the inherited ones.
- **Editing routes needs no restart:**

```bash
docker run --rm "${mounts[@]}" nginx:1.31-alpine nginx -t   # validate first
docker exec sp-nginx nginx -s reload
```

### Rate-limit session starts

With `authentication: none`, a client that drops its cookie is a new user on
every request and could start containers until `max-total-instances` runs out.
Limit only the requests that start one:

```nginx
map $request_method $app_start_key { POST $binary_remote_addr; default ''; }
limit_req_zone $app_start_key      zone=app_start:10m  rate=20r/m;
limit_req_zone $binary_remote_addr zone=app_direct:10m rate=20r/m;
limit_req_status 429;

location /app_i/     { limit_req zone=app_start  burst=40 delay=20; proxy_pass http://shinyproxy; }
location /api/proxy  { limit_req zone=app_start  burst=40 delay=20; proxy_pass http://shinyproxy; }
location /app_direct { limit_req zone=app_direct burst=40 delay=20; proxy_pass http://shinyproxy; }
```

An empty key is not counted, so status polling is free. A classroom behind one
NAT address fits inside the burst.

## 5. TLS

One certificate on nginx covers every backend. Let's Encrypt via certbot:

```bash
sudo certbot certonly --webroot -w /var/www/certbot -d example.org
sudo tee /etc/letsencrypt/renewal-hooks/deploy/reload-nginx.sh >/dev/null <<'EOF'
#!/bin/sh
docker exec sp-nginx nginx -s reload
EOF
sudo chmod +x /etc/letsencrypt/renewal-hooks/deploy/reload-nginx.sh
```

In `stack.sh start`:

```bash
# Mount the whole tree read-only, not the two files. certbot re-points the
# live/ symlinks on renewal; Docker resolves a symlink once at mount time, so
# a file mount would keep serving the old cert until a restart.
tls_mounts=(-v /etc/letsencrypt:/etc/letsencrypt:ro -v /var/www/certbot:/srv/acme:ro)
printf 'ssl_certificate     /etc/letsencrypt/live/%s/fullchain.pem;\nssl_certificate_key /etc/letsencrypt/live/%s/privkey.pem;\n' \
    "$DOMAIN" "$DOMAIN" > tls.conf
```

Port 80 must stay reachable from the internet for renewal. Have `status` print
the expiry of what nginx actually serves and fail under 14 days. Support a
fixed `CERT_PEM`/`CERT_KEY` pair as a fallback for hosts without certbot.

## 6. The entry-point script (`stack.sh`)

```bash
set -u
cd "$(dirname "$(readlink -f "$0")")"
export STACK_ROOT=$(cd .. && pwd)          # ${STACK_ROOT} in application.yml
NGINX_IMAGE=nginx:1.31-alpine              # pinned: latest is mainline and moves
JAVA_OPTS=${JAVA_OPTS:--Xmx2g}             # else heap grows to 1/4 of host RAM

# start: fail now, not on every app launch, if a pinned image is missing
for img in $(grep -oP '^\s*container-image:\s*\K\S+' application.yml | sort -u); do
    docker image inspect "$img" >/dev/null 2>&1 || die "image $img not found"
done

# start: a crashed ShinyProxy leaves containers behind and a new one does not
# adopt them. Sweep by label.
app_containers() { docker ps -aq --filter "label=openanalytics.eu/sp-proxy-id"; }
app_containers | xargs -r docker rm -f

# start: detach the JVM so it is the only process in the service cgroup
setsid nohup "$JAVA" $JAVA_OPTS -jar "$jar" > startup.log 2>&1 < /dev/null &
echo $! > shinyproxy.pid

# start: validate nginx.conf BEFORE touching the running nginx
docker run --rm "${nginx_mounts[@]}" "$NGINX_IMAGE" nginx -t || die "nginx.conf failed validation"
docker rm -f sp-nginx
docker run -d --name sp-nginx --network host --restart unless-stopped \
    "${nginx_mounts[@]}" "$NGINX_IMAGE"

# stop: nginx first, so no request lands on a half-stopped ShinyProxy
```

Subcommands: `status`, `logs`, `check <id|all>`, `pin <tag>`, `update [--pull]`,
`unit`.

- **`check` is the real health check.** A plain `curl` of an app URL returns
  ShinyProxy's loading page with 200 before the container exists. `check` POSTs
  to start a session, polls until R serves HTML, times it, and releases the seat.
- **`pin <tag>`** is `docker tag webapp:latest webapp:<tag>`.
- **`update`** tags the outgoing image `webapp:pre-<date>`, rebuilds or pulls,
  then restarts through `systemctl` if the unit is active. Running containers
  keep the old image otherwise.
- `start`/`stop`/`restart` refuse to run while the systemd unit is active, so
  systemd and the script never race.
- `status` should check ShinyProxy, nginx, container count and memory, the
  static site, and certificate expiry. Add a line for each extra service.

## 7. systemd: reboot survival and crash recovery

Without a unit nginx comes back after a reboot (`--restart unless-stopped`) but
the JAR does not, and :443 answers 502. The unit is a template because systemd
cannot expand variables in `User=` or `WorkingDirectory=`; `./stack.sh unit`
fills in `@USER@` and `@DIR@`.

```ini
[Unit]
Description=ShinyProxy stack
Requires=docker.service
After=docker.service network-online.target
Wants=network-online.target

[Service]
Type=forking
User=@USER@
Group=docker
WorkingDirectory=@DIR@
ExecStart=/bin/bash @DIR@/stack.sh start   # via bash: SELinux-safe from a checkout
ExecStop=/bin/bash @DIR@/stack.sh stop
Restart=on-failure
RestartSec=5
SuccessExitStatus=143
OOMScoreAdjust=-900          # if memory runs out, kill an R container, not the proxy
TimeoutStartSec=600
TimeoutStopSec=180

[Install]
WantedBy=multi-user.target
```

```bash
./stack.sh unit | sudo tee /etc/systemd/system/shinyproxy.service >/dev/null
sudo systemctl daemon-reload && sudo systemctl enable --now shinyproxy
```

**No `PIDFile=`.** On SELinux-enforcing hosts (RHEL) the pidfile inherits the
checkout's `default_t`, systemd cannot read it, and it sits in
`activating (start)` until `TimeoutStartSec`, then kills a healthy stack. With
`Type=forking` and the JVM as the only process in the cgroup, systemd adopts it
without one.

Other services keep their own lifecycle (their own compose with
`restart: unless-stopped`). They are not part of this unit.

## 8. Cap total memory (once per host)

ShinyProxy limits memory per container only, so 200 seats x 15 GB is nominally
3 TB. Put every Docker container under one systemd slice with a `MemoryMax`:

```ini
# /etc/systemd/system/containers.slice
[Slice]
MemoryMax=140G
```

```json
// /etc/docker/daemon.json
{ "cgroup-parent": "containers.slice" }
```

When the slice fills, the kernel drops its page cache, then OOM-kills the
largest process in it (one heavy session). The OS, Docker and the JVM live
outside the slice and are untouched. Keep at least 16 GiB of host RAM outside
the budget. Needs cgroup v2 with the systemd cgroup driver. The cap covers
**all** containers, including your other services, so count them in. It is
persistent config. Changing `daemon.json` restarts Docker and every container,
so do it before real traffic. Wrap it in an idempotent `memory-cap.sh install`.

## 9. Host-level settings at a glance

| Setting | Where | Why |
| --- | --- | --- |
| systemd unit | `/etc/systemd/system/shinyproxy.service` | boot start, crash restart, `OOMScoreAdjust=-900` |
| Memory budget | `containers.slice` + `/etc/docker/daemon.json` | caps all containers together |
| TLS | `/etc/letsencrypt`, deploy hook, `/var/www/certbot` | certbot renews; hook reloads nginx |
| Docker access | service user in the `docker` group; `/var/run/docker.sock` | ShinyProxy starts and reaps containers |
| Java | 17+ (`JAVA=/usr/lib/jvm/jre-21/bin/java` if the default is older) | ShinyProxy 3.x is Spring Boot 3 |
| SELinux (RHEL) | run the script via `/bin/bash`; no `PIDFile=` | a checkout under `$HOME` is not labelled as an executable |
| Ports | nginx on :80/:443; everything else on 127.0.0.1 | nginx is the only way in. Port 80 stays open for certbot. Confirm the firewall allows 80/443 |
| Disk | one filesystem for images and app data | a full disk stops container starts; nothing alerts, so watch it |

Install order: Docker, Java, ShinyProxy JAR, certbot, `./stack.sh start`,
systemd unit, then `sudo ./memory-cap.sh install`.

## 10. Links between apps (iframe gotcha)

ShinyProxy shows each app in an `<iframe>`. A link between apps with no
`target` navigates that iframe, so app B loads nested inside app A's page.

- **Real fix:** `target="_blank"` on those links in the app.
- **Safety net:** `stack.sh` generates `templates/app.html` on every start from
  the stock one in the JAR, inserting a snippet. It refuses to run if the anchor
  it inserts after has changed in a ShinyProxy upgrade, so a stale copy can't
  survive an upgrade.

```bash
unzip -p "$jar" BOOT-INF/classes/templates/app.html \
  | sed '/<head lang="en">/r templates/frame-escape.html' > templates/app.html
grep -q 'window.top.location' templates/app.html || die "ShinyProxy changed its template"
```

```html
<script>
  if (window.top !== window.self) { window.top.location.href = window.location.href; }
</script>
```

Works only when both apps share an origin (Chrome blocks cross-origin frames
from navigating the top window without a user gesture). Non-Shiny services
under the same domain are unaffected.

## 11. Operating notes

- **A restart stops every Shiny container.** Sessions mid-analysis lose their
  work. There is no zero-downtime reload because ShinyProxy owns the
  containers. Pick a quiet hour. nginx reloads and other services are
  unaffected.
- **Releasing a version:** build the image, copy the spec to `app260`, demote
  `app250` to a pinned image and drop its pool, add its two nginx lines,
  repoint `/app/`, restart, then `check app260` and `check app250`.
- **Adding a non-Shiny service:** run it on `127.0.0.1:<port>`, add its two
  nginx lines, validate, reload. No ShinyProxy restart.
- **Replacing shiny-server:** don't run both stacks; they bind the same ports.
  Write a `parity` check that asserts every old `location` has an nginx route
  and a spec, and retire it once the old config is gone.

## 12. Checklist for a new repo

1. Dockerfile for the webapp image, then `docker tag ... webapp:<year>` as the
   legacy pin.
2. Install Docker and Java 17+, and download the ShinyProxy JAR.
3. Copy `shinyproxy/`, then edit `application.yml` (specs, pool sizes) and
   `nginx.conf` (routes, hostname, extra services).
4. TLS: certbot plus the deploy hook, or a fixed cert pair.
5. `./stack.sh start`, then `./stack.sh check all`.
6. Install the systemd unit, then `sudo ./memory-cap.sh install`.
7. After a few weeks of logs, re-size the pools from the arrival counts.
