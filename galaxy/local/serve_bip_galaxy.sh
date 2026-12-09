#!/usr/bin/env bash
# Starts a local Galaxy (planemo serve) with the BIP tool, giving each BIP job --threads cores.
# Usage: bash galaxy/local/serve_bip_galaxy.sh [--threads N] [--port P] [--check]
#   --threads  cores per BIP job (default: Docker's CPUs minus 1); capped at Docker's CPUs
#   --port     Galaxy port (default 9090)
#   --check    print the job configuration and the planemo command; start nothing
# Needs planemo (pip install "planemo>=0.75.48") and a running Docker.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
TOOL=$(cd "$HERE/../bip" && pwd)/bip.xml
THREADS=""; PORT=9090; CHECK=0

while [[ $# -gt 0 ]]; do
    case "$1" in
        --threads) THREADS=$2; shift 2 ;;
        --port)    PORT=$2; shift 2 ;;
        --check)   CHECK=1; shift ;;
        -h|--help) sed -n '2,7p' "$0"; exit 0 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done
die() { echo "ERROR: $*" >&2; exit 1; }

command -v docker >/dev/null || die "docker not found"
DOCKER_CPUS=$(docker info --format '{{.NCPU}}' 2>/dev/null) || die "Docker is not running"
DOCKER_MEM_GB=$(( $(docker info --format '{{.MemTotal}}') / 1024 / 1024 / 1024 ))
if [ -z "$THREADS" ]; then
    THREADS=$(( DOCKER_CPUS > 1 ? DOCKER_CPUS - 1 : 1 ))
fi
[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "--threads must be a whole number of 1 or more"
if [ "$THREADS" -gt "$DOCKER_CPUS" ]; then
    echo "NOTE: Docker has $DOCKER_CPUS CPUs; using $DOCKER_CPUS instead of $THREADS (raise it in Docker Desktop > Settings > Resources)."
    THREADS=$DOCKER_CPUS
fi
[ "$DOCKER_MEM_GB" -lt 8 ] && echo "NOTE: Docker has ${DOCKER_MEM_GB} GB of memory; BIN matching with the full BOLDistilled index needs about 7 GB for BIP alone."

# The tool runs the image named by TOOL_VERSION in macros.xml; Galaxy pulls it if it is not here.
VERSION=$(sed -nE 's/.*<token name="@TOOL_VERSION@">([^<]+)<\/token>.*/\1/p' "$HERE/../bip/macros.xml")
IMAGE="ghcr.io/cbg-innov/bip:$VERSION"
if ! docker image inspect "$IMAGE" >/dev/null 2>&1; then
    echo "NOTE: $IMAGE is not on this machine; Galaxy will pull it on the first job (11 GB)."
    echo "      To test a local build instead, tag it first: docker tag bip:latest $IMAGE"
fi

CONF=$(mktemp -d "${TMPDIR:-/tmp}/bip_galaxy.XXXXXX")/job_conf.yml
sed -E "s/^([[:space:]]*local_slots:).*/\1 $THREADS/" "$HERE/job_conf.yml" > "$CONF"
grep -q "local_slots: $THREADS\$" "$CONF" || die "could not set local_slots in $CONF"

CMD=(planemo serve --docker --galaxy_python_version 3.11 --port "$PORT" --job_config_file "$CONF" "$TOOL")
echo "BIP jobs get $THREADS core(s) (Docker: $DOCKER_CPUS CPUs, ${DOCKER_MEM_GB} GB), image $IMAGE. Galaxy: http://127.0.0.1:$PORT"
if [ "$CHECK" = 1 ]; then
    echo "## job configuration ($CONF):"; cat "$CONF"
    echo "## command:"; echo "${CMD[*]}"
    exit 0
fi
command -v planemo >/dev/null || die "planemo not found (activate its environment, e.g. conda activate planemo)"
exec "${CMD[@]}"
