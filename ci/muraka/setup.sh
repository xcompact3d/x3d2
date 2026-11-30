#!/usr/bin/env bash
# One-off setup of muraka as the GitLab runner for x3d2's GPU jobs.
#
#   sudo ci/muraka/setup.sh
#
# Sets up Slurm (setup-slurm.sh) if needed, installs GitLab Runner, creates
# the x3d2-ci LXD profile (GPU plus the host's NVHPC, read-only), builds the
# job image, and registers a runner that uses the custom executor in
# ci/muraka/executor. Safe to rerun: each step is skipped when already done,
# and the executor scripts are always copied again.
#
#   GITLAB_URL   GitLab instance (https://gitlab.ae.ic.ac.uk)
#   RUNNER_NAME  name of the runner in config.toml (muraka-gpu)
#   RUNNER_TOKEN runner authentication token (glrt-...); prompted for if unset
set -euo pipefail

GITLAB_URL="${GITLAB_URL:-https://gitlab.ae.ic.ac.uk}"
RUNNER_NAME="${RUNNER_NAME:-muraka-gpu}"
EXECUTOR_DIR=/opt/x3d2-ci/executor
PROFILE=x3d2-ci
CONFIG=/etc/gitlab-runner/config.toml
LXC=/snap/bin/lxc
here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

[ "$EUID" -eq 0 ] || { echo "Run as root: sudo $0" >&2; exit 1; }

echo "==> GitLab Runner"
if ! command -v gitlab-runner >/dev/null; then
  curl -fsSL https://packages.gitlab.com/runner/gitlab-runner/gpgkey \
    | gpg --dearmor -o /usr/share/keyrings/runner_gitlab-runner-archive-keyring.gpg
  echo "deb [signed-by=/usr/share/keyrings/runner_gitlab-runner-archive-keyring.gpg] https://packages.gitlab.com/runner/gitlab-runner/ubuntu/ $(. /etc/os-release && echo "$VERSION_CODENAME") main" \
    > /etc/apt/sources.list.d/runner_gitlab-runner.list
  apt-get update
  # This also pulls in gitlab-runner-helper-images (about 600 MB), a hard
  # dependency that only the Docker executor uses.
  apt-get install -y --no-install-recommends gitlab-runner
fi
gitlab-runner --version | head -1

echo "==> Slurm"
# The executor takes the node from Slurm before every job.
if [ -f /etc/slurm/slurm.conf ] && systemctl is-active --quiet slurmctld slurmd; then
  sinfo
else
  "$here/setup-slurm.sh"
fi

echo "==> Executor scripts in $EXECUTOR_DIR"
# A copy, so the runner never runs whatever branch is checked out here.
install -d "$EXECUTOR_DIR"
install -m 0644 "$here/executor/base.sh" "$EXECUTOR_DIR/"
install -m 0755 "$here/executor/prepare.sh" "$here/executor/run.sh" "$here/executor/cleanup.sh" "$EXECUTOR_DIR/"

echo "==> LXD profile $PROFILE"
"$LXC" profile show "$PROFILE" >/dev/null 2>&1 || "$LXC" profile create "$PROFILE"
# nvidia.runtime injects the host driver's libraries and nvidia-smi.
"$LXC" profile set "$PROFILE" nvidia.runtime=true
"$LXC" profile device show "$PROFILE" | grep -q '^gpu:' \
  || "$LXC" profile device add "$PROFILE" gpu gpu gputype=physical
"$LXC" profile device show "$PROFILE" | grep -q '^nvhpc:' \
  || "$LXC" profile device add "$PROFILE" nvhpc disk \
       source=/opt/nvidia/hpc_sdk path=/opt/nvidia/hpc_sdk readonly=true

echo "==> Job image"
if "$LXC" image info x3d2-ci >/dev/null 2>&1; then
  echo "x3d2-ci exists; rebuild with $here/build-image.sh"
else
  "$here/build-image.sh"
fi

echo "==> Runner registration"
if grep -q "name = \"$RUNNER_NAME\"" "$CONFIG" 2>/dev/null; then
  echo "$RUNNER_NAME is already registered"
else
  if [ -z "${RUNNER_TOKEN:-}" ]; then
    read -rsp "Runner authentication token (glrt-...): " RUNNER_TOKEN
    echo
  fi
  # The token goes in through the environment, not the command line, so it
  # does not show up in the process list.
  CI_SERVER_TOKEN="$RUNNER_TOKEN" gitlab-runner register --non-interactive \
    --url "$GITLAB_URL" \
    --name "$RUNNER_NAME" \
    --executor custom \
    --builds-dir /builds \
    --cache-dir /cache \
    --custom-prepare-exec "$EXECUTOR_DIR/prepare.sh" \
    --custom-run-exec "$EXECUTOR_DIR/run.sh" \
    --custom-cleanup-exec "$EXECUTOR_DIR/cleanup.sh"
fi

# One GPU and 12 cores: a second job at the same time would only slow both.
sed -i 's/^concurrent = .*/concurrent = 1/' "$CONFIG"
systemctl restart gitlab-runner
gitlab-runner verify
