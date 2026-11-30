#!/usr/bin/env bash
# Start the job's container. Any failure here is a runner (system) failure,
# not a failure of the job.
set -eo pipefail
. "$(dirname "$0")/base.sh"
trap 'exit "$SYSTEM_FAILURE_EXIT_CODE"' ERR

# Left by a runner that died mid-job.
scancel --name="$CONTAINER_ID" 2>/dev/null || true
if "$LXC" info "$CONTAINER_ID" >/dev/null 2>&1; then
  echo "Deleting stale container $CONTAINER_ID"
  "$LXC" delete -f "$CONTAINER_ID"
fi

# Take the whole node, GPU included, before starting anything, so the job
# never shares muraka with other work. salloc returns once the allocation is
# granted, or gives up after SLURM_WAIT seconds. The container does not run
# inside the allocation: the allocation only reserves the node, and
# cleanup.sh releases it.
echo "Waiting up to $((SLURM_WAIT / 60)) min for Slurm to grant muraka"
if ! salloc --no-shell --exclusive --gres=gpu:1 --job-name="$CONTAINER_ID" \
     --time="$SLURM_TIME" --immediate="$SLURM_WAIT"; then
  echo "muraka is busy: Slurm did not grant it within $((SLURM_WAIT / 60)) min."
  echo "Re-run this job once these finish:"
  squeue
  exit "$SYSTEM_FAILURE_EXIT_CODE"
fi

echo "Starting $CONTAINER_ID from $IMAGE_ALIAS"
"$LXC" launch "$IMAGE_ALIAS" "$CONTAINER_ID" -p default -p "$PROFILE"

# The job clones the repository from GitLab, so wait until the container can
# resolve it.
for i in $(seq 1 60); do
  if "$LXC" exec "$CONTAINER_ID" -- getent hosts "$CUSTOM_ENV_CI_SERVER_HOST" >/dev/null 2>&1; then
    break
  fi
  if [ "$i" -eq 60 ]; then
    echo "$CONTAINER_ID cannot resolve $CUSTOM_ENV_CI_SERVER_HOST"
    exit "$SYSTEM_FAILURE_EXIT_CODE"
  fi
  sleep 1
done

# The job uploads its artifacts (the JUnit reports) with gitlab-runner from
# inside the container, so give it the same binary as the host runner.
"$LXC" file push "$(command -v gitlab-runner)" "$CONTAINER_ID/usr/local/bin/gitlab-runner" --mode 0755

"$LXC" exec "$CONTAINER_ID" -- nvidia-smi -L
