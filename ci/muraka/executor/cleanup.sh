#!/usr/bin/env bash
# Runs after every job, including failed, cancelled and timed-out ones.
. "$(dirname "$0")/base.sh"

echo "Deleting $CONTAINER_ID"
"$LXC" delete -f "$CONTAINER_ID" || true

# Give the node back to Slurm, or withdraw a request still waiting for it.
scancel --name="$CONTAINER_ID" || true
