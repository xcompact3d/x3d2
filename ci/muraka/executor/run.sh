#!/usr/bin/env bash
# Run one stage of the job: $1 is the script GitLab Runner generated for it,
# $2 the stage name. A login shell reads /etc/profile.d/x3d2-ci.sh from the
# image, which puts NVHPC and ADIOS2 on the paths.
. "$(dirname "$0")/base.sh"

if ! "$LXC" exec "$CONTAINER_ID" -- /bin/bash -l < "$1"; then
  exit "$BUILD_FAILURE_EXIT_CODE"
fi
