# Sourced by the GitLab Runner custom executor stages (prepare, run, cleanup).
# Each job gets its own unprivileged LXD container, cloned from the x3d2-ci
# image and deleted when the job ends.

LXC=/snap/bin/lxc
IMAGE_ALIAS=x3d2-ci
PROFILE=x3d2-ci
CONTAINER_ID="ci-${CUSTOM_ENV_CI_PROJECT_ID}-${CUSTOM_ENV_CI_JOB_ID}"
