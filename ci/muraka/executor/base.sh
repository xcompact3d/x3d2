# Sourced by the GitLab Runner custom executor stages (prepare, run, cleanup).
# Each job gets its own unprivileged LXD container, cloned from the x3d2-ci
# image and deleted when the job ends. While it runs, the job holds a Slurm
# allocation of the whole node, GPU included, so it never shares muraka with
# other Slurm jobs.

LXC=/snap/bin/lxc
IMAGE_ALIAS=x3d2-ci
PROFILE=x3d2-ci
CONTAINER_ID="ci-${CUSTOM_ENV_CI_PROJECT_ID}-${CUSTOM_ENV_CI_JOB_ID}"

# How long a job waits for the node before it fails as "muraka busy", in
# seconds. It counts against the job's own timeout.
SLURM_WAIT=600
# Upper bound on the allocation, in minutes, above the 1 h job timeout. It
# frees the node if cleanup never runs, for example after a runner crash.
SLURM_TIME=75
