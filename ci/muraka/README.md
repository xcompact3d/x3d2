# GPU CI runner on muraka

The GPU jobs in `.gitlab-ci.yml` (`build-and-test-cuda`,
`build-and-test-cuda-single-prec`, `build-and-test-omp_tgt`) run on muraka.
That machine has one RTX A4000 (cc86), 12 cores, and Ubuntu 24.04.

GitHub cannot reach machines on the Imperial network. That doesn't matter
here, because the runner on muraka polls `gitlab.ae.ic.ac.uk` over outbound
HTTPS. The path from a pull request to a job is:

1. `.github/workflows/gitlab-ci-bridge.yml` pushes the pull request to the
   GitLab mirror and starts a pipeline.
2. The muraka runner picks up the jobs tagged `muraka`.

## How a job runs

The runner uses GitLab's [custom executor] with LXD. The scripts are in
`executor/`.

- **prepare**: asks Slurm for the whole node, GPU included, and waits up to
  10 minutes for it (see [Sharing muraka with Slurm](#sharing-muraka-with-slurm)).
  It then launches a fresh, unprivileged LXD container named
  `ci-<project>-<job>` from the `x3d2-ci` image. It uses the `x3d2-ci`
  profile, which adds the GPU (`nvidia.runtime=true` plus a `gpu` device) and
  mounts the host's `/opt/nvidia/hpc_sdk` read-only.
- **run**: feeds each stage's script to a login shell in the container. The
  shell reads `/etc/profile.d/x3d2-ci.sh`, which puts NVHPC 25.3, its MPI and
  ADIOS2 on the paths.
- **cleanup**: deletes the container and releases the Slurm allocation,
  including after a failure, cancellation or timeout.

The `x3d2-ci` image holds Ubuntu 24.04, the host compilers NVHPC needs, cmake,
and ADIOS2 v2.12.1 built with nvfortran and CUDA (`build-image.sh`). It does
not hold NVHPC itself: the jobs use the host's NVHPC through the mount, which
keeps the image to about 1.5 GB. As a result, CI depends on `nvhpc-25-3`
staying installed on muraka. Because the LXD pool is ZFS, each container is an
instant clone of the image.

The runner takes one job at a time (`concurrent = 1`). With a single GPU, two
jobs at once would only slow each other down.

[custom executor]: https://docs.gitlab.com/runner/executors/custom/

## Sharing muraka with Slurm

muraka runs single-node Slurm (`setup-slurm.sh`), so CI jobs and your own runs
take turns on the GPU instead of overlapping. Slurm schedules cores and the
GPU; it does not track memory.

- **Run GPU work through Slurm.** Slurm hides the GPU from any job that did
  not ask for it, so request it with `--gres=gpu:1`:

  ```bash
  # batch: runs when muraka is free, output in slurm-<id>.out
  sbatch --gres=gpu:1 -n 4 --wrap "mpirun -np 4 ./x3d2 input.x3d"
  # interactive: holds the GPU until you exit the shell it opens
  salloc --gres=gpu:1 -n 4
  squeue    # what is running or waiting
  ```

  Launch MPI with `mpirun` inside the allocation, not with `srun -n`, which
  would need PMIx support that this setup does not configure.

  A program started straight from a shell, outside Slurm, is not scheduled:
  it still shares the GPU with whatever else runs.
- **A CI job takes the whole node** (`--exclusive --gres=gpu:1`) for at most
  75 minutes, and gives it back when the job ends.
- **If muraka is busy, CI fails rather than waits.** A job waits up to
  10 minutes for the node. If it does not get it, the job fails as a runner
  system failure with "muraka is busy" and the `squeue` output, and you re-run
  it from GitLab once your run has finished. The limits are `SLURM_WAIT` and
  `SLURM_TIME` in `executor/base.sh`.

## Setting it up

1. In GitLab, open the mirror project and go to **Settings → CI/CD → Runners →
   New project runner**, then:
   - set **Tags** to `muraka`;
   - leave **Run untagged jobs** unticked;
   - create the runner and copy its authentication token (`glrt-...`).
2. On muraka, from the repository root, run the script below. It runs
   `setup-slurm.sh` first if Slurm is not set up yet.

   ```bash
   sudo ci/muraka/setup.sh   # prompts for the token
   ```

   The script:
   - sets up Slurm, if needed;
   - installs GitLab Runner from GitLab's apt repository;
   - copies the executor scripts to `/opt/x3d2-ci/executor`;
   - creates the `x3d2-ci` profile;
   - builds the image (about 10 minutes);
   - registers the runner with `concurrent = 1`.

   It is safe to rerun.
3. Start a pipeline from **Build → Pipelines → Run pipeline**.

## Maintenance

| Task | Command |
| --- | --- |
| Rebuild the image, for example for a new ADIOS2 | `sudo ADIOS2_VERSION=v2.12.1 ci/muraka/build-image.sh` |
| Move to another NVHPC | Install it on the host, then `sudo NVHPC_VERSION=25.x ci/muraka/build-image.sh` and update the version in `.gitlab-ci.yml` |
| Update the executor scripts | Rerun `sudo ci/muraka/setup.sh` |
| Rewrite the Slurm config | `sudo ci/muraka/setup-slurm.sh` |
| Slurm logs | `/var/log/slurm/` |
| Runner logs | `journalctl -u gitlab-runner -f` |
| Containers currently running jobs | `lxc list ci-` |
| Pause the runner | Pause it in GitLab, or `sudo systemctl stop gitlab-runner` |

To send the jobs back to typhoon, change `.muraka` to `.typhoon` in their
`extends`.

## Security

Pull request code runs in an unprivileged LXD container: root inside the
container maps to an unprivileged uid range on the host. The host's NVHPC
install is mounted read-only. Pull requests from forks run only after a
maintainer adds the `ci:gpu` label (see the bridge workflow).
