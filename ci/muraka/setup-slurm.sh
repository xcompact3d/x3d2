#!/usr/bin/env bash
# Single-node Slurm on muraka, so that CI jobs and interactive runs take
# turns on the GPU instead of sharing it.
#
#   sudo ci/muraka/setup-slurm.sh
#
# muraka is one node and one partition, with one GPU as a GRES. Cores are
# the scheduled resource and memory is not tracked: it is a single-user
# machine. ConstrainDevices hides the GPU from any job that did not ask for
# it, so GPU work has to request --gres=gpu:1. The CI executor takes the
# whole node (see executor/prepare.sh). Safe to rerun: the config files are
# rewritten and the daemons restarted.
set -euo pipefail

[ "$EUID" -eq 0 ] || { echo "Run as root: sudo $0" >&2; exit 1; }
node="$(hostname -s)"

echo "==> Packages"
if ! command -v slurmctld >/dev/null || ! command -v slurmd >/dev/null; then
  apt-get update
  apt-get install -y slurm-wlm munge
fi
# The munge package normally creates the key; make sure of it.
if [ ! -s /etc/munge/munge.key ]; then
  mungekey --create --force
  chown munge:munge /etc/munge/munge.key
  chmod 0400 /etc/munge/munge.key
fi
systemctl enable --now munge

echo "==> Configuration"
install -d -o slurm -g slurm /var/lib/slurm/slurmctld /var/lib/slurm/slurmd /var/log/slurm
# The node line as slurmd sees the hardware, e.g. CPUs=12 Sockets=1
# CoresPerSocket=6 ThreadsPerCore=2.
hw="$(slurmd -C | head -1 | grep -oE '(CPUs|Boards|SocketsPerBoard|Sockets|CoresPerSocket|ThreadsPerCore)=[0-9]+' | tr '\n' ' ')"

cat > /etc/slurm/slurm.conf <<EOF
# Written by ci/muraka/setup-slurm.sh
ClusterName=$node
SlurmctldHost=$node
SlurmUser=slurm
AuthType=auth/munge
StateSaveLocation=/var/lib/slurm/slurmctld
SlurmdSpoolDir=/var/lib/slurm/slurmd
SlurmctldLogFile=/var/log/slurm/slurmctld.log
SlurmdLogFile=/var/log/slurm/slurmd.log
ProctrackType=proctrack/cgroup
TaskPlugin=task/cgroup,task/affinity
SelectType=select/cons_tres
SelectTypeParameters=CR_Core
GresTypes=gpu
# Bring the node back by itself after a reboot.
ReturnToService=2

NodeName=$node ${hw}Gres=gpu:1 State=UNKNOWN
PartitionName=main Nodes=$node Default=YES MaxTime=INFINITE State=UP
EOF

cat > /etc/slurm/gres.conf <<EOF
NodeName=$node Name=gpu File=/dev/nvidia0
EOF

cat > /etc/slurm/cgroup.conf <<'EOF'
ConstrainCores=yes
ConstrainDevices=yes
EOF

echo "==> Daemons"
systemctl enable slurmctld slurmd
systemctl restart slurmctld slurmd
for i in $(seq 1 30); do
  sinfo -h -o '%T' 2>/dev/null | grep -qE '^(idle|mixed|allocated)' && break
  [ "$i" -eq 30 ] && { echo "Node not up; see /var/log/slurm/" >&2; sinfo; exit 1; }
  sleep 1
done
scontrol update nodename="$node" state=resume 2>/dev/null || true
sinfo

echo "==> Test"
srun --gres=gpu:1 --time=1 nvidia-smi -L
