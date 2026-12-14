# Running many nuclei: PC and cluster

## The idea

Nuclei do not depend on each other: each one is its own simulation, with
its own seed. So the work splits perfectly: **one nucleus per process**,
as many processes as cores. No process waits for another.

## On a PC (`concurrent.futures`)

`batch`, `hic`, `msd`, `scan` and `score` take `-w N` (`--workers`): N
processes at once, each doing one nucleus (or one point for `score`) after
another.

| `-w` | What happens |
|---|---|
| not given | all the logical cores (with hyperthreading: 20 on a 14-core i5-13600K) |
| `14` | 14 processes |
| `1` | everything in the main process, one after the other: a debugger stops at breakpoints |

Each process uses one thread: NumPy is told not to start its own threads
in every process, or they would slow each other down.

With hyperthreading, 20 processes on 14 cores do ~20 % more nuclei per
hour than 14.

If you stop `batch` or `scan` (Ctrl+C), run the same command again:
finished nuclei are kept.

## On the cluster (CC-IN2P3, Slurm)

A scan is too big for a PC: 257 points × 60 nuclei = 15 420 nuclei, about
11 minutes each on one core. It is cut into **shards**, one per node:

- shard 0 does the first nuclei of every point, shard 1 the next ones...
  If a shard stops early, every point still has the same nuclei.
- each node runs 36 nuclei at once (`--cpus-per-task=36`, one per physical
  core: `--hint=nomultithread`).

### Steps

1. On the cluster, from `bash/in2p3/`:

   ```bash
   ./submit_scan.sh scan2 10
   ```

   10 shards (10 nodes) of ~8 h each. It also queues a last job, `pack`,
   that runs when all the shards have stopped.

2. A shard ran out of time or failed? Submit the same command again: the
   nuclei already done are kept, only the missing ones run.

3. `pack` puts the nuclei of each point in one file, `point_0012.tar` (not
   compressed): 257 files to copy instead of 15 420.

4. Copy the folder back to the PC:

   ```bash
   rsync -av USER@cca.in2p3.fr:/sps/lbmc/nmendibo/chromattice-data/scans/scan2 ~/Documents/projects-data/HPC/chromattice/
   ```

5. Score it on the PC (see [scoring.md](scoring.md)):

   ```bash
   chromattice score -i ~/Documents/projects-data/HPC/chromattice/scan2 -e real_map.mcool --viewpoint V:116167
   ```

To look at one point with `hic`, `compare` or `export`: `tar xf
point_0012.tar` gives the folder `point_0012/`, the same files as `batch`.

### Files of the cluster scripts (`bash/in2p3/`)

| File | Role |
|---|---|
| `submit_scan.sh` | submits the shards (a Slurm job array) and the `pack` job |
| `run_scan_shard.sh` | one shard on one node: `chromattice scan --shard ...` |
| `run_pack.sh` | `chromattice pack` once all the shards have stopped |
