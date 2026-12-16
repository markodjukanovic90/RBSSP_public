# RBSSP Public

This repository contains the source code and benchmark data accompanying the manuscript:

> **Optimization Techniques for Solving the Minimum Red--Blue Separating Set Problem with an Application to Human--AI Text Separation**

The project studies exact and heuristic methods for the Minimum Red--Blue Separating Set Problem (MRBSSP).

## Problem

Let `G = (V, E)` be an undirected graph with disjoint distinguished vertex sets `R` and `B`. For a vertex `v`, let `N[v]` be its closed neighborhood.

A vertex `v` separates the pair `(r, b) in R x B` when exactly one of `r` and `b` belongs to `N[v]`. The separation set of `(r, b)` is

```text
D(r,b) = {v in V : |N[v] intersect {r,b}| = 1}.
```

A feasible separator is a set `S subset V` such that `S intersect D(r,b)` is non-empty for every pair `(r, b)`. MRBSSP seeks a feasible separator of minimum cardinality.

## Repository structure

```text
.
|-- README.md
|-- agent.md
|-- bash scripts/
|   |-- run-*.sh
|   |-- script*.sh
|   |-- submit_*random.sh
|-- instances/
|   |-- random/
|   |   |-- tuning/
|   |   `-- test/
|   `-- NLP/
|       |-- tuning/
|       `-- test/
|-- raw_results/
|   `-- complete_results_update.zip
`-- src/
    |-- bbc_solver.py
    |-- grasp.py
    |-- greedy.py
    |-- ilp_solver.py
    |-- lbbd_solver.py
    |-- LS.py
    `-- scripts/
        |-- convert_to_set_cover_instances.py
        `-- draw_graph.py
```

### `src/`

- `greedy.py` - optimized and randomized greedy separator heuristics.
- `grasp.py` - GRASP using randomized greedy construction and local search.
- `LS.py` - pair-cover maps and removal-based local search.
- `ilp_solver.py` - direct set-cover ILP using IBM ILOG CPLEX.
- `lbbd_solver.py` - Logic-Based Benders Decomposition with iteratively generated cuts.
- `bbc_solver.py` - Branch-and-Benders-Cut with CPLEX lazy constraints.
- `scripts/convert_to_set_cover_instances.py` - converts an MRBSSP CSV instance to set-cover format.
- `scripts/draw_graph.py` - draws an instance with red and blue vertices.

The exact solvers use common preprocessing:

1. Essential vertices, where a red-blue pair has only one possible separator.
2. Strict row dominance.
3. Strict column dominance.
4. An optional GRASP warm start.

The exact solvers support kernelization and checkpoint controls through command-line arguments. The NLP instance data also include node-to-word mappings in `.recnik.tsv` files.

### `instances/`

The benchmark data are divided into tuning and test sets:

- `instances/random/tuning/` contains development/tuning random instances.
- `instances/random/test/` contains 250 generated test instances, grouped by vertex count and edge probability. This directory includes:
  - the instance files,
  - `manifest.csv`,
  - `RUNS.txt`,
  - `README.txt`,
  - `SHA256SUMS.txt`,
  and the random instance generator.
- `instances/NLP/tuning/` contains development/tuning HC3 instances.
- `instances/NLP/test/` contains 42 HC3 test instances, with node-to-word mappings and manifests.

`instances/random/test/README.txt`, `instances/random/test/RUNS.txt`, `instances/NLP/test/README.txt`, and `instances/NLP/test/RUNS.txt` document generation, file format, run settings, and experimental output requirements.

### `raw_results/`

`raw_results/complete_results_update.zip` contains the archived raw computational results reported in the study.

### `bash scripts/`

The shell scripts collect cluster runs for GRASP, ILP, LBBD, BBC, VNS, set-cover conversion, and result submission. The scripts contain paths for the original cluster environment and job-scheduling system. They must be edited before use on a different machine.

Some VNS scripts reference `vns.py`, which is not currently present in `src/`. Likewise, the cluster scripts contain historical absolute paths and are templates rather than portable local entry points.

## Instance format

Instances use a DIMACS-style CSV representation:

```text
n,<vertex-id>,<red|blue>
e,<first-vertex>,<second-vertex>
```

Node colors may be `red`, `blue`, or `neutral` in NLP instances. Vertex and edge IDs are read literally, so result files should preserve the IDs supplied by the instance.

## Requirements

The Python implementations require:

- Python 3
- `networkx`
- `pulp`
- IBM ILOG CPLEX
- CPLEX Python bindings
- `docplex` for the ILP, LBBD, and BBC solvers

The exact solvers additionally contain CPLEX path defaults. Set `CPLEX_PYTHON_PATH` where supported, or update the path logic in the solver before running.

Install general Python dependencies, for example:

```bash
python3 -m pip install networkx pulp docplex
```

A working CPLEX installation is required for the exact solvers.

## Running the implementations

Run a heuristic from the repository root:

```bash
python3 src/greedy.py -i "instances/random/test/instances/random_20_0.1_0.txt" -o greedy.out
```

Run GRASP:

```bash
python3 src/grasp.py \
  -i "instances/random/test/instances/random_20_0.1_0.txt" \
  -o grasp.out \
  -k 5 \
  -maxiter 10 \
  -t 3600
```

Run the direct ILP:

```bash
python3 src/ilp_solver.py \
  -i "instances/random/test/instances/random_20_0.1_0.txt" \
  -o ilp.out \
  -t 3600 \
  -warm 1 \
  --kernelization 1
```

Run LBBD:

```bash
python3 src/lbbd_solver.py \
  -i "instances/random/test/instances/random_20_0.1_0.txt" \
  -o lbbd.out \
  -t 3600 \
  --max_cuts_per_iteration 100 \
  --kernelization 1
```

Run BBC:

```bash
python3 src/bbc_solver.py \
  -i "instances/random/test/instances/random_20_0.1_0.txt" \
  -o bbc.out \
  -t 3600 \
  -kc 5
```

Convert an instance to set-cover format:

```bash
python3 src/scripts/convert_to_set_cover_instances.py \
  -i "instances/random/test/instances/random_20_0.1_0.txt" \
  -o random_20_0.1_0.setcover
```

Use `-h` with any implementation to display its available options.

## Reproducibility

For reproducible experiments:

1. Select an instance and record its SHA-256 manifest entry.
2. Run the desired solver with an explicit time limit and fixed parameters.
3. Save the final solution, objective value, lower bound, gap, status, and elapsed time.
4. Compare the output against `raw_results/complete_results_update.zip`.
5. For NLP instances, map returned node IDs back to words using the corresponding `.recnik.tsv` file.

The run instructions in `instances/*/test/RUNS.txt` provide the exact benchmark families and settings used for the test campaigns.

## Authors

- Marko Đukanović
- Staša Vujičić Stanković
- Žiga Zebec
- Christian Blum

## Citation

Please cite the accompanying manuscript:

```bibtex
@article{DjukanovicEtAl_RBSSP,
  title  = {Optimization Techniques for Solving the Minimum Red--Blue Separating Set Problem with an Application to Human--AI Text Separation},
  author = {Marko Dukanovic and Stasa Vujicic Stankovic and Ziga Zebec and Christian Blum},
  note   = {Manuscript},
  year   = {2026}
}
```
