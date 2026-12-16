RANDOM test instances for MRBSSP (25 November 2026)
===================================================

250 random graphs for the RANDOM test set: 10 different graphs in each of the 25 groups (n, p),
n in {20, 50, 100, 200, 500} and p in {0.01, 0.05, 0.1, 0.2, 0.5}.

The parameter q of BBC and LBBD is tuned on the earlier graphs
RBSSP-main/src/instances/random_graphs/small/random_{n}_{p}_0.txt (the same files as in
tuning_instances). None of the new graphs is identical to any earlier file.

Contents
  instances/                     the 250 instances, random_{n}_{p}_{index}.txt
  manifest.csv                   one row per instance: seeds, numbers of red and blue vertices,
                                 edges and connected components, feasibility, SHA-256
  generate_random_instances.py   the generator; python3 generate_random_instances.py instances
  RUNS.txt                       the runs to be done on these instances
  checks/                        check scripts and their outputs

File format
  The same as the earlier instances: one line n,<id>,<red|blue> per vertex, then one line
  e,<u>,<v> per edge (u < v), vertices 0..n-1. The file names are the same as those of the
  earlier instances, so the two sets must be kept in separate folders.

Generation
  The same process as RBSSP-main/src/generator_instanci/generator_random_instances.py: one call of
  networkx.gnp_random_graph(n, p, seed), no connectivity requirement, and every vertex red or blue
  with probability 0.5. The earlier code looks for a connected graph, but it repeats the call with
  the same seed, so it always returned the first graph it drew (checks/check_old_generator.txt).
  The new generator differs in two points:
    1. every instance has its own seed: k = 50*i_n + 10*i_p + index, seed_graph = 10000 + k,
       seed_colour = 20000 + k, where i_n and i_p are the positions of n and p in the lists above;
    2. colours come from a separate random number generator. In the earlier code colours and edges
       used the same random stream, so vertex i was always red when the edge (0, i+1) existed
       (checks/check_old_colour_edge_link.txt).
  Generated with Python 3.10.12, networkx 3.4.2 and pandas 2.3.3. Byte-exact regeneration
  depends on the networkx version.

Feasibility
  An instance is infeasible when some red vertex and some blue vertex have the same closed
  neighbourhood, because then no vertex separates them. 207 of the 250 instances are feasible.
  The infeasible ones are in six sparse groups: (20, 0.01) 8, (20, 0.05) 8, (20, 0.1) 2,
  (50, 0.01) 8, (100, 0.01) 8 and (200, 0.01) 9. No instance was replaced or redrawn; one feasible
  instance, random_20_0.01_1.txt, has no edges.

Checks (run from checks/ with python3 -B <script>)
  check_new_instances.py         file names, distinct contents, no overlap with the 440 earlier
                                 files, regeneration byte for byte, line format, loading with the
                                 loader of the solvers, edge counts against n(n-1)p/2,
                                 feasibility; writes manifest.csv
  check_old_generator.py         the earlier generator with seed 42 reproduces all 25 earlier
                                 small/_0 graphs, and the feasibility test finds exactly the five
                                 infeasible groups reported for them
  check_old_colour_edge_link.py  the link between colours and edges in the earlier graphs
  The checks against the earlier instances look for them in the folder given by the environment
  variable OLD_INSTANCES (RBSSP-main/src/instances/random_graphs).
  All checks were also repeated independently, with separately written code.
