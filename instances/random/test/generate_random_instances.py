"""Generator of the RANDOM test instances for MRBSSP.

The process is the same as in RBSSP-main/src/generator_instanci/generator_random_instances.py:
one call of networkx.gnp_random_graph(n, p, seed) per instance, no connectivity requirement,
and every vertex coloured red or blue with probability 0.5. The output format (n,id,colour and
e,u,v lines) and the file names random_{n}_{p}_{index}.txt are also the same.

Differences from the earlier generator:
  1. every (n, p, index) has its own graph seed, so the instances of a group are different graphs;
  2. colours are drawn from a separate random.Random(seed_colour), independent of the graph.
     In the earlier generator colours and edges used the same random stream (see
     checks/check_old_colour_edge_link.py).

Seeds: k = 50*i_n + 10*i_p + index (0..249), seed_graph = 10000 + k, seed_colour = 20000 + k,
where i_n and i_p are the positions of n and p in N_VALUES and P_VALUES.

Usage: python3 generate_random_instances.py [output_folder]   (default: instances)
"""
import os
import random
import sys

import networkx as nx
import pandas as pd

N_VALUES = [20, 50, 100, 200, 500]
P_VALUES = [0.01, 0.05, 0.1, 0.2, 0.5]
PER_GROUP = 10


def write_instance(n, p, seed_graph, seed_colour, path):
    graph = nx.gnp_random_graph(n=n, p=p, seed=seed_graph)
    rng = random.Random(seed_colour)
    colours = {v: ('red' if rng.random() < 0.5 else 'blue') for v in graph.nodes()}
    rows = [['n', v, c] for v, c in colours.items()] + [['e', u, v] for u, v in graph.edges()]
    pd.DataFrame(rows).to_csv(path, index=False, header=False)  # same writer as the earlier generator


def instance_list():
    """Yields (n, p, index, seed_graph, seed_colour) for all 250 instances."""
    for i_n, n in enumerate(N_VALUES):
        for i_p, p in enumerate(P_VALUES):
            for index in range(PER_GROUP):
                k = 50 * i_n + 10 * i_p + index
                yield n, p, index, 10000 + k, 20000 + k


if __name__ == '__main__':
    out = sys.argv[1] if len(sys.argv) > 1 else 'instances'
    os.makedirs(out, exist_ok=True)
    for n, p, index, seed_graph, seed_colour in instance_list():
        write_instance(n, p, seed_graph, seed_colour, os.path.join(out, f'random_{n}_{p}_{index}.txt'))
    print('done')
