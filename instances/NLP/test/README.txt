New NLP instances for the final evaluation
==========================================

42 HC3 instances for the final evaluation runs. How to run them is in RUNS.txt.

This version (17 November 2026) replaces the package of 9 November. The only change is that
all document nodes are joined into a clique inside each .csv, as in the colored-clique version
of the old instances. Nodes, document-word edges, word mappings and manifest.csv are unchanged.

Contents
--------

  hc3_*.csv               42 instances (n,id,color / e,u,v format, same as the v5 package)
  hc3_*.csv.recnik.tsv    node id to word mapping for each instance
  manifest.csv            one row per instance (sizes, seeds, k), unchanged from 9 November
  clique_manifest.csv     per instance: nodes, documents, words and edge counts with the clique
  related_instances.csv   which instances share the same sample of questions
  RUNS.txt                how to run them (methods, budget, repetitions, output)
  README.txt              this file
  SHA256SUMS.txt          SHA-256 of every other file in the package

Instances
---------

  standard, k = 1    q100, q150, q200       seeds 52 to 61      30 instances
                     q250                   seeds 52, 53         2 instances
  variants, k = 2    q100 seeds 52 to 54, q250 seeds 52, 53      5 instances
  variants, k = 3    same samples as k = 2                       5 instances

A name is hc3_q<questions>_seed<seed>[_k2|_k3]. As in the old set, samples with the same seed are
nested: the q100 sample is the beginning of the q150, q200 and q250 samples with the same seed,
and the k = 2 and k = 3 variants use the same questions as the standard instance. Different seeds
may share a few questions, which is expected. related_instances.csv lists this per instance.

File format
-----------

Each .csv has lines n,id,color for nodes and e,u,v for edges. Documents come first (ids 0 to
n_docs - 1, color red for human and blue for ChatGPT answers), then the words (color neutral).
Edges go from a document to a word, and every pair of documents is joined by an edge
(a clique over all document nodes, red and blue), so only word nodes can be in a solution.
Edges are sorted by (u, v) with u < v. The column grana in manifest.csv counts only the
document-word edges; clique_manifest.csv gives both counts.

The .csv.recnik.tsv file maps each word node id to its word. Its header has the document
multiplicities (identical documents of the same class are merged into one node with a weight).

Node ids in returned solutions must be the ids from the provided .csv. If a method renumbers the
nodes internally, please map the result back, so we can check every solution on the full
instance and link it to the words.

In manifest.csv the columns greedy_UB, moshkov_LB and log2_ref_samo_test_cover are only
descriptive. greedy_UB there is computed without document multiplicities and is not the main
greedy value; nothing in the runs should depend on these columns.

Development samples the new set is separated from
-------------------------------------------------

The new samples share no HC3 questions or identical answers with these development samples:

  - the v5 package (all 52 instances, q100 to q250, seeds 42 to 51),
  - the v4 package (HC3 instances q100 to q2000 with seeds 42 to 44 and q4000 with seed 42),
  - the classification check from September (q500 seed 42 and a test sample of 500 questions),
  - the semantic pilot from September (q100 seeds 42, 43, 44, 45, 47 and their test samples
    of 500 questions),
  - the pilot samples made of the first 25 to 3000 lines of the corpus, and
    hc3_uzorak_500_seed42.jsonl.

A line of the corpus was excluded if it was in one of these samples or if its question or any of
its answers was identical, after Unicode NFC normalization, lowercasing and collapsing
whitespace, to a question or answer in them. This excluded 12843 of the 24322 lines and left
11479 for sampling. Corpus: HC3 all.jsonl, SHA-256
ee231f82283d754050a4dc58ecf9331afaf5daea7283c6da0b096ed0fb2774cf.

The instances were made with the same generator version as the v4 and v5 packages, with one
added option that excludes the lines above.

Checks
------

  - Overlap with the development samples above: 0 by corpus line, 0 by normalized question text
    and 0 by normalized answer text.
  - The modified generator, run without the exclusion option, reproduces two v5 instances
    (hc3_q150_seed45 and hc3_q100_seed43_k3) byte for byte (.csv and .csv.recnik.tsv).
  - All 42 new instances were generated a second time from scratch and compared byte for byte
    with the package files (.csv and .csv.recnik.tsv): identical.
  - On 8 November the whole set was rebuilt from scratch in a different environment (Python
    3.10.12, NumPy 2.2.6, SciPy 1.15.3 instead of Python 3.9.23, NumPy 1.21.6, SciPy 1.9.3):
    all 42 .csv and .csv.recnik.tsv files and manifest.csv are identical byte for byte.
  - Clique version: node lines are identical to the 9 November files, the set of
    document-word edges is identical, and the added edges are exactly the d(d-1)/2 pairs of
    the d documents, with no word-word edges.
  - Every file in this package matches SHA256SUMS.txt.
