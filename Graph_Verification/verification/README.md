# Computational verification

Supplement to *Graph Decompositions with Per-Cluster Boundary Guarantees and Optimal Strong Diameter*, 20 December 2026.

These programs check selected finite instances and intermediate identities. They complement the mathematical proofs. They do not establish asymptotic bounds, priority or the OMv conjecture.

## Reproduce the checks

Use Python 3.11 or newer. No additional packages, network access or external data are needed. From the repository root, run

```bash
python3 verification/run_all.py
```

Alternatively, inside this directory run `python3 run_all.py`. The runner launches each checker with Python's isolated mode, compares its JSON output against [expected.json](expected.json) after excluding timing fields and exits with an error on a mismatch. The exhaustive graph test can take a minute or longer. A successful run ends with **All eight finite checks passed.**

To inspect a single result, run the corresponding file, for example `python3 verification/verify_graph.py`. Keep assertions enabled and keep the files together. The decrease tests reuse reference functions from the graph script. The expected results are regression baselines from the manuscript audit.

## What is tested

| Program | Manuscript | Finite checks |
|---|---|---|
| [verify_graph.py](verify_graph.py) | §§1, 4, 5 | Elementary construction on all 33,867 labelled simple graphs of orders one through six and additional paths. Batched distance computation compared against 202,824 ordinary BFS source rows. Weighted and all-radii moves on seeded examples. |
| [verify_paths.py](verify_paths.py) | §§2, 8 | Path optima with 56-digit decimal precision, integer radius inequalities and rounded costs in Figure 5. |
| [verify_tree_omv.py](verify_tree_omv.py) | §§3, 7 | Subdivided-tree root cells and the reporting reduction with online vector changes. |
| [verify_decreases.py](verify_decreases.py) | §§4, 7 | Local recomputation versus full rebuilding on 8,516 legal decreases from constructed states. Threshold calibration and 12,288 product bits over every Boolean matrix of order three and every input vector. |
| [verify_certificates.py](verify_certificates.py) | §7 | Small-graph vertex-failure certificates, component preservation and boundary comparisons. |
| [verify_sketches.py](verify_sketches.py) | §7 | Balanced threshold gadget, first affirmative answer and boundary subadditivity. |
| [verify_forest.py](verify_forest.py) | §8 | Protected decreases on a path and pairs of stars, including witness orders that transfer the original root. |
| [verify_cuts.py](verify_cuts.py) | §9 | Seeded minimization, donor subtraction, rounding and merger examples. |

The distance checker uses direct row unions. The programs do not implement the full fast matrix multiplication, dynamic cutset or flow algorithms. Constructed stress states need not be reachable from initialization. The path optimization uses finite precision.

ChatGPT, including ChatGPT Pro, was used extensively to develop and check the mathematical results and verification programs. The manuscript gives the full disclosure.
