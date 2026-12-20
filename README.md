# Graph Decompositions with Per-Cluster Boundary Guarantees and Optimal Strong Diameter

**Bodhayan Roy**  
Contact: [bodhayan.roy@gmail.com](mailto:bodhayan.roy@gmail.com)  
20 December 2026

[**Read the paper (PDF)**](Graph_Decompositions.pdf) · [**LaTeX source**](Graph_Decompositions.tex) · [**Computational verification**](https://github.com/broy-j/graph-decompositions-per-cluster-boundaries/tree/main/Graph_Verification)

---

## Overview

This repository contains the research manuscript *Graph Decompositions with Per-Cluster Boundary Guarantees and Optimal Strong Diameter*.

The paper gives an affirmative answer to an open question posed by Barna Saha, Yinzhan Xu and Christopher Ye in Section 1.5, Question 2 of their paper [Almost Optimal Multiple Source Shortest Paths and Reachability](https://arxiv.org/abs/2606.26554).

The central result establishes that every finite undirected unweighted graph admits a partition into connected clusters of logarithmic strong diameter, with the neighborhood of every cluster bounded in proportion to its own size.

The paper establishes a stronger simultaneous guarantee controlling both sides of every cluster boundary at every radius, together with deterministic algorithms and matching worst-case diameter bounds.

**Readers interested in the original open question can begin directly with the elementary proof on page 4 of the [manuscript](Graph_Decompositions.pdf).**

## Contents

- [The original problem](#the-original-problem)
- [Main results](#main-results)
- [Additional results](#additional-results)
- [Central proof technique](#central-proof-technique)
- [Guide to the manuscript](#guide-to-the-manuscript)
- [Remaining open problem](#remaining-open-problem)
- [Repository contents](#repository-contents)
- [Building the manuscript](#building-the-manuscript)
- [Computational verification](#computational-verification)
- [Use of generative artificial intelligence](#use-of-generative-artificial-intelligence)
- [Related literature](#related-literature)
- [Citation](#citation)
- [Feedback](#feedback)

---

## The original problem

Let *G* = (*V*, *E*) be an undirected unweighted graph on *n* vertices. For a set *C* ⊆ *V*, let *N[C]* denote its closed neighborhood, consisting of the vertices of *C* together with all their neighbors.

Does there exist an efficiently computable partition of *V* into clusters C₁, C₂, …, Cₖ such that, for every *i*,

> **|N[Cᵢ]| = O(|Cᵢ|)**

and

> **diam(Cᵢ) = O(log n)?**

The requirement that the neighborhood bound hold **individually for every cluster** is essential.

For example, consider a star graph partitioned into singleton clusters. The sum of the closed-neighborhood sizes is only 3n − 2, yet the cluster containing the center has a closed neighborhood of size n.

Thus, a linear bound on the aggregate neighborhood size alone does not imply the desired individual guarantee.

A further distinction concerns the diameter of a cluster.

- **Weak diameter** measures distances between vertices of the cluster in the original graph.
- **Strong diameter** measures distances within the subgraph induced by the cluster.

The results in this paper achieve strong diameter guarantees.

---

## Main results

### 1. An elementary solution to the original question

**Proposition 1.1 — Page 4**

Every finite undirected unweighted graph admits a partition into connected clusters such that every cluster *C* satisfies

> **|N[C]| ≤ 2|C|**

and

> **diam(G[C]) ≤ 2 + 2 log<sub>33/32</sub> |C|.**

The proof uses an exponentially penalized system of additively weighted Voronoi centers.

An elementary deterministic polynomial-time algorithm follows from the same argument.

Both the existence proof and the elementary algorithm are presented on a single page of the manuscript.

### 2. Simultaneous boundary guarantees at all radii

**Theorem 2.1 — Page 5**

For every 0 < ε ≤ 1, there exists a single partition into connected clusters such that, for every cluster *C* and every real radius *r* ≥ 0 simultaneously,

> **b<sub>r</sub>(C) + i<sub>r</sub>(C) ≤ ((1 + ε)<sup>r</sup> − 1)|C|**

and

> **diam(G[C]) ≤ (64/ε) log(1 + ε|C|).**

Here,

- b<sub>r</sub>(C) counts vertices outside C at distance at most r from C.
- i<sub>r</sub>(C) counts vertices inside C at distance at most r from its complement.
- Strong diameter is measured within the induced subgraph G[C].

The same partition satisfies all these inequalities simultaneously.

In particular, taking r = 1 gives

> **b₁(C) + i₁(C) ≤ ε|C|.**

Consequently,

> **|N[C]| ≤ (1 + ε)|C|.**

The paper also establishes weighted extensions and stability under perturbations of the center heights.

### 3. Optimality of the diameter bound

**Theorem 3.1 — Page 8**

The worst-case dependence on n and ε is optimal up to absolute constant factors.

For every n ≥ 3 and every 0 < ε ≤ 1, there exists an n-vertex tree of maximum degree three on which every partition into connected clusters satisfying the weaker exterior radius-one requirement

> **b₁(C) ≤ ε|C|**

contains a cluster of diameter at least

> **Ω((1/ε) log(1 + εn)).**

Thus, even restricting the input to trees of maximum degree three and controlling only the exterior boundary does not permit an asymptotic improvement in the worst-case diameter bound.

### 4. Efficient deterministic algorithms

**Theorems 4.1 and 4.4 — Pages 9–13**

For fixed rational 0 < ε ≤ 1 and fixed δ > 0, the paper gives deterministic algorithms achieving the two-sided radius-one guarantee

> **b₁(C) + i₁(C) ≤ ε|C|.**

The following time–diameter tradeoffs are obtained.

| Running time | Strong diameter |
|---|---|
| Õ(m + n<sup>1+δ</sup>) | O(log n) |
| Õ(m + n) | O(log² n) |

Here m denotes the number of edges. The tilde suppresses polylogarithmic factors. The hidden constants may depend on ε and, where applicable, δ.

The paper also gives density-sensitive bounds and near-linear-time constructions with logarithmic strong diameter for several graph classes.

### 5. Application to multiple-source shortest paths

**Corollary 4.7 — Page 14**

Applying the reduction of Saha, Xu and Ye to the deterministic decomposition gives an algorithm for computing distances from k specified sources in an undirected unweighted graph in time

> **Õ(n² + T(k, n, n)),**

where T(k, n, n) is a deterministic rectangular Boolean matrix multiplication time bound satisfying the monotonicity and scaling assumptions stated in the paper.

The shortest-path reduction is due to Saha, Xu and Ye. The present paper supplies a deterministic decomposition with the required diameter and aggregate neighborhood guarantees.

### 6. Deterministic construction for all radii

**Theorem 5.1 — Page 15**

For every fixed rational 0 < ε ≤ 1, a deterministic algorithm constructs a connected partition satisfying the simultaneous two-sided boundary guarantee at all real radii, with strong diameter less than

> **(1030/ε) log(1 + ε|C|).**

The running time is

> **Õ(n² + min{nm, M(n)}),**

where M(n) denotes a deterministic exact matrix multiplication time bound for matrices with logarithmic-bit integer entries.

Given the distance matrix of the graph, the construction takes Õ(n²) time.

---

## Additional results

The manuscript also contains results on the following topics.

### Structural and algorithmic results

- Extensions to positive vertex masses and positive edge lengths.
- Stability of the decomposition under perturbations of the center heights.
- Integer-height representations of partitions satisfying simultaneous boundary guarantees.
- Density-sensitive deterministic graph decomposition.
- Optimal tradeoffs between bag diameter and weighted quotient density in a contraction model.
- Local implementations using bounded-radius neighborhoods.
- Algorithms for graphs supplied with bounded-treewidth decompositions or bounded-clique-width expressions.

### Dynamic data structures and conditional lower bounds

- Conditional lower bounds under the Online Matrix-Vector Multiplication (OMv) conjecture.
- Exact reporting of distinct boundary vertices under dynamic forest updates.
- Conditional lower bounds for fresh uniform boundary sampling.
- Conditional lower bounds for exact boundary threshold decisions.
- Compact deterministic reporting of capped boundary sets.

### Sketching and space complexity

- Quadratic space lower bounds for simultaneous exterior boundary threshold sketches.
- Quadratic space lower bounds for simultaneous balanced two-sided boundary threshold sketches.
- Information-theoretic storage lower bounds for capped boundary reporting.

### Alternative constructions and limitations

- Execution-sensitive deterministic algorithms using rooted forests.
- Connected seed expansion through positive-penalty cut optimization.
- Sufficient conditions for completing partial graph partitions.
- Limitations of particular local merging and repair procedures.

---

## Central proof technique

Assign a nonnegative height h<sub>v</sub> to every vertex v.

For each vertex x, define its score by

> **S(x) = max<sub>v ∈ V</sub> {h<sub>v</sub> − d<sub>G</sub>(v, x)}.**

Each vertex is assigned to a center attaining this maximum, with a consistent rule for breaking ties.

The resulting clusters have a useful shortest-path closure property. If a vertex belongs to a cluster, every shortest path from that vertex to its winning center remains inside the cluster.

This property gives connectivity and a direct bound on strong diameter in terms of the height of the center.

The central idea is to optimize a potential of the form

> **Φ(h) = ∑<sub>x ∈ V</sub> S(x) − ∑<sub>v ∈ V</sub> c(h<sub>v</sub>),**

where c is a suitably chosen convex penalty function.

The first term rewards large winning scores. The second term penalizes excessively large center heights.

At an optimum, two complementary perturbations provide the essential estimates.

- **Decreasing a center height** bounds the height of that center in terms of the size of its cluster.
- **Increasing a center height** bounds the number of nearby vertices that could be captured by the cluster.

For the elementary result, it suffices to consider a decrease of one unit and an increase of four units.

For the stronger simultaneous result, a symmetric perturbation argument controls the number of vertices whose competing scores are nearly equal. This yields bounds on both sides of every cluster boundary at every radius.

The elementary version of the argument occupies a single page of the manuscript.

---

## Guide to the manuscript

The paper contains 35 pages, 34 numbered mathematical results and five figures.

| Section | Topic | Pages |
|---|---|---|
| 1 | Introduction and elementary proof | 1–4 |
| 2 | Optimal-scale structural theorem | 5–7 |
| 3 | Matching lower bound on trees | 8 |
| 4 | Density-sensitive deterministic construction and shortest paths | 9–15 |
| 5 | Deterministic all-radii construction | 15–17 |
| 6 | Algorithms on compact graph descriptions | 18–20 |
| 7 | Dynamic interfaces and sketch lower bounds | 20–25 |
| 8 | Execution-sensitive deterministic construction | 26–30 |
| 9 | Cut-based partial assembly | 30–34 |
| 10 | Discussion and open problems | 34 |
| | References | 35 |

### Suggested reading order

Readers interested primarily in the original open question may begin with the following results.

1. **Proposition 1.1, page 4** — Elementary proof and polynomial-time algorithm.
2. **Theorem 2.1, pages 5–7** — Stronger simultaneous boundary guarantee.
3. **Theorem 3.1, page 8** — Matching worst-case diameter lower bound.
4. **Theorem 4.4, page 12** — Efficient deterministic construction.
5. **Corollary 4.7, page 14** — Application to multiple-source shortest paths.

Figure 1 on page 3 presents the main dependencies between the mathematical results.

---

## Remaining open problem

An important remaining question is whether every undirected unweighted graph admits a deterministic algorithm running in

> **Õ(m + n)**

time that simultaneously achieves

> **b₁(C) + i₁(C) ≤ ε|C|**

and

> **diam(G[C]) = O(log n)**

for every cluster C and every fixed rational 0 < ε ≤ 1.

The corresponding near-linear-time construction satisfying the stronger simultaneous all-radii guarantee also remains open.

The manuscript establishes several results towards these objectives. The conditional lower bounds for dynamic boundary interfaces do not establish a lower bound for the static decomposition problem itself.

---

## Repository contents

| File or directory | Description |
|---|---|
| [Graph_Decompositions.pdf](Graph_Decompositions.pdf) | Complete research manuscript |
| [Graph_Decompositions.tex](Graph_Decompositions.tex) | Standalone LaTeX source, including figures and bibliography |
| [Graph_Verification/](https://github.com/broy-j/graph-decompositions-per-cluster-boundaries/tree/main/Graph_Verification) | Computational verification programs, reference results and documentation |
| [README.md](README.md) | Research overview and repository documentation |

## Building the manuscript

The manuscript can be compiled using pdfLaTeX with the required standard LaTeX packages, including TikZ.

```bash
pdflatex Graph_Decompositions.tex
pdflatex Graph_Decompositions.tex
pdflatex Graph_Decompositions.tex
```

All figures are generated directly from the LaTeX source. The bibliography is included in the source file.

---

## Computational verification

The computational verification suite is available in the [Graph_Verification directory](https://github.com/broy-j/graph-decompositions-per-cluster-boundaries/tree/main/Graph_Verification).

The suite contains eight verification programs, a unified test runner, reference results and accompanying documentation.

### Requirements

- Python 3.11 or later.
- Python standard library.
- No external Python packages or network access required.

### Running the verification suite

From the repository root, run the following commands on Linux or another Unix-like system.

```bash
cd Graph_Verification
if [ -d verification ]; then
    cd verification
fi
python3 run_all.py
```

Alternatively, navigate to the directory containing `run_all.py` and execute:

```bash
python3 run_all.py
```

A successful execution ends with the following message.

```text
All eight finite checks passed.
```

### Verification programs

| Program | Scope |
|---|---|
| `verify_graph.py` | Elementary decomposition, weighted height dynamics, all-radii construction and multiple-source shortest paths |
| `verify_paths.py` | Path optima, numerical estimates and rounded penalty calculations |
| `verify_tree_omv.py` | Subdivided-tree lower bounds and the OMv reporting reduction |
| `verify_decreases.py` | Local recomputation after height decreases and Boolean matrix-vector decision reductions |
| `verify_certificates.py` | Sparse vertex-failure certificates and boundary preservation |
| `verify_sketches.py` | Balanced boundary threshold constructions and associated inequalities |
| `verify_forest.py` | Protected forest decreases, witness processing and subtree transfers |
| `verify_cuts.py` | Seeded cut optimization, donor subtraction, rounding and merger constructions |
| `run_all.py` | Unified verification runner |
| `expected.json` | Reference results for regression testing |

### Selected computational checks

The mathematical arguments have been supplemented by computational checks on finite instances.

| Experiment | Number of cases |
|---|---:|
| Labelled simple graphs on one through six vertices | 33,867 |
| Source-distance rows compared with ordinary breadth-first search | 202,824 |
| Elementary height increases on the exhaustive small-graph instances | 33,908 |
| Weighted height-increase operations | 9,314 |
| Legal height-decrease stress tests | 8,516 |
| Boolean matrix-vector threshold calibrations | 4,096 |
| Boolean matrix-vector product bits checked | 12,288 |
| Vertex-failure sets examined in the certificate tests | 292,266 |
| All-radius boundary comparisons in the certificate tests | 4,593,540 |
| Seeded cut minimizers examined | 378 |
| Jobs rounded in the assignment tests | 1,070 |

All eight verification programs passed their respective checks during preparation of this manuscript.

These computations provide supplementary evidence for the mathematical arguments. They do not constitute formal proofs of the general theorems, conjectural lower bounds or asymptotic running times.

The programs are designed to check mathematical identities, reductions and finite instances. They do not implement every asymptotically efficient algorithm or external data structure used in the paper.

---

## Use of generative artificial intelligence

The mathematical results presented in this paper were generated using generative artificial intelligence (ChatGPT, developed by OpenAI), including ChatGPT Pro.

AI was used extensively throughout the research process, including:

- Problem formulation and generation of conjectures.
- Development of mathematical results and proofs.
- Design and analysis of algorithms.
- Construction of hardness reductions.
- Generation of examples and counterexamples.
- Implementation and execution of computational verification programs.
- Literature searches.
- Correctness and novelty audits.
- Preparation and revision of the manuscript.

The author assumes full responsibility for the correctness and originality of the results.

The manuscript is a research preprint. Independent mathematical scrutiny, verification, corrections and identification of relevant prior work are welcome.

---

## Related literature

1. Barna Saha, Yinzhan Xu and Christopher Ye. [Almost Optimal Multiple Source Shortest Paths and Reachability](https://arxiv.org/abs/2606.26554), 2026.

2. Nathan Tung and Richard Ueltzen. [On Efficient Graph Covers and Steered Random Walks](https://arxiv.org/abs/2607.25016), 2026.

3. Gary L. Miller, Richard Peng and Shen Chen Xu. [Parallel Graph Decompositions Using Random Shifts](https://arxiv.org/abs/1307.3692), 2013.

4. Monika Henzinger, Sebastian Krinninger, Danupon Nanongkai and Thatchaphol Saranurak. [Unifying and Strengthening Hardness for Dynamic Problems via the Online Matrix-Vector Multiplication Conjecture](https://arxiv.org/abs/1511.06773), 2015.

5. Hiroshi Nagamochi and Toshihide Ibaraki. [A Linear-Time Algorithm for Finding a Sparse k-Connected Spanning Subgraph of a k-Connected Graph](https://doi.org/10.1007/BF01758778), 1992.

6. Monika Henzinger, Evangelos Kosinas, Robin Münk and Harald Räcke. [Efficient Contractions of Dynamic Graphs – With Applications](https://doi.org/10.4230/LIPIcs.ESA.2025.36), 2025.

A complete bibliography is included in the manuscript.

---

## Citation

If you use the results, proofs or computational verification programs in this repository, please cite the accompanying manuscript.

```bibtex
@misc{roy2026graphdecompositions,
  author = {Roy, Bodhayan},
  title = {Graph Decompositions with Per-Cluster Boundary
           Guarantees and Optimal Strong Diameter},
  year = {2026},
  month = {December},
  note = {Research preprint},
  url = {https://github.com/broy-j/graph-decompositions-per-cluster-boundaries}
}
```

## Feedback

Comments, corrections, independent verification and references to related work are welcome through [GitHub Issues](https://github.com/broy-j/graph-decompositions-per-cluster-boundaries/issues) or by email at [bodhayan.roy@gmail.com](mailto:bodhayan.roy@gmail.com).

In particular, feedback concerning mathematical correctness, related results, alternative proofs, algorithmic improvements and possible applications is welcome.
