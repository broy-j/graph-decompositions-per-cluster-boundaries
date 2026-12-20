# Graph Decompositions with Per-Cluster Boundary Guarantees and Optimal Strong Diameter

**Bodhayan Roy**  
Contact: [bodhayan.roy@gmail.com](mailto:bodhayan.roy@gmail.com)  
20 December 2026

[**Read the paper (PDF)**](Graph_Decompositions.pdf) · [**LaTeX source**](Graph_Decompositions.tex)

---

## Overview

This repository contains the research manuscript *Graph Decompositions with Per-Cluster Boundary Guarantees and Optimal Strong Diameter*.

The paper gives an affirmative answer to an open question posed by Barna Saha, Yinzhan Xu and Christopher Ye in Section 1.5, Question 2 of their paper [Almost Optimal Multiple Source Shortest Paths and Reachability](https://arxiv.org/abs/2606.26554).

The central result establishes that every finite undirected unweighted graph admits a partition into connected clusters of logarithmic strong diameter, with the neighborhood of every cluster bounded in proportion to its own size.

The paper establishes a stronger simultaneous guarantee controlling both sides of every cluster boundary at every radius, together with deterministic algorithms and matching worst-case diameter bounds.

## The original problem

Let *G* = (*V*, *E*) be an undirected unweighted graph on *n* vertices. For a set *C* ⊆ *V*, let *N[C]* denote its closed neighborhood.

Does there exist an efficiently computable partition of *V* into clusters C₁, C₂, …, Cₖ such that, for every *i*,

> **|N[Cᵢ]| = O(|Cᵢ|)**

and

> **diam(Cᵢ) = O(log n)?**

The requirement that the neighborhood bound hold **individually for every cluster** is essential.

For example, consider a star graph partitioned into singleton clusters. The sum of the closed-neighborhood sizes is only 3n − 2, yet the cluster containing the center has a closed neighborhood of size n.

Thus, a linear bound on the aggregate neighborhood size alone does not imply the desired individual guarantee.

## Main results

### 1. An elementary solution to the original question

**Proposition 1.1 — Page 4**

Every finite undirected unweighted graph admits a partition into connected clusters such that every cluster *C* satisfies

> **|N[C]| ≤ 2|C|**

and

> **diam(G[C]) ≤ 2 + 2 log<sub>33/32</sub> |C|.**

The proof uses an exponentially penalized system of additively weighted Voronoi centers.

An elementary deterministic polynomial-time algorithm follows from the same argument.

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

The paper also establishes weighted extensions and stability under perturbations of the center heights.

### 3. Optimality of the diameter bound

**Theorem 3.1 — Page 8**

The worst-case dependence on n and ε is optimal up to absolute constant factors.

Even on trees of maximum degree three, the weaker exterior radius-one requirement

> **b₁(C) ≤ ε|C|**

can force some cluster to have diameter

> **Ω((1/ε) log(1 + εn)).**

### 4. Efficient deterministic algorithms

**Theorems 4.1 and 4.4 — Pages 9–13**

For fixed rational 0 < ε ≤ 1 and fixed δ > 0, the paper gives deterministic algorithms achieving the two-sided radius-one guarantee

> **b₁(C) + i₁(C) ≤ ε|C|.**

| Running time | Strong diameter |
|---|---|
| Õ(m + n<sup>1+δ</sup>) | O(log n) |
| Õ(m + n) | O(log² n) |

Here m denotes the number of edges. The tilde suppresses polylogarithmic factors. The hidden constants may depend on ε and, where applicable, δ.

### 5. Application to multiple-source shortest paths

**Corollary 4.7 — Page 14**

Applying the reduction of Saha, Xu and Ye to the deterministic decomposition gives an algorithm for computing distances from k specified sources in an undirected unweighted graph in time

> **Õ(n² + T(k, n, n)),**

where T(k, n, n) is a deterministic rectangular Boolean matrix multiplication time bound satisfying the monotonicity and scaling assumptions stated in the paper.

## Additional results

The manuscript also contains results on:

- Deterministic construction of partitions satisfying the simultaneous all-radii guarantee.
- Algorithms for graphs supplied with bounded-treewidth decompositions or bounded-clique-width expressions.
- Optimal tradeoffs between bag diameter and weighted quotient density in a contraction model.
- Conditional lower bounds under the Online Matrix-Vector Multiplication (OMv) conjecture.
- Compact deterministic reporting of distinct boundary vertices.
- Quadratic space lower bounds for simultaneous boundary threshold sketches.
- Execution-sensitive deterministic algorithms using rooted forests.
- Seeded graph cuts, partial partition completion and limitations of local merging procedures.

## Central proof technique

Assign a nonnegative height h<sub>v</sub> to every vertex v.

For each vertex x, define its score by

> **S(x) = max<sub>v ∈ V</sub> {h<sub>v</sub> − d<sub>G</sub>(v, x)}.**

Each vertex is assigned to a center attaining this maximum, with a consistent rule for breaking ties.

The resulting clusters have a useful shortest-path closure property.

The key idea is to optimize a potential of the form

> **Φ(h) = ∑<sub>x ∈ V</sub> S(x) − ∑<sub>v ∈ V</sub> c(h<sub>v</sub>),**

where c is a suitably chosen convex penalty function.

The optimality conditions obtained by increasing and decreasing individual center heights yield bounds on cluster sizes, boundary vertices and strong diameters.

The elementary version of this argument occupies a single page of the manuscript.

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

Readers interested primarily in the original open question may begin with **Proposition 1.1 on page 4**, followed by Theorem 2.1 and Theorem 3.1.

## Remaining open problem

An important remaining question is whether every undirected unweighted graph admits a deterministic algorithm running in

> **Õ(m + n)**

time that simultaneously achieves

> **b₁(C) + i₁(C) ≤ ε|C|**

and

> **diam(G[C]) = O(log n)**

for every cluster C and every fixed rational 0 < ε ≤ 1.

The manuscript establishes several results towards this objective. The conditional lower bounds for dynamic boundary interfaces do not establish a lower bound for the static decomposition problem itself.

## Repository contents

| File | Description |
|---|---|
| [Graph_Decompositions.pdf](Graph_Decompositions.pdf) | Complete research manuscript |
| [Graph_Decompositions.tex](Graph_Decompositions.tex) | Standalone LaTeX source, including figures and bibliography |

## Building the manuscript

The manuscript can be compiled using pdfLaTeX with the required standard LaTeX packages, including TikZ.

```bash
pdflatex Graph_Decompositions.tex
pdflatex Graph_Decompositions.tex
pdflatex Graph_Decompositions.tex
```

All figures are generated directly from the LaTeX source.

## Computational verification

The mathematical arguments have been supplemented by computational checks on finite instances.

These include:

- Exhaustive checks of the elementary construction on all 33,867 labelled simple graphs with one through six vertices.
- Comparison of 202,824 computed source-distance rows with ordinary breadth-first search.
- Tests of weighted height dynamics and local recomputation after height decreases.
- Exhaustive checks of a Boolean matrix-vector decision reduction on matrices of order three.
- Tests of protected forest operations, boundary certificates, cut constructions and rounding procedures.

These computations provide supplementary evidence for the mathematical arguments. They do not constitute formal proofs of the general theorems or their asymptotic running times.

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

## Related literature

1. Barna Saha, Yinzhan Xu and Christopher Ye. [Almost Optimal Multiple Source Shortest Paths and Reachability](https://arxiv.org/abs/2606.26554), 2026.
2. Nathan Tung and Richard Ueltzen. [On Efficient Graph Covers and Steered Random Walks](https://arxiv.org/abs/2607.25016), 2026.
3. Gary L. Miller, Richard Peng and Shen Chen Xu. [Parallel Graph Decompositions Using Random Shifts](https://arxiv.org/abs/1307.3692), 2013.

A complete bibliography is included in the manuscript.

## Citation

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

Comments, corrections, independent verification and references to related work are welcome through GitHub Issues or by email at [bodhayan.roy@gmail.com](mailto:bodhayan.roy@gmail.com).
