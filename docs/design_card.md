# Design card: AlderWeft (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.545 | 0.614 |
| raxml-ng-fast | 0.576 | 0.507 |
| veryfasttree | 0.545 | 0.614 |
| iqtree-fast | 0.773 | 0.721 |
| veryfasttree-cuda | 0.545 | 0.614 |

iqtree-fast explains the largest share of this tool's components alone (0.721).

## Outside the library

RUS is 0.064: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 13 unmapped items as explained gives RUS 0.039; counting them as unexplained gives 0.388.

The reference tools score 0.000 to 0.139 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.064, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| substitution_model | `substitution_model/partition_model/partitioned_model/edge_linked_equal` | published_in_field | IQ-TREE defines edge-equal, edge-proportional and edge-unlinked partition models, and RAxML-NG offers edge-proportional branch lengths for multi-gene alignments. | model.hpp:109-115; driver.hpp:260-266 |
| topology_search | `topology_search/stochastic_search/iterated_perturbation_search/unlisted` | published_in_field | IQ-TREE perturbs a tree of its candidate set by 0.5(n-3) random NNIs, hill-climbs, and stops after 100 unsuccessful perturbations; its predecessor IQPNNI removed a random fraction of taxa and reinserted them by important quartet puzzling. | driver.hpp:273-283 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| distance_estimation | Missing matrix entries are estimated from tested two-edge bridges through other taxa, with fallbacks when no bridge is found. | The bridge depends on other taxa, outside the codebook's two-sequence distance method. |
| distance_estimation | Backbone reconstruction fits distances between clades represented by conditional likelihood vectors at their frontier. | The profile-distance method specifies per-site subtree state frequencies. Here the distance is a fitted connecting length between conditional likelihood vectors. |
| substitution_model | Accepted gap markers follow a stationary binary transition process with pooled frequency and shared decay. | The codebook covers the shared-edge relationship between blocks but has no binary substitution-model method. |
| likelihood_evaluation | A sampled set of patterns, sometimes selected to preserve coverage of sparse taxa, supplies the working likelihood objective. | Pattern sampling changes the data used for scoring. Neither local branch refitting nor reference-difference likelihood describes that approximation. |
| topology_search | The search can preserve existing frontier clades, rebuild their connecting backbone and test the expanded tree. | Subset decomposition and merging builds trees on separate taxon subsets. This move retains the clade interiors and searches their connections. |
| topology_search | Regional refinement optimizes parts of an incumbent tree using outside conditional likelihoods and checks merged proposals globally. | The local searches remain conditioned on the surrounding tree, outside the listed subset-tree construction and merging method. |
| topology_search | Site-resampled restarts thin pattern weights, search the changed objective and test the resulting candidate on all active patterns. | The restart perturbs the objective rather than the starting topology. It selects a candidate tree and produces no branch support. |
| parameter_optimisation | The two-taxon path uses bracketed ternary search and endpoint comparisons for the connecting length. | Ternary search is a distinct derivative-free optimizer from Brent search. |
| parameter_optimisation | The shared binary-marker decay is selected by evaluating a finite grid of candidate values. | No optimizer method covers enumeration of a fixed grid. |
| parameter_optimisation | The program calibrates model parameters and scale on an induced tree, transfers the scale and can refit parameters on the full taxon set later. | This is a staged calibration schedule. The extraction does not report alternating model and length blocks to a score-gain convergence threshold. |
| model_selection | Protein calibration chooses between LG and empirical frequencies by a sampled log-likelihood gain rule. | The comparison uses neither a named information criterion nor a hierarchy of likelihood-ratio tests. |
| model_selection | The program fits four- and eight-category gamma models and tests the gain against variation in paired site scores. | The paired score rule has no model-comparison method in the codebook. |
| model_selection | A tree-based permutation screen determines whether to include the binary-marker process. | Selection by observed and permuted parsimony costs falls outside the listed model-comparison and partition-merging methods. |

Slots in which the mapping found no component: model_selection, branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6.2-astra, prompt version extraction_v2, 117 anchors checked against the source.
- Mapper: gpt-6.2-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
