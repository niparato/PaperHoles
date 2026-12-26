# PaperHoles

[日本語](README.md)

This is a list of published papers in which a theorem or another claim was judged to fail on an explicit example that satisfies all assumptions of the paper. We looked at 10,956 papers: conferences in AI, reinforcement learning and theoretical computer science, and combinatorics journals.

There are two lists. They differ in what a natural repair of the claim leaves of the paper's contribution.

- Main result refuted: 273 papers. We found no natural repair that keeps everything the abstract and the introduction announce.
- False as printed, repairable: 195 papers. The claim is false as printed, but a corrected condition, formula or algorithm makes it true, and the abstract and the introduction can stay as they are.

The [report](report/report.pdf) (PDF) gives the rates, the checks and the limits of this list. The papers of the first list are those that the report counts under "no repair found". Its tables and scripts and the instructions of the AI agents are in [report](report/).

## AI did this work

- AI models searched for the counterexamples and reviewed them.
- In an external review another AI model, which had no part in the search or in the earlier reviews, read each paper again. It saw the earlier verdict, so the review was not blind. Both lists hold only papers whose counterexample this review kept.
- In December 2026 we checked 471 papers again, all except those on cryptography. A new AI agent for each paper recomputed the counterexample from the text of the paper, compared the example with every assumption, and looked for a natural repair of the claim.
- This recheck decided 468 papers, and the printed claim is false in all of them. In 188 it found a repair that keeps the paper's contribution, in 1 the error is only a slip, and in 6 the claim is not one of the contributions; these papers form the second list.
- We had withdrawn PH2_2301 and PH2_4548 in the version of 24 December. The recheck confirmed that their claims fail, so they are listed again.
- The line between the lists depends on what one accepts as a natural repair and as the contribution of the paper. Doubtful cases went to the second list.
- The model of the recheck comes from another provider than the model of the external review and the models that found most of the counterexamples. A model of its own family did part of the first reviews.
- No human expert has checked the entries. Please check a counterexample against the paper before you rely on it.
- An entry is about the claim that it names. It does not say that the rest of the paper is wrong.
- Corrections from authors and readers are welcome as Issues.

## Counts (2026-12-26)

| Round | Papers | Main result refuted | False as printed, repairable | Smaller errors found earlier |
|---|---:|---:|---:|---:|
| Round 1 (conferences, mostly reinforcement learning) | 287 | 9 | 8 | 4 |
| Round 2 (conferences and journals in AI and theoretical computer science) | 9,712 | 263 | 183 | 90 |
| Round 3 (combinatorics journals) | 890 | 1 | 0 | 1 |
| Round 4 (award papers of 2025 and 2026, orals of NeurIPS 2026) | 67 | 0 | 4 | 0 |
| Total | 10,956 | 273 | 195 | 95 |

The recheck has no verdict for 6 further papers.

## How to read an entry

Each entry of the two lists has the same explanation in Japanese and, further down, in English. It has five parts. The files of 3 entries hold only the earlier records, in Japanese.

- Claim: the number and the page of the claim, a quotation from the paper, and the meaning of the symbols
- Counterexample: an example in which every value is given, and the computation
- Assumptions: why the example satisfies the assumptions of the paper
- Where the proof fails: the step of the paper's proof that does not hold for the example
- Repair: a change that excludes the example or makes the claim true, and what is lost by it; for a repairable claim also why the repaired claim is true

Pages are pages of the PDF, counted from 1. The [scripts](checks/) recompute the numbers of the explanations. The earlier records of the reviews are in [history](history/), in Japanese; some of them use another example.

## Main result refuted: 273

[Table (TSV)](real-main.tsv)

### Round 1 (conferences, mostly reinforcement learning): 9

| ID | Paper | Venue | Claim that fails | Confidence, external review | Confidence, recheck |
|---|---|---|---|---|---|
| [PH1_001](cases/PH1_001.md#in-english) | Analysis of approximate linear programming solution to Markov decision problem with log barrier function | ICLR 2026 | Theorem 1 | high | medium |
| [PH1_014](cases/PH1_014.md#in-english) | Occupancy Reward Shaping: Improving Credit Assignment for Offline Goal-Conditioned Reinforcement Learning | ICLR 2026 | Theorem 1 | high | high |
| [PH1_102](cases/PH1_102.md#in-english) | Achieving Equilibrium Under Utility Heterogeneity: An Agent-Attention Framework for Multi-Agent Multi-Objective Reinforcement Learning | AAAI 2026 | Theorem 1 | high | high |
| [PH1_121](cases/PH1_121.md#in-english) | From Feasible to Practical: Pareto-Optimal Synthesis Planning | ICML 2026 | Theorem 3.4 | medium | medium |
| [PH1_126](cases/PH1_126.md#in-english) | Inference of Altruism and Intrinsic Rewards in Multi-Agent Systems | AAMAS 2026 | Theorem 1 | high | high |
| [PH1_133](cases/PH1_133.md#in-english) | Multi-Agent Corridor Reasoning for Multi-Agent Path Finding | AAAI 2026 | Theorem 3 | high | high |
| [PH1_142](cases/PH1_142.md#in-english) | Potentially Optimal Joint Actions Recognition for Cooperative Multi-Agent Reinforcement Learning | ICLR 2026 | Theorem 2 | medium | high |
| [PH1_150](cases/PH1_150.md#in-english) | Robust Constrained Markov Games: Multi-Agent Decision-Making under Model Uncertainty and Constraints | UAI 2026 | Theorem 5.7 | high | high |
| [PH1_222](cases/PH1_222.md#in-english) | Best-Effort Policies for Robust Markov Decision Processes | AAAI 2026 | Theorem 3 | medium | high |

### Round 2 (conferences and journals in AI and theoretical computer science): 263

| ID | Paper | Venue | Claim that fails | Confidence, external review | Confidence, recheck |
|---|---|---|---|---|---|
| [PH2_0304](cases/PH2_0304.md#in-english) | Theoretical Convergence Guarantees for Variational Autoencoders | AISTATS 2025 | Theorem 3.3 | high | high |
| [PH2_0327](cases/PH2_0327.md#in-english) | Safety in the Face of Adversity: Achieving Zero Constraint Violation in Online Learning with Slowly Changing Constraints | AISTATS 2025 | Theorem 2 | high | high |
| [PH2_0337](cases/PH2_0337.md#in-english) | When Can Federated Learning Match Centralized Learning? A PAC-Bayesian Generalization Gap Analysis | AISTATS 2026 | Theorem 5 | medium | high |
| [PH2_0392](cases/PH2_0392.md#in-english) | Tight Lower Bounds and Improved Convergence in Performative Prediction | NeurIPS 2025 | Theorem 4 | high | high |
| [PH2_0407](cases/PH2_0407.md#in-english) | Beyond Pooling: Matching for Robust Generalization Under Data Heterogeneity | AISTATS 2026 | Theorem 1(c) | high | high |
| [PH2_0414](cases/PH2_0414.md#in-english) | A Bayesian Approach to Contextual Dynamic Pricing using the Proportional Hazards Model with Discrete Price Data | NeurIPS 2025 | Theorem 3.2 | high | high |
| [PH2_0441](cases/PH2_0441.md#in-english) | Strategyproof Reinforcement Learning from Human Feedback | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_0443](cases/PH2_0443.md#in-english) | Tight Bounds for Noisy Computation of High-Influence Functions, Connectivity, and Threshold | COLT 2025 | Theorem 3 | high | high |
| [PH2_0527](cases/PH2_0527.md#in-english) | Impact of Positional Encoding: Clean and Adversarial Rademacher Complexity for Transformers under In-Context Regression | AISTATS 2026 | Theorem 4.1 | high | high |
| [PH2_0687](cases/PH2_0687.md#in-english) | Independent Learning in Performative Markov Potential Games | AISTATS 2025 | Theorem 4 | high | high |
| [PH2_0691](cases/PH2_0691.md#in-english) | Structured Temporal Inference in State-Space Models | AISTATS 2026 | Theorem 1 | high | medium |
| [PH2_0701](cases/PH2_0701.md#in-english) | Multi-agent Multi-armed Bandit Regret Complexity and Optimality | AISTATS 2025 | Theorem 9 | high | high |
| [PH2_0756](cases/PH2_0756.md#in-english) | Can Diffusion Models Disentangle? A Theoretical Perspective | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_0801](cases/PH2_0801.md#in-english) | Prophet and Secretary at the Same Time | EC 2026 | Theorem 3.2 | high | high |
| [PH2_0833](cases/PH2_0833.md#in-english) | Dual Alignment Framework for Few-shot Learning with Inter-Set and Intra-Set Shifts | NeurIPS 2025 | Theorem 1 | medium | medium |
| [PH2_0869](cases/PH2_0869.md#in-english) | Q-Learning with Shift-Aware Upper Confidence Bound in Non-Stationary Reinforcement Learning | AISTATS 2026 | Theorem 4.1 | high | high |
| [PH2_0898](cases/PH2_0898.md#in-english) | Non-stationary Bandit Convex Optimization: A Comprehensive Study | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_0994](cases/PH2_0994.md#in-english) | Sharper Convergence Rates for Nonconvex Optimisation via Reduction Mappings | NeurIPS 2025 | Theorem 3 | medium | high |
| [PH2_1057](cases/PH2_1057.md#in-english) | ScoreFusion: Fusing Score-based Generative Models via Kullback–Leibler Barycenters | AISTATS 2025 | Theorem 2 | high | high |
| [PH2_1086](cases/PH2_1086.md#in-english) | Fast Non-Log-Concave Sampling under Nonconvex Equality and Inequality Constraints with Landing | NeurIPS 2025 | Lemma F.1 | high | medium |
| [PH2_1143](cases/PH2_1143.md#in-english) | Understanding Behavior Cloning with Action Quantization | ICML 2026 | Theorem 7 | high | high |
| [PH2_1156](cases/PH2_1156.md#in-english) | Advancing Machine-Generated Text Detection from an Easy to Hard Supervision Perspective | NeurIPS 2025 | Theorem 3.4 | high | high |
| [PH2_1165](cases/PH2_1165.md#in-english) | Corruption-robust Offline Multi-agent Reinforcement Learning from Human Feedback | AISTATS 2026 | Theorem 5.1 | high | high |
| [PH2_1202](cases/PH2_1202.md#in-english) | What Information Matters? Graph Out-of-Distribution Detection via Tri-Component Information Decomposition | ICML 2026 | Theorem 5.2 | high | high |
| [PH2_1213](cases/PH2_1213.md#in-english) | Expert Advice with Costly Observations | UAI 2026 | Theorem 4 | high | high |
| [PH2_1220](cases/PH2_1220.md#in-english) | Conformal Prediction in The Loop: A Feedback-Based Uncertainty Model for Trajectory Optimization | NeurIPS 2025 | Theorem 5.4 | high | high |
| [PH2_1242](cases/PH2_1242.md#in-english) | Partial Identification under High-Dimensional Potential Outcomes and Confounders via Optimal Transport | ICML 2026 | Theorem 3.6 | high | high |
| [PH2_1247](cases/PH2_1247.md#in-english) | The Role of Contextual Information in Best Arm Identification | JMLR 2026 | Theorem 15 | high | high |
| [PH2_1265](cases/PH2_1265.md#in-english) | Model Agreement via Anchoring | COLT 2026 | Theorem 10 | high | high |
| [PH2_1286](cases/PH2_1286.md#in-english) | CARE: Adaptive Calibration for Reliable Recommendations | ICML 2026 | Theorem 1 | high | high |
| [PH2_1308](cases/PH2_1308.md#in-english) | Mean-Field Sampling for Cooperative Multi-Agent Reinforcement Learning | NeurIPS 2025 | Theorem 4.2 | high | high |
| [PH2_1331](cases/PH2_1331.md#in-english) | Sparse Linear Bandits with Blocking Constraints | AISTATS 2026 | Theorem 1 | high | high |
| [PH2_1391](cases/PH2_1391.md#in-english) | Multi-modal contrastive learning adapts to intrinsic dimensions of shared latent variables | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_1398](cases/PH2_1398.md#in-english) | The Riemannian Geometry Associated to Gradient Flows of Linear Convolutional Networks | AISTATS 2026 | Theorem 13 | high | high |
| [PH2_1405](cases/PH2_1405.md#in-english) | A Novel Convex Gaussian Min Max Theorem for Repeated Features | AISTATS 2025 | Theorem 1 | high | high |
| [PH2_1479](cases/PH2_1479.md#in-english) | Regularized Operator Extrapolation Method For Stochastic Hierarchical Variational Inequality Problems | AISTATS 2026 | Lemma 5 | high | high |
| [PH2_1489](cases/PH2_1489.md#in-english) | Gradient Descent with Provably Tuned Learning-rate Schedules | AISTATS 2026 | Theorem 3.2 | high | high |
| [PH2_1561](cases/PH2_1561.md#in-english) | Co-Regularization Enhances Knowledge Transfer in High Dimensions | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_1601](cases/PH2_1601.md#in-english) | Marginal Mechanisms for Balanced Exchange | EC 2026 | Theorem 4 | high | high |
| [PH2_1631](cases/PH2_1631.md#in-english) | Towards Understanding Transformers in Learning Random Walks | NeurIPS 2025 | Theorem 3.1 | high | high |
| [PH2_1671](cases/PH2_1671.md#in-english) | Selling Multiple Complements with Packaging Costs | EC 2025 | Proposition 4 | high | high |
| [PH2_1676](cases/PH2_1676.md#in-english) | On Relation-Aware Slicing in Cross-Domain Alignment | AISTATS 2026 | Theorem 4.7 | high | high |
| [PH2_1736](cases/PH2_1736.md#in-english) | Spectral Learning for Infinite-Horizon Average-Reward POMDPs | NeurIPS 2025 | Theorem 5.3 | high | high |
| [PH2_1764](cases/PH2_1764.md#in-english) | Lower Bounds for k-Set Agreement in Fault-Prone Networks | DISC 2025 | Theorem 4.10 | high | high |
| [PH2_1837](cases/PH2_1837.md#in-english) | Linear Mixture Distributionally Robust Markov Decision Processes | NeurIPS 2025 | Theorem 5.12 | high | high |
| [PH2_1847](cases/PH2_1847.md#in-english) | Improved Expressivity of Hypergraph Neural Networks through High-Dimensional Generalized Weisfeiler-Leman Algorithms | ICML 2025 | Theorem 5.4 | high | high |
| [PH2_1854](cases/PH2_1854.md#in-english) | Loss Gradient Gaussian Width based Generalization and Optimization Guarantees | AISTATS 2025 | Theorem 2 | high | high |
| [PH2_1862](cases/PH2_1862.md#in-english) | On the Asymptotic Mean Square Error Optimality of Diffusion Models | AISTATS 2025 | Theorem 4.2 | high | high |
| [PH2_1869](cases/PH2_1869.md#in-english) | Self-Resolving Prediction Markets for Unverifiable Outcomes | EC 2025 | Theorem 4 | high | high |
| [PH2_1871](cases/PH2_1871.md#in-english) | Graph Persistence goes Spectral | NeurIPS 2025 | Theorem 4.4 | high | high |
| [PH2_1880](cases/PH2_1880.md#in-english) | Generalization Bound of Gradient Flow through Training Trajectory and Data-dependent Kernel | NeurIPS 2025 | Lemma 5.1 | high | high |
| [PH2_1909](cases/PH2_1909.md#in-english) | Conditional Generative Learning from Invariant Representations in Multi-Source: Robustness and Efficiency | AISTATS 2025 | Theorem 4.2 | high | high |
| [PH2_1912](cases/PH2_1912.md#in-english) | Certifying Stability of Reinforcement Learning Policies using Generalized Lyapunov Functions | NeurIPS 2025 | Theorem 4.4 | high | medium |
| [PH2_1929](cases/PH2_1929.md#in-english) | FedFree: Breaking Knowledge-sharing Barriers through Layer-wise Alignment in Heterogeneous Federated Learning | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_1954](cases/PH2_1954.md#in-english) | Incentivizing Truthful Submissions in a Data Marketplace for Mean Estimation | AISTATS 2026 | Theorem 3.2 | high | high |
| [PH2_1971](cases/PH2_1971.md#in-english) | Optimal downsampling for Imbalanced Classification with Generalized Linear Models | AISTATS 2025 | Theorem 1 | high | high |
| [PH2_2017](cases/PH2_2017.md#in-english) | Beyond the Seen: Bounded Distribution Estimation for Open-Vocabulary Learning | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_2018](cases/PH2_2018.md#in-english) | Efficient and Accurate Tensor Compression via Recursive Sketching | AISTATS 2026 | Theorem 4 | high | high |
| [PH2_2025](cases/PH2_2025.md#in-english) | Optimistic Reinforcement Learning with Quantile Objectives | AISTATS 2026 | Theorem 1 | high | high |
| [PH2_2027](cases/PH2_2027.md#in-english) | Causal Discovery over Clusters of Variables in Markovian Systems | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_2071](cases/PH2_2071.md#in-english) | CORE-MTL: Rethinking Gradient Balancing via Causal Orthogonal Representations | ICML 2026 | Theorem 2.3 | high | high |
| [PH2_2086](cases/PH2_2086.md#in-english) | AltLoRA: Towards Better Gradient Approximation in Low-Rank Adaptation with Alternating Projections | NeurIPS 2025 | Theorem 7 | high | high |
| [PH2_2147](cases/PH2_2147.md#in-english) | The Complexity of Learning Sparse Superposed Features with Feedback | ICML 2025 | Theorem 4 | high | high |
| [PH2_2247](cases/PH2_2247.md#in-english) | Improved Sample Complexity for Private Nonsmooth Nonconvex Optimization | ICML 2025 | Proposition 5.1 | high | high |
| [PH2_2248](cases/PH2_2248.md#in-english) | Recovery of Planted Subgraphs | COLT 2026 | Theorem 7 | high | high |
| [PH2_2301](cases/PH2_2301.md#in-english) | Learning General Causal Structures with Hidden Dynamic Process for Climate Analysis | ICML 2026 | Theorem 3.6 | medium | high |
| [PH2_2309](cases/PH2_2309.md#in-english) | Convexified Message-Passing Graph Neural Networks | AISTATS 2026 | Theorem 4.7 | high | high |
| [PH2_2310](cases/PH2_2310.md#in-english) | Composite Flow Matching for Reinforcement Learning with Shifted-Dynamics Data | NeurIPS 2025 | Theorem 3.5 | medium | high |
| [PH2_2374](cases/PH2_2374.md#in-english) | An Asymptotically Optimal Coordinate Descent Algorithm for Learning Bayesian Networks from Gaussian Models | JMLR 2025 | Theorem 7 | high | high |
| [PH2_2392](cases/PH2_2392.md#in-english) | Feasible Fusion: Constrained Joint Estimation under Structural Non-Overlap | ICML 2026 | Theorem 3.6 | high | high |
| [PH2_2398](cases/PH2_2398.md#in-english) | Layer-wise Update Aggregation with Recycling for Communication-Efficient Federated Learning | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_2403](cases/PH2_2403.md#in-english) | SliceFine: The Universal Winning-Slice Hypothesis for Pretrained Networks | ICML 2026 | Theorem 2.4 Part 1 | high | high |
| [PH2_2455](cases/PH2_2455.md#in-english) | Policy Gradient with Tree Expansion | ICML 2025 | Theorem 4.7 | high | high |
| [PH2_2457](cases/PH2_2457.md#in-english) | Tractable Agreement Protocols | STOC 2025 | Theorem E.3 | high | high |
| [PH2_2515](cases/PH2_2515.md#in-english) | Asynchronous Decentralized Optimization with Constraints: Achievable Speeds of Convergence for Directed Graphs | AISTATS 2025 | Theorem 1 | high | high |
| [PH2_2526](cases/PH2_2526.md#in-english) | Pruning for GNNs: Lower Complexity with Comparable Expressiveness | ICML 2025 | Theorem 4.5 | high | high |
| [PH2_2530](cases/PH2_2530.md#in-english) | Alternating Regret for Online Convex Optimization | JMLR 2026 | Theorem 10 | high | high |
| [PH2_2550](cases/PH2_2550.md#in-english) | Convergence Rates of Constrained Expected Improvement | NeurIPS 2025 | Theorem 3.3 | medium | high |
| [PH2_2554](cases/PH2_2554.md#in-english) | Divide and Orthogonalize: Efficient Continual Learning with Local Model Space Projection | UAI 2025 | Theorem 3.4(1) | high | high |
| [PH2_2596](cases/PH2_2596.md#in-english) | FIELDING: Clustered Federated Learning with Data Drift | AISTATS 2026 | Theorem 1 | high | medium |
| [PH2_2607](cases/PH2_2607.md#in-english) | Pruning Spurious Subgraphs for Graph Out-of-Distribution Generalization | NeurIPS 2025 | Theorem 5.1 | high | high |
| [PH2_2615](cases/PH2_2615.md#in-english) | Deformed Decomposition for Non-negative Tensors | AISTATS 2026 | Theorem 2 | high | medium |
| [PH2_2636](cases/PH2_2636.md#in-english) | TSP: A Two-Sided Smoothed Primal-Dual Method for Nonconvex Bilevel Optimization | ICML 2025 | Theorem 1 | high | high |
| [PH2_2641](cases/PH2_2641.md#in-english) | BILBO: BILevel Bayesian Optimization | ICML 2025 | Theorem 4.9 | high | high |
| [PH2_2736](cases/PH2_2736.md#in-english) | DS-Compatible Log-Linear Reliability with KL-Prox EM: Monotone Ascent, Identifiability, and Generalization | ALT 2026 | Theorem 3 | high | high |
| [PH2_2805](cases/PH2_2805.md#in-english) | Streaming Covariate Balancing via Discrepancy-Based Feature Coresets | ICML 2026 | Theorem 4.3 | high | high |
| [PH2_2840](cases/PH2_2840.md#in-english) | Power Mean Estimation in Stochastic Continuous Monte-Carlo Tree Search | ICML 2025 | Theorem 3(i) | medium | high |
| [PH2_2845](cases/PH2_2845.md#in-english) | Hierarchical Bias-Driven Stratification for Interpretable Causal Effect Estimation | AISTATS 2025 | Lemma 1 | high | high |
| [PH2_2975](cases/PH2_2975.md#in-english) | DistMatch: Adaptive Binning via Distribution Matching for Robust Sequential Conformal Prediction | ICML 2026 | Theorem 5.6 | high | medium |
| [PH2_2996](cases/PH2_2996.md#in-english) | Dynamic DBSCAN with Euler Tour Sequences | AISTATS 2025 | Theorem 2 | high | high |
| [PH2_3000](cases/PH2_3000.md#in-english) | Resourceful Traces for Commuting Processes | CSL 2026 | Theorem 41 | high | high |
| [PH2_3089](cases/PH2_3089.md#in-english) | Geometric Imbalance in Semi-Supervised Node Classification | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_3136](cases/PH2_3136.md#in-english) | The Fisher Dimension: Instance-Dependent Complexity for Causal Discovery | ICML 2026 | Theorem 3.4 | high | high |
| [PH2_3209](cases/PH2_3209.md#in-english) | Solving Partial Differential Equations via Radon Neural Operator | NeurIPS 2025 | Appendix C.1.1 (Equation (8) in Section 3.3) | high | medium |
| [PH2_3254](cases/PH2_3254.md#in-english) | Fréchet Geodesic Boosting | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_3255](cases/PH2_3255.md#in-english) | How Likely Are Two Voting Rules Different? | UAI 2025 | Theorem 6 | high | high |
| [PH2_3268](cases/PH2_3268.md#in-english) | Provable Bounds for the Learnability of Sample-Compressible Families from Noisy Samples | ICML 2026 | Proposition 3.2 | high | high |
| [PH2_3272](cases/PH2_3272.md#in-english) | Know What You Don't Know: Uncertainty Calibration of Process Reward Models | NeurIPS 2025 | Theorem 1 | high | medium |
| [PH2_3304](cases/PH2_3304.md#in-english) | Uni-Instruct: One-step Diffusion Model through Unified Diffusion Divergence Instruction | NeurIPS 2025 | Theorem 3.2 | high | high |
| [PH2_3360](cases/PH2_3360.md#in-english) | Learning Right Monotone Permutation Matrices for Neural Subsequence Search | AISTATS 2026 | Lemma 3 | high | high |
| [PH2_3362](cases/PH2_3362.md#in-english) | Prediction-Powered Causal Inferences | NeurIPS 2025 | Theorem 3.1 | high | high |
| [PH2_3386](cases/PH2_3386.md#in-english) | Revisiting Integer Programming Encodings of Acyclicity | CP 2026 | Theorem 13 | high | high |
| [PH2_3396](cases/PH2_3396.md#in-english) | Provable Accelerated Bayesian Optimization with Knowledge Transfer | AISTATS 2026 | Theorem 1 | high | high |
| [PH2_3443](cases/PH2_3443.md#in-english) | Causal Effect Identifiability in the Presence of Latent Confounders Without Auxiliary Variables | ICML 2026 | Theorem 2 | high | high |
| [PH2_3448](cases/PH2_3448.md#in-english) | Stability beyond Bounded Differences: Sharp Generalization Bounds under Finite $`L_p`$ Moments | ICML 2026 | Theorem 3.14 | high | high |
| [PH2_3460](cases/PH2_3460.md#in-english) | Beyond Discretization: Learning the Optimal Solution Path | AISTATS 2025 | Theorem 4.5 | high | high |
| [PH2_3495](cases/PH2_3495.md#in-english) | Pointwise Confidence Estimation in the Non-linear $`\ell^2`$-regularized Least Squares | JMLR 2026 | Theorem 2 | high | high |
| [PH2_3588](cases/PH2_3588.md#in-english) | Transfer Conformal Predictive Inference for Regression | JMLR 2026 | Theorem 11 | high | high |
| [PH2_3607](cases/PH2_3607.md#in-english) | Finding Stationary Points by Comparisons | ICML 2026 | Theorem 4.1 | high | high |
| [PH2_3622](cases/PH2_3622.md#in-english) | Curse of High Dimensionality Issue in Transformer for Long Context Modeling | ICML 2025 | Theorem 1 | high | high |
| [PH2_3741](cases/PH2_3741.md#in-english) | A General Framework for Dynamic Consistent Submodular Maximization | ICML 2026 | Theorem 5.1 | high | high |
| [PH2_3756](cases/PH2_3756.md#in-english) | Geometric Coherence Learning for Structuring Value Functions in Plain MDPs | ICML 2026 | Theorem 3.6 | high | high |
| [PH2_3773](cases/PH2_3773.md#in-english) | Conditional diffusions for amortized neural posterior estimation | AISTATS 2025 | Proposition 2 | high | high |
| [PH2_3824](cases/PH2_3824.md#in-english) | A Modularized Framework for Piecewise-Stationary Restless Bandits | AISTATS 2026 | Theorem 4.1 | high | high |
| [PH2_3862](cases/PH2_3862.md#in-english) | Resilient Coresets and Clustering | ICML 2026 | Theorem 3.1 | high | high |
| [PH2_3917](cases/PH2_3917.md#in-english) | Linear Bandits with Partially Observable Features | ICML 2025 | Theorem 3 | high | high |
| [PH2_3955](cases/PH2_3955.md#in-english) | Learning Equivariant Functions via Quadratic Forms | AISTATS 2026 | Theorem 4.3 | high | high |
| [PH2_4036](cases/PH2_4036.md#in-english) | Harnessing Feature Resonance under Arbitrary Target Alignment for Out-of-Distribution Node Detection | NeurIPS 2025 | Theorem 3 | high | high |
| [PH2_4081](cases/PH2_4081.md#in-english) | MGUP: A Momentum-Gradient Alignment Update Policy for Stochastic Optimization | NeurIPS 2025 | Theorem 4.2 | high | high |
| [PH2_4082](cases/PH2_4082.md#in-english) | Cooperative Bargaining Games Without Utilities: Mediated Solutions from Direction Oracles | NeurIPS 2025 | Theorem 1(4) | high | high |
| [PH2_4101](cases/PH2_4101.md#in-english) | HyPOLE: Hyperproperty-Guided Multi-Agent Reinforcement Learning under Partial Observation | ICML 2026 | Theorem 5.3 | high | high |
| [PH2_4119](cases/PH2_4119.md#in-english) | Certificate-Guided Pruning for Stochastic Lipschitz Optimization | ICML 2026 | Theorem 4.10 | high | high |
| [PH2_4217](cases/PH2_4217.md#in-english) | Mastering Multiple-Expert Routing: Realizable $`H`$-Consistency and Strong Guarantees for Learning to Defer | ICML 2025 | Theorem 3.2 | high | medium |
| [PH2_4304](cases/PH2_4304.md#in-english) | Sketched Gaussian Mechanism for Private Federated Learning | NeurIPS 2025 | Theorem 3.1 | high | high |
| [PH2_4327](cases/PH2_4327.md#in-english) | Contrastive Learning with Data Misalignment: Feature Purity, Training Dynamics and Theoretical Generalization Guarantees | NeurIPS 2025 | Theorem 4.3 | high | medium |
| [PH2_4336](cases/PH2_4336.md#in-english) | How to build a consistency model: Learning flow maps via self-distillation | NeurIPS 2025 | Proposition 2.4 | high | high |
| [PH2_4414](cases/PH2_4414.md#in-english) | Box Thirding: Anytime Best Arm Identification under Insufficient Sampling | ICML 2026 | Theorem 4.3(b) | medium | high |
| [PH2_4427](cases/PH2_4427.md#in-english) | Spend Wisely: Maximizing Post-Training Gains in Iterative Synthetic Data Bootstrapping | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_4434](cases/PH2_4434.md#in-english) | Multi-Objective Causal Bayesian Optimization | ICML 2025 | Proposition 4.4 | high | high |
| [PH2_4439](cases/PH2_4439.md#in-english) | Towards Principled Unsupervised Multi-Agent Reinforcement Learning | NeurIPS 2025 | Theorem 4.2 | high | high |
| [PH2_4446](cases/PH2_4446.md#in-english) | Injecting Measurement Information Yields a Fast and Noise-Robust Diffusion-Based Inverse Problem Solver | AISTATS 2026 | Theorem 3.1 | high | medium |
| [PH2_4477](cases/PH2_4477.md#in-english) | Bilinear Bandits with Partially Observable Features | ICML 2026 | Theorem 6.1 | high | high |
| [PH2_4489](cases/PH2_4489.md#in-english) | The Information Geometry of Local Generalization Dynamics | AISTATS 2026 | Theorem 3.2 | high | high |
| [PH2_4491](cases/PH2_4491.md#in-english) | Understanding Contrastive Learning via Gaussian Mixture Models | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_4532](cases/PH2_4532.md#in-english) | Calibrated Regression Against An Adversary Without Regret | UAI 2025 | Theorem 1 | high | high |
| [PH2_4538](cases/PH2_4538.md#in-english) | FlatLand: Personalized Graph Federated Learning via Tailored Lorentz Space | ICML 2026 | Theorem 4.1 | high | high |
| [PH2_4545](cases/PH2_4545.md#in-english) | Learning to Generalize: An Information Perspective on Neural Processes | NeurIPS 2025 | Theorem 4.3 | high | high |
| [PH2_4557](cases/PH2_4557.md#in-english) | Formal Concept Lattices are Good Semantic Scaffolds for Concept-Based Learning | ICML 2026 | Theorem 4.2 | medium | medium |
| [PH2_4572](cases/PH2_4572.md#in-english) | Score-Based Diffusion Priors for Adaptive Conformal Inference under Distribution Shift | UAI 2026 | Theorem 2 | high | high |
| [PH2_4614](cases/PH2_4614.md#in-english) | Improving Generalization in Federated Learning with Highly Heterogeneous Data via Momentum-Based Stochastic Controlled Weight Averaging | ICML 2025 | Theorem 5.2 | high | high |
| [PH2_4623](cases/PH2_4623.md#in-english) | Constraint-based Causal Discovery from a Collection of Conditioning Sets | UAI 2025 | Theorem 3.6 | high | high |
| [PH2_4624](cases/PH2_4624.md#in-english) | Exploring and Exploiting Model Uncertainty in Bayesian Optimization | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_4679](cases/PH2_4679.md#in-english) | Reproducing Kernel Banach Space Models for Neural Networks with Application to Rademacher Complexity Analysis | NeurIPS 2025 | Theorem 4 | high | high |
| [PH2_4708](cases/PH2_4708.md#in-english) | On the Optimal Construction of Unbiased Gradient Estimators for Zeroth-Order Optimization | NeurIPS 2025 | Theorem 3.1(b) | high | high |
| [PH2_4752](cases/PH2_4752.md#in-english) | Bounding the Inefficiency of Risk-Averse Selfish Routing with Nonadditive CVaR | IJCAI 2026 | Theorem 6 | high | high |
| [PH2_4819](cases/PH2_4819.md#in-english) | LoRA-DA: Data-Aware Initialization for Low-Rank Adaptation via Asymptotic Analysis | ICML 2026 | Theorem 4.1 | high | high |
| [PH2_4823](cases/PH2_4823.md#in-english) | Mirror Descent Actor Critic via Bounded Advantage Learning | ICML 2026 | Proposition 1 | high | high |
| [PH2_4852](cases/PH2_4852.md#in-english) | On the Identifiability of Causal Abstractions | AISTATS 2025 | Theorem 3.1 | high | high |
| [PH2_4887](cases/PH2_4887.md#in-english) | Alternating Gradient Flows: A Theory of Feature Learning in Two-layer Neural Networks | NeurIPS 2025 | Theorem 5.1 | high | high |
| [PH2_4946](cases/PH2_4946.md#in-english) | Mixtures Closest To A Given Measure: A Semidefinite Programming Approach | ICML 2026 | Theorem 3.1 and Theorem 3.2 | high | high |
| [PH2_5010](cases/PH2_5010.md#in-english) | Discovering Latent Causal Graphs from Spatiotemporal Data | ICML 2025 | Theorem 2 | high | high |
| [PH2_5046](cases/PH2_5046.md#in-english) | MaskTwins: Dual-form Complementary Masking for Domain-Adaptive Image Segmentation | ICML 2025 | Theorem 1 | high | high |
| [PH2_5096](cases/PH2_5096.md#in-english) | Solving Continuous Mean Field Games: Deep Reinforcement Learning for Non-Stationary Dynamics | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_5107](cases/PH2_5107.md#in-english) | Geometric Collaborative Filtering with Convergence | AISTATS 2025 | Theorem 3.5 | high | high |
| [PH2_5151](cases/PH2_5151.md#in-english) | Information-Theoretic Causal Discovery in Topological Order | AISTATS 2025 | Theorem 4.2 | high | high |
| [PH2_5256](cases/PH2_5256.md#in-english) | Statistical and Computational Guarantees of Kernel Max-Sliced Wasserstein Distances | ICML 2025 | Theorem 4.5 | high | high |
| [PH2_5325](cases/PH2_5325.md#in-english) | TopER: Topological Embeddings in Graph Representation Learning | NeurIPS 2025 | Theorem 3.4 | high | high |
| [PH2_5335](cases/PH2_5335.md#in-english) | Adaptive Fourier Decomposition-guided Neural Operator Design for Inverse PDE Problems | UAI 2026 | Theorem 4.1 | high | high |
| [PH2_5339](cases/PH2_5339.md#in-english) | FedSMU: Communication-Efficient and Generalization-Enhanced Federated Learning through Symbolic Model Updates | ICML 2025 | Theorem 4.4 | high | high |
| [PH2_5363](cases/PH2_5363.md#in-english) | Robust and Consistent Ski Rental with Distributional Advice | ICML 2026 | Appendix D.6, step 4 (Algorithm 2) | high | high |
| [PH2_5371](cases/PH2_5371.md#in-english) | Multi-Armed Bandits with Interference: Bridging Causal Inference and Adversarial Bandits | ICML 2025 | Theorem 3.3 | high | high |
| [PH2_5381](cases/PH2_5381.md#in-english) | Generalization Analysis for Controllable Learning | ICML 2025 | Theorems 4.7 and 4.9 | high | high |
| [PH2_5406](cases/PH2_5406.md#in-english) | Generalized Resubstitution for Regression Error Estimation | JMLR 2026 | Theorem 4 | high | high |
| [PH2_5426](cases/PH2_5426.md#in-english) | Efficient Adaptive Federated Optimization | NeurIPS 2025 | Corollary 4.2(A) | high | high |
| [PH2_5432](cases/PH2_5432.md#in-english) | A Progressive Evidence Localization Framework Based on Wasserstein Gradient Flows for Document Visual Question Answering | ICML 2026 | Proposition 3.5 | high | high |
| [PH2_5435](cases/PH2_5435.md#in-english) | Online Fair Allocations with Binary Valuations and Beyond | AAAI 2026 | Theorem 6 | high | high |
| [PH2_5456](cases/PH2_5456.md#in-english) | A Cautionary Tale on Integrating Studies with Disparate Outcome Measures for Causal Inference | NeurIPS 2025 | Corollary 2 | high | high |
| [PH2_5476](cases/PH2_5476.md#in-english) | One Arrow, Two Hawks: Sharpness-aware Minimization for Federated Learning via Global Model Trajectory | ICML 2025 | Theorem 3.5 | high | high |
| [PH2_5508](cases/PH2_5508.md#in-english) | Constructible Words Characterize Rational Languages of Words Indexed by Scattered Linear Orderings | MFCS 2026 | Theorem 20 | high | high |
| [PH2_5521](cases/PH2_5521.md#in-english) | Discovering Physics Laws of Dynamical Systems via Invariant Function Learning | ICML 2025 | Theorem 3.1 | high | high |
| [PH2_5615](cases/PH2_5615.md#in-english) | Rhomboid Tiling for Geometric Graph Deep Learning | ICML 2025 | Theorem 3.2 Case 2 | high | medium |
| [PH2_5636](cases/PH2_5636.md#in-english) | Valid Bootstraps for Network Embeddings with Applications to Network Visualisation | UAI 2025 | Theorem 1 | high | high |
| [PH2_5656](cases/PH2_5656.md#in-english) | Differentiable Cyclic Causal Discovery Under Unmeasured Confounders | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_5666](cases/PH2_5666.md#in-english) | Axiomatic Explainer Globalness via Optimal Transport | AISTATS 2025 | Theorem 1 | high | high |
| [PH2_5713](cases/PH2_5713.md#in-english) | FedScar: Correcting Geometric Bias for Flatness-Consistent Federated Learning | ICML 2026 | Theorem 5.5 | high | high |
| [PH2_5785](cases/PH2_5785.md#in-english) | Bridging Theory and Practice in Link Representation with Graph Neural Networks | NeurIPS 2025 | Theorem 3.2(2) | high | high |
| [PH2_5801](cases/PH2_5801.md#in-english) | ProSAR: Prototype-Guided Semantic Augmentation and Refinement for Time Series Contrastive Learning | ICML 2026 | Theorem 3.3 | high | high |
| [PH2_5810](cases/PH2_5810.md#in-english) | Attention-Only Transformers via Unrolled Subspace Denoising | ICML 2025 | Theorem 3.1 | high | high |
| [PH2_5820](cases/PH2_5820.md#in-english) | RankMatch: A Novel Approach to Semi-Supervised Label Distribution Learning Leveraging Rank Correlation between Labels | NeurIPS 2025 | Theorem 5.1 | high | high |
| [PH2_5846](cases/PH2_5846.md#in-english) | Sparse Bayesian Deep Functional Learning with Structured Region Selection | ICML 2026 | Theorem 5.9 | medium | high |
| [PH2_5895](cases/PH2_5895.md#in-english) | Periodical Moving Average Accelerates Gradient Accumulation for Post-Training | UAI 2025 | Theorem 1 | high | high |
| [PH2_5941](cases/PH2_5941.md#in-english) | Tight and Fast Bounds for Multi-Label Learning | ICML 2025 | Theorem 4.4 | high | high |
| [PH2_5965](cases/PH2_5965.md#in-english) | Provable Policy Gradient for Robust Average-Reward MDPs Beyond Rectangularity | ICML 2025 | Theorem 3.4 | high | high |
| [PH2_5992](cases/PH2_5992.md#in-english) | RADE: Random Add-Drop Edge as a Regularizer | ICML 2026 | Propositions 4.1 and 4.2 | high | medium |
| [PH2_6005](cases/PH2_6005.md#in-english) | Divide and Learn: Multi-Objective Combinatorial Optimization at Scale | ICML 2026 | Theorem E.16(a)–(b) | high | high |
| [PH2_6006](cases/PH2_6006.md#in-english) | Towards Graph Foundation Models: Learning Generalities Across Graphs via Task-Trees | ICML 2025 | Theorem 3.3 | high | high |
| [PH2_6007](cases/PH2_6007.md#in-english) | Long term sequential decision making under risk | UAI 2026 | Proposition 1 | high | high |
| [PH2_6012](cases/PH2_6012.md#in-english) | $`O(\sqrt{T})`$ Static Regret and Instance Dependent Constraint Violation for Constrained Online Convex Optimization | NeurIPS 2025 | Theorem 12 | high | high |
| [PH2_6016](cases/PH2_6016.md#in-english) | Aligning by Misaligning: Boundary-aware Curriculum Learning for Multimodal Alignment | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_6116](cases/PH2_6116.md#in-english) | Multi-View Oriented GPLVM: Expressiveness and Efficiency | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_6133](cases/PH2_6133.md#in-english) | Guarantees of a Preconditioned Subgradient Algorithm for Overparameterized Asymmetric Low-rank Matrix Recovery | ICML 2025 | Theorem 5.4 | high | high |
| [PH2_6186](cases/PH2_6186.md#in-english) | Incoherence in Goal-Conditioned Autoregressive Models | AISTATS 2026 | Proposition 5.4 | high | high |
| [PH2_6235](cases/PH2_6235.md#in-english) | On the Power of Source Screening for Learning Shared Feature Extractors | ICML 2026 | Theorem 3 | high | high |
| [PH2_6236](cases/PH2_6236.md#in-english) | A Closer Look at Generalized BH Algorithm for Out-of-Distribution Detection | ICML 2025 | Theorem 4.1 | high | medium |
| [PH2_6398](cases/PH2_6398.md#in-english) | Tackling Biased Evaluators in Dueling Bandits | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_6564](cases/PH2_6564.md#in-english) | Dynamics Are Learned, Not Told: Semi-Supervised Discovery of Latent Dynamics Geometries For Zero-Shot Policy Adaptation | ICML 2026 | Theorem 2 | high | high |
| [PH2_6568](cases/PH2_6568.md#in-english) | Be a Goldfish: Forgetting Bad Conditioning in Sparse Linear Regression via Variational Autoencoders | ICML 2025 | Theorem 4.2 | high | high |
| [PH2_6573](cases/PH2_6573.md#in-english) | Bridging Symmetry and Robustness: On the Role of Equivariance in Enhancing Adversarial Robustness | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_6609](cases/PH2_6609.md#in-english) | Probabilistic Explanations for Regression Models | UAI 2025 | Theorem 2 | high | high |
| [PH2_6680](cases/PH2_6680.md#in-english) | AuroRA: Breaking Low-Rank Bottleneck of LoRA with Nonlinear Mapping | NeurIPS 2025 | Proposition 2.1 | high | high |
| [PH2_6709](cases/PH2_6709.md#in-english) | Plug-and-play Feature Causality Decomposition for Multimodal Representation Learning | NeurIPS 2025 | Theorem 4.1 | medium | high |
| [PH2_6781](cases/PH2_6781.md#in-english) | Towards Pareto-Optimal Tool-Integrated Agents with Pareto Ranking Policy Optimization | ICML 2026 | Lemma 3.4 | high | high |
| [PH2_6787](cases/PH2_6787.md#in-english) | Constrained Flow Optimization via Sequential Fine-Tuning for Molecular Design | ICML 2026 | Theorem 5.4 | high | high |
| [PH2_6792](cases/PH2_6792.md#in-english) | Value Aggregation with Uncertainty in Online Decentralized MARL | ICML 2026 | Theorem 5.4 | high | high |
| [PH2_6833](cases/PH2_6833.md#in-english) | Likelihood over Estimation: Robust Quadratic Discriminant Analysis for Heavy-Tailed Distributions with Theory and Evidence | ICML 2026 | Theorem B.1 | high | high |
| [PH2_6842](cases/PH2_6842.md#in-english) | Online Matroid Embeddings | ICALP 2026 | Theorem 18 | high | high |
| [PH2_6855](cases/PH2_6855.md#in-english) | Beyond the Common Ranking Property: Stable and Efficient Outcomes in Hedonic Games with Top-Coalition Properties | IJCAI 2026 | Theorem 2 | high | high |
| [PH2_6881](cases/PH2_6881.md#in-english) | Learning Input Encodings for Kernel-Optimal Implicit Neural Representations | ICML 2025 | Theorem 3.3 | high | high |
| [PH2_6918](cases/PH2_6918.md#in-english) | Policy Design for Two-sided Platforms with Participation Dynamics | ICML 2025 | Theorem 1 | high | medium |
| [PH2_6955](cases/PH2_6955.md#in-english) | Personalized Subgraph Federated Learning with Differentiable Auxiliary Projections | NeurIPS 2025 | Theorem 3.1 | medium | high |
| [PH2_6986](cases/PH2_6986.md#in-english) | Dimension-Free Parameterized Approximation Schemes for Hybrid Clustering | STACS 2025 | Theorem 3 | high | high |
| [PH2_7015](cases/PH2_7015.md#in-english) | Measurement-Consistent Langevin Corrector for Stabilizing Latent Diffusion Inverse Problem Solvers | ICML 2026 | Theorem 3.4 | high | high |
| [PH2_7064](cases/PH2_7064.md#in-english) | Generalization and Scaling Laws for Mixture-of-ExpertsTransformers | ICML 2026 | Lemma 3.7 | high | high |
| [PH2_7100](cases/PH2_7100.md#in-english) | Distributed Download from an External Data Source in Asynchronous Faulty Settings | OPODIS 2025 | Theorem 13 | high | high |
| [PH2_7131](cases/PH2_7131.md#in-english) | Train Less, Infer Faster: Efficient Model Finetuning and Compression via Structured Sparsity | AISTATS 2026 | Proposition 5.2(1) | high | high |
| [PH2_7144](cases/PH2_7144.md#in-english) | Efficient Enumeration of k-Plexes and k-Defective Cliques | IPEC 2025 | Theorem 23 | high | high |
| [PH2_7242](cases/PH2_7242.md#in-english) | Selective Blocking for Message-Passing Neural Networks on Heterophilic Graphs | UAI 2025 | Theorem 16 | medium | high |
| [PH2_7318](cases/PH2_7318.md#in-english) | Tensor Network-Constrained Kernel Machines as Gaussian Processes | AISTATS 2025 | Corollary 3.4 | high | high |
| [PH2_7369](cases/PH2_7369.md#in-english) | Boundary Embedding Shaping with Adaptive Contrastive Learning for Graph Structural Disentanglement | ICML 2026 | Theorem 3.1 | high | high |
| [PH2_7401](cases/PH2_7401.md#in-english) | Probabilistically-routed Bayesian Additive Spanning Trees for Learning on Constrained Domains | ICML 2026 | Theorem 4.11 | high | high |
| [PH2_7447](cases/PH2_7447.md#in-english) | HeroFilter: Adaptive Spectral Graph Filter for Varying Heterophilic Relations | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_7532](cases/PH2_7532.md#in-english) | On the Similarities of Embeddings in Contrastive Learning | ICML 2025 | Theorem 5.3 | high | high |
| [PH2_7592](cases/PH2_7592.md#in-english) | The Relativity of Causal Knowledge | UAI 2025 | Theorem 1 | high | high |
| [PH2_7617](cases/PH2_7617.md#in-english) | Predictive Performance of Deep Quantum Data Re-uploading Models | ICML 2025 | Theorem 3.2 | high | high |
| [PH2_7624](cases/PH2_7624.md#in-english) | Identifying Weight-Variant Latent Causal Models | JMLR 2026 | Theorem 1 | high | high |
| [PH2_7665](cases/PH2_7665.md#in-english) | Knothe-Rosenblatt Quantile Regression for Risk-sensitive Multi-objective Reinforcement Learning | ICML 2026 | Theorem 4.2 | high | high |
| [PH2_7924](cases/PH2_7924.md#in-english) | Fair Cooperation in Mixed-Motive Games via Conflict-Aware Gradient Adjustment | NeurIPS 2025 | Theorem 3.1 | high | high |
| [PH2_8002](cases/PH2_8002.md#in-english) | Unsupervised Feature Selection via Nonnegative Orthogonal Constrained Regularized Minimization | JMLR 2026 | Theorem 11 | high | high |
| [PH2_8008](cases/PH2_8008.md#in-english) | Concurrent Reinforcement Learning with Aggregated States via Randomized Least Squares Value Iteration | ICML 2025 | Theorem 2 | high | high |
| [PH2_8024](cases/PH2_8024.md#in-english) | Equivariant Manifold Neural ODEs and Differential Invariants | JMLR 2025 | Theorem 15 | high | high |
| [PH2_8029](cases/PH2_8029.md#in-english) | Revisiting Positive Samples in Graph Contrastive Learning: From the Perspective of Message Passing | ICML 2026 | Theorem 3.3 | high | high |
| [PH2_8068](cases/PH2_8068.md#in-english) | Limiting Over-Smoothing and Over-Squashing of Graph Message Passing by Deep Scattering Transforms | JMLR 2026 | Theorem 3 | high | high |
| [PH2_8112](cases/PH2_8112.md#in-english) | A Closer Look to Positive-Unlabeled Learning from Fine-grained Perspectives: An Empirical Study | NeurIPS 2025 | Theorem 3.2 | high | high |
| [PH2_8124](cases/PH2_8124.md#in-english) | Fair Clustering via Hierarchical Fair-Dirichlet Prior | AISTATS 2026 | Theorem 1 | high | high |
| [PH2_8149](cases/PH2_8149.md#in-english) | Solving Imperfect-Recall Games via Sum-of-Squares Optimization | ICML 2026 | Theorem 5.1(ii) | high | high |
| [PH2_8157](cases/PH2_8157.md#in-english) | Distributional Active Inference | ICML 2026 | Theorem 3.5 | high | medium |
| [PH2_8278](cases/PH2_8278.md#in-english) | Vulnerable Agent Identification in Large-Scale Multi-Agent Reinforcement Learning | ICML 2026 | Proposition 4.2 | high | high |
| [PH2_8293](cases/PH2_8293.md#in-english) | Information Geometry Loss for Time Series Forecasting | ICML 2026 | Theorem 4.1 | medium | medium |
| [PH2_8318](cases/PH2_8318.md#in-english) | Robust SDE Parameter Estimation Under Missing Time Information Setting | AAAI 2026 | Theorem 2 | medium | high |
| [PH2_8349](cases/PH2_8349.md#in-english) | Latent Variable Causal Discovery under Selection Bias | ICML 2025 | Theorem 1 | high | high |
| [PH2_8477](cases/PH2_8477.md#in-english) | NormFit: A Lightweight Solution for Few-Shot Federated Learning with Non-IID Data | NeurIPS 2025 | Theorem 1, Eq. (2) | high | high |
| [PH2_8615](cases/PH2_8615.md#in-english) | Beyond Monotonicity: Revisiting Factorization Principles in Multi-Agent Q-Learning | AAAI 2026 | Theorem 3 | high | high |
| [PH2_8649](cases/PH2_8649.md#in-english) | Practical and Scalable Hamiltonian Monte Carlo Without the Metropolis Test | ICML 2026 | Theorem 4.2 | high | high |
| [PH2_8694](cases/PH2_8694.md#in-english) | HiMoLE: Towards OOD-Robust LoRA via Hierarchical Mixture of Experts | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_8704](cases/PH2_8704.md#in-english) | Reliable Conformal Prediction for Ordinal Classification Using the Ranked Probability Score | UAI 2026 | Theorem 3.2 | high | high |
| [PH2_8780](cases/PH2_8780.md#in-english) | BSO: Binary Spiking Online Optimization Algorithm | ICML 2025 | Theorem 4.1 | high | high |
| [PH2_8793](cases/PH2_8793.md#in-english) | Computationally-efficient Graph Modeling with Refined Graph Random Features | ICML 2026 | Theorem 3.3 | high | high |
| [PH2_8883](cases/PH2_8883.md#in-english) | Real-World Reinforcement Learning of Active Perception Behaviors | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_8915](cases/PH2_8915.md#in-english) | STDE++: Polynomial-Time Amortization for Linear Differential Operators | JMLR 2026 | Theorem 4 | high | high |
| [PH2_8923](cases/PH2_8923.md#in-english) | Commute Graph Neural Networks | ICML 2025 | Theorem 4.3 | high | high |
| [PH2_9027](cases/PH2_9027.md#in-english) | Neural-HSS: Hierarchical Semi-Separable Neural PDE Solver | ICML 2026 | Theorem 2.3 | high | high |
| [PH2_9052](cases/PH2_9052.md#in-english) | Permutation-based Rank Test in the Presence of Discretization and Application in Causal Discovery with Mixed Data | ICML 2025 | Appendix C.2 | high | high |
| [PH2_9118](cases/PH2_9118.md#in-english) | Testing Sparse Functions over the Reals | ICALP 2026 | Theorem 7.1 | high | high |
| [PH2_9153](cases/PH2_9153.md#in-english) | A Differential Perspective on Distributional Reinforcement Learning | AAAI 2026 | Theorem 4.3 | high | high |
| [PH2_9255](cases/PH2_9255.md#in-english) | Model Uncertainty Quantification by Conformal Prediction in Continual Learning | ICML 2025 | Theorems 1–2 | high | high |
| [PH2_9439](cases/PH2_9439.md#in-english) | Safety-Efficacy Trade Off: Robustness against Data-Poisoning | ICML 2026 | Theorem 5.4 | high | high |
| [PH2_9535](cases/PH2_9535.md#in-english) | Transfer Q-Learning with Composite MDP Structures | ICML 2025 | Theorem 4.6 | high | high |
| [PH2_9558](cases/PH2_9558.md#in-english) | Behavior-Regularized Diffusion Policy Optimization for Offline Reinforcement Learning | ICML 2025 | Theorem 4.2 | high | high |
| [PH2_9568](cases/PH2_9568.md#in-english) | Cross-task Calibration for Asynchronous Federated Continual Learning | ICML 2026 | Theorem 5.6 | high | high |
| [PH2_9599](cases/PH2_9599.md#in-english) | Contrastive Reasoning Alignment: Reinforcement Learning from Hidden Representations | ICML 2026 | Proposition 5.1 | high | high |
| [PH2_9678](cases/PH2_9678.md#in-english) | Symmetric Algebraic Circuits and Homomorphism Polynomials | ITCS 2026 | Theorem 1 | high | high |
| [PH2_9797](cases/PH2_9797.md#in-english) | On the Statistical Mechanisms of Distributional Compositional Generalization | ICML 2025 | Corollary 5.8 | high | high |
| [PH2_9864](cases/PH2_9864.md#in-english) | Efficient Online Prediction for High-Dimensional Time Series via Joint Tensor Tucker Decomposition | JMLR 2025 | Theorem 1 | high | medium |

### Round 3 (combinatorics journals): 1

| ID | Paper | Venue | Claim that fails | Confidence, external review | Confidence, recheck |
|---|---|---|---|---|---|
| [PH3_10537](cases/PH3_10537.md#in-english) | Unimodality and cluster algebras from surfaces | EuJC 2026 | Theorem 11 | high | high |

## False as printed, repairable: 195

The claim is false as printed. The change in the paragraph "Repair" of the entry makes it true and keeps the paper's contribution. The proof of the repaired claim was written by the AI agent that made this verdict, and nobody else has checked it. For PH2_5309 and PH2_5574 and PH2_5630 and PH2_6446 and PH2_8345 and PH2_9989 the repair weakens the claim; they are listed here because the paper does not present the claim as one of its contributions. [Table (TSV)](repairable.tsv)

### Round 1 (conferences, mostly reinforcement learning): 8

| ID | Paper | Venue | Claim that fails | Confidence, external review | Confidence, recheck |
|---|---|---|---|---|---|
| [PH1_023](cases/PH1_023.md#in-english) | VIL2C: Value-of-Information Aware Low-Latency Communication for Multi-Agent Reinforcement Learning | AAAI 2026 | Proposition 1 | high | high |
| [PH1_108](cases/PH1_108.md#in-english) | Counterfactual Reasoning for Responsibility Attribution in Probabilistic Multi-Agent Systems | IJCAI 2026 | Proposition 6 | high | medium |
| [PH1_144](cases/PH1_144.md#in-english) | Provably Efficient Exploration in Inverse Constrained Reinforcement Learning | ICML 2025 | Lemma 4.4 | high | medium |
| [PH1_158](cases/PH1_158.md#in-english) | Test-driven Reinforcement Learning in Continuous Control | AAAI 2026 | Theorem 1 | high | medium |
| [PH1_161](cases/PH1_161.md#in-english) | The Value Function Semi-Algebraic Set in Partially Observable Markov Decision Processes | ICML 2026 | Theorem 4.2 | medium | high |
| [PH1_178](cases/PH1_178.md#in-english) | Frequency-Based Hyperparameter Selection in Games | AISTATS 2026 | Theorem 1 | high | high |
| [PH1_233](cases/PH1_233.md#in-english) | Finite-time Convergence Analysis of Actor-Critic with Evolving Reward | ICML 2026 | Proposition 4.13 | high | high |
| [PH1_286](cases/PH1_286.md#in-english) | Procurement Auctions with Predictions: Improved Frugality for Facility Location | NeurIPS 2025 | Theorem 4.1 | high | high |

### Round 2 (conferences and journals in AI and theoretical computer science): 183

| ID | Paper | Venue | Claim that fails | Confidence, external review | Confidence, recheck |
|---|---|---|---|---|---|
| [PH2_0300](cases/PH2_0300.md#in-english) | Protein Fitness Landscape: Spectral Graph Theory Perspective | AISTATS 2025 | Theorem 3 | medium | high |
| [PH2_0323](cases/PH2_0323.md#in-english) | Pure Exploration with Infinite Answers | AISTATS 2026 | Theorem 1 | high | medium |
| [PH2_0342](cases/PH2_0342.md#in-english) | Small Resamples, Sharp Guarantees: Convergence Rates for Resampled Studentized Quantile Estimators | NeurIPS 2025 | Theorem 2 | high | medium |
| [PH2_0385](cases/PH2_0385.md#in-english) | Optimal Local Convergence Rates of Stochastic First-Order Methods under Local Alpha-PL | AISTATS 2026 | Theorem 3.2 | high | high |
| [PH2_0419](cases/PH2_0419.md#in-english) | FDR-SVM: A Federated Distributionally Robust Support Vector Machine via a Mixture of Wasserstein Balls Ambiguity Set | UAI 2025 | Theorem 1 | high | medium |
| [PH2_0483](cases/PH2_0483.md#in-english) | Risk Bounds For Distributional Regression | NeurIPS 2025 | Theorem 3 | high | high |
| [PH2_0577](cases/PH2_0577.md#in-english) | A Model for Combinatorial Dictionary Learning and Inference | ALT 2025 | Theorem 15 | high | high |
| [PH2_0626](cases/PH2_0626.md#in-english) | Smoothed Online Optimization for Target Tracking: Robust and Learning-Augmented Algorithms | ALT 2026 | Theorem 8 | high | medium |
| [PH2_0645](cases/PH2_0645.md#in-english) | On Propagation of Chaos for the Fisher-Rao Gradient Flow in Entropic Mean-Field Optimization | AISTATS 2026 | Theorem 2.9 | high | medium |
| [PH2_0649](cases/PH2_0649.md#in-english) | PAC-Bayesian Bounds on Constrained $`f`$-Entropic Risk Measures | AISTATS 2026 | Theorem 2 | high | high |
| [PH2_0752](cases/PH2_0752.md#in-english) | Omnipredicting Single-Index Models with Multi-Index Models | STOC 2025 | Theorem 5 | high | medium |
| [PH2_0765](cases/PH2_0765.md#in-english) | On the Convergence of Continual Federated Learning Using Incrementally Aggregated Gradients | AISTATS 2025 | Theorem 5 | high | medium |
| [PH2_0842](cases/PH2_0842.md#in-english) | Geometry Meets Incentives: Sample-Efficient Incentivized Exploration with Linear Contexts | NeurIPS 2025 | Theorem 13 | medium | high |
| [PH2_0913](cases/PH2_0913.md#in-english) | Learning the Pareto Front Using Bootstrapped Observation Samples | AISTATS 2025 | Theorem 3.3 | high | medium |
| [PH2_0969](cases/PH2_0969.md#in-english) | Actor-Critics Can Achieve Optimal Sample Efficiency | ICML 2025 | Theorem 2 | high | high |
| [PH2_1100](cases/PH2_1100.md#in-english) | Second-Order Smooth Planning with Optimal-Transport Bellman Smoothing | ICML 2026 | Theorem 7.2 | high | medium |
| [PH2_1120](cases/PH2_1120.md#in-english) | Variance Reduction and Low Sample Complexity in Stochastic Optimization via Proximal Point Method | ALT 2026 | Theorem 1 | high | high |
| [PH2_1140](cases/PH2_1140.md#in-english) | Offline Multi-task Transfer RL with Representational Penalization | AISTATS 2025 | Theorem 4.1 | high | medium |
| [PH2_1210](cases/PH2_1210.md#in-english) | Valid Selection among Conformal Sets | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_1215](cases/PH2_1215.md#in-english) | Outcome-Based Online Reinforcement Learning: Algorithms and Fundamental Limits | NeurIPS 2025 | Theorem 2 | high | high |
| [PH2_1248](cases/PH2_1248.md#in-english) | Beyond Prediction: Managing the Repercussions of Machine Learning Applications | NeurIPS 2025 | Theorem 3 | high | medium |
| [PH2_1254](cases/PH2_1254.md#in-english) | Quantifying Distributional Invariance in Causal Subgraph for IRM-Free Graph Generalization | NeurIPS 2025 | Theorem 1 | high | medium |
| [PH2_1319](cases/PH2_1319.md#in-english) | Performative Policy Gradient: Optimality in Performative Reinforcement Learning | ICML 2026 | Theorem 2 | high | high |
| [PH2_1338](cases/PH2_1338.md#in-english) | PRISM: Gauge-Invariant Tangent-Space Differentially Private LoRA | ICML 2026 | Theorem 3.4 | high | high |
| [PH2_1352](cases/PH2_1352.md#in-english) | Data-dependent Bounds with $`T`$-Optimal Best-of-Both-Worlds Guarantees in Multi-Armed Bandits using Stability-Penalty Matching | COLT 2025 | Theorem 7 | high | medium |
| [PH2_1363](cases/PH2_1363.md#in-english) | Reinforcement Learning with Imperfect Transition Predictions: A Bellman-Jensen Approach | NeurIPS 2025 | Theorem 5.1 | high | high |
| [PH2_1364](cases/PH2_1364.md#in-english) | Efficient Safe Meta-Reinforcement Learning: Provable Near-Optimality and Anytime Safety | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_1372](cases/PH2_1372.md#in-english) | Model Evaluation in the Dark: Robust Classifier Metrics with Missing Labels | AISTATS 2025 | Theorem 3 | high | high |
| [PH2_1376](cases/PH2_1376.md#in-english) | A Convex Relaxation Approach to Generalization Analysis for Parallel Positively Homogeneous Networks | AISTATS 2025 | Theorem 2 | high | high |
| [PH2_1381](cases/PH2_1381.md#in-english) | Sparse Causal Effect Estimation using Two-Sample Summary Statistics in the Presence of Unmeasured Confounding | AISTATS 2025 | Theorem 3.1 | high | medium |
| [PH2_1386](cases/PH2_1386.md#in-english) | Bridging Rested and Restless Bandits with Graph-Triggering: Rising and Rotting | JMLR 2026 | Theorem 10 | high | high |
| [PH2_1392](cases/PH2_1392.md#in-english) | When Does Model Multiplicity Affect Prediction Intervals? A Sharp Phase Transition | UAI 2026 | Theorem 7 | high | high |
| [PH2_1399](cases/PH2_1399.md#in-english) | A Correlation Analysis Approach to Finding Interpretable Latent Representations via Conditional Generative Models | AISTATS 2026 | Theorem 3.3 | high | medium |
| [PH2_1417](cases/PH2_1417.md#in-english) | Efficient and Provable Algorithms for Covariate Shift | ALT 2026 | Theorem 5 | high | high |
| [PH2_1429](cases/PH2_1429.md#in-english) | Fair Rent Division: New Budget and Rent Constraints | FSTTCS 2025 | Theorem 10 | high | high |
| [PH2_1448](cases/PH2_1448.md#in-english) | Look-Ahead Reasoning on Learning Platforms | NeurIPS 2025 | Theorem 5 | high | high |
| [PH2_1495](cases/PH2_1495.md#in-english) | What Expressivity Theory Misses: Message Passing Complexity for GNNs | NeurIPS 2025 | Theorem 4.6 | high | medium |
| [PH2_1523](cases/PH2_1523.md#in-english) | A Fine-grained Characterization of PAC Learnability | COLT 2025 | Theorem 5 | high | high |
| [PH2_1526](cases/PH2_1526.md#in-english) | An Information-Geometric Approach to Artificial Curiosity | AISTATS 2026 | Theorem 3.2 | high | medium |
| [PH2_1570](cases/PH2_1570.md#in-english) | Understanding Softmax Attention Layers: Exact Mean-Field Analysis on a Toy Problem | NeurIPS 2025 | Proposition 2(B) | high | high |
| [PH2_1677](cases/PH2_1677.md#in-english) | Learning multivariate Gaussians with imperfect advice | ICML 2025 | Theorem 1.2 | high | medium |
| [PH2_1685](cases/PH2_1685.md#in-english) | Coresets for Clustering Under Stochastic Noise | NeurIPS 2025 | Theorem 3.3 | high | medium |
| [PH2_1694](cases/PH2_1694.md#in-english) | Balancing Positive and Negative Classification Error Rates in Positive-Unlabeled Learning | NeurIPS 2025 | Theorem 3.3 | high | medium |
| [PH2_1708](cases/PH2_1708.md#in-english) | CAP: A General Algorithm for Online Selective Conformal Prediction with FCR Control | JMLR 2025 | Theorem 14 | high | high |
| [PH2_1721](cases/PH2_1721.md#in-english) | Low-dimensional Functions are Efficiently Learnable under Randomly Biased Distributions | COLT 2025 | Theorem 7 | high | high |
| [PH2_1773](cases/PH2_1773.md#in-english) | Stochastic Regret Guarantees for Online Zeroth- and First-Order Bilevel Optimization | NeurIPS 2025 | Theorem 2.6 | high | medium |
| [PH2_1796](cases/PH2_1796.md#in-english) | On the Expressivity of Selective State-Space Layers: A Multivariate Polynomial Approach | AISTATS 2026 | Theorem 3 | high | high |
| [PH2_1807](cases/PH2_1807.md#in-english) | Noise-Free Dynamic Rank-Adaptation via Riemannian Methods in Federated Fine-Tuning | AISTATS 2026 | Theorem 1 | high | high |
| [PH2_1838](cases/PH2_1838.md#in-english) | Strategic Hypothesis Testing | NeurIPS 2025 | Theorem 4.2 | high | medium |
| [PH2_1930](cases/PH2_1930.md#in-english) | Latent-IMH: Efficient Bayesian Inference for Inverse Problems with Approximate Operators | AISTATS 2026 | Theorem 4.3 | high | high |
| [PH2_1934](cases/PH2_1934.md#in-english) | A Random Matrix Approach to Low-Multilinear-Rank Tensor Approximation | JMLR 2025 | Theorem 15 | high | medium |
| [PH2_1961](cases/PH2_1961.md#in-english) | Beyond Spectral Clustering: Probabilistic Cuts for Differentiable Graph Partitioning | AISTATS 2026 | Equation (27) following statement | high | high |
| [PH2_2021](cases/PH2_2021.md#in-english) | Beyond Worst-Case Online Allocation via Dynamic Max-min Fairness | EC 2025 | Theorem 4.1 | high | high |
| [PH2_2136](cases/PH2_2136.md#in-english) | Is Your Diffusion Model Actually Denoising? | NeurIPS 2025 | Theorem 3 | high | high |
| [PH2_2193](cases/PH2_2193.md#in-english) | Ordered $`\mathcal V`$-information Growth: A Fresh Perspective on Shared Information | AISTATS 2025 | P4 | medium | high |
| [PH2_2212](cases/PH2_2212.md#in-english) | Sharp Concentration Bounds for Bundle-Valued Statistics on Manifolds | ICML 2026 | Theorem 2 | high | high |
| [PH2_2307](cases/PH2_2307.md#in-english) | Accelerating Model-Free Optimization via Averaging of Cost Samples | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_2352](cases/PH2_2352.md#in-english) | On the Convergence of Continuous Single-timescale Actor-critic | ICML 2025 | Theorem 5.1 | high | high |
| [PH2_2365](cases/PH2_2365.md#in-english) | Robust Generalization with Adaptive Optimal Transport Priors for Decision-Focused Learning | AISTATS 2026 | Theorem 4.2 | high | high |
| [PH2_2426](cases/PH2_2426.md#in-english) | Eliciting Truthful Feedback for Preference-Based Learning via the VCG Mechanism | AISTATS 2026 | Theorem 1, part 2 | high | medium |
| [PH2_2450](cases/PH2_2450.md#in-english) | Unlabeled Data Can Provably Enhance In-Context Learning of Transformers | NeurIPS 2025 | Theorem 4.2 | high | medium |
| [PH2_2491](cases/PH2_2491.md#in-english) | TimeLAVA: Learning-Agnostic Valuation for Time Series Data | ICML 2026 | Theorem 5.3 | high | high |
| [PH2_2516](cases/PH2_2516.md#in-english) | Computational Efficiency under Covariate Shift in Kernel Ridge Regression | NeurIPS 2025 | Theorem 1 | high | medium |
| [PH2_2573](cases/PH2_2573.md#in-english) | Task-Driven Discrete Representation Learning | AISTATS 2025 | Corollary 3.3 | high | high |
| [PH2_2600](cases/PH2_2600.md#in-english) | Probability-Raising Causality for Uncertain Parametric Markov Decision Processes with PAC Guarantees | UAI 2025 | Theorem 3 | high | medium |
| [PH2_2627](cases/PH2_2627.md#in-english) | Local Identifying Causal Relations in the Presence of Latent Variables | ICML 2025 | Theorem 2 | high | medium |
| [PH2_2661](cases/PH2_2661.md#in-english) | Approximating Minimum Dominating Set with Few Awake Rounds | DISC 2026 | Theorem 10 | high | high |
| [PH2_2664](cases/PH2_2664.md#in-english) | How Classifier Features Transfer to Downstream: An Asymptotic Analysis in a Two-Layer Model | NeurIPS 2025 | Theorem 3.1 | high | medium |
| [PH2_2731](cases/PH2_2731.md#in-english) | On Group Sufficiency Under Label Bias | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_2745](cases/PH2_2745.md#in-english) | Provably Efficient Reinforcement Learning for Sparse Dynamical Systems with Non-Gaussian Noise | AISTATS 2026 | Theorem 3.4 | high | medium |
| [PH2_2782](cases/PH2_2782.md#in-english) | Fairness Uncertainty Quantification: A Constrained Stochastic Optimization Perspective | UAI 2026 | Theorem 5.2, Part 2 | high | medium |
| [PH2_2808](cases/PH2_2808.md#in-english) | Single-Network Asymptotics for Causal Inference with Partial Network Data | UAI 2026 | Theorem 3.2 | high | high |
| [PH2_2823](cases/PH2_2823.md#in-english) | Towards Straggler-Resilient Split Federated Learning: An Unbalanced Update Approach | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_2827](cases/PH2_2827.md#in-english) | Tell Me Why: Incentivizing Explanations | EC 2026 | Theorem 8 | high | medium |
| [PH2_2843](cases/PH2_2843.md#in-english) | Deep sequence models tend to memorize geometrically; it is unclear why | ICML 2026 | Refutation 3d | high | high |
| [PH2_3015](cases/PH2_3015.md#in-english) | Reflective Hamiltonian Monte Carlo: Mixing Analysis and Application to Sampling on Stiefel Manifold | ICML 2026 | Theorem 4.5 | high | high |
| [PH2_3130](cases/PH2_3130.md#in-english) | Isotropic Noise in Stochastic and Quantum Convex Optimization | NeurIPS 2025 | Theorem 1 | high | medium |
| [PH2_3143](cases/PH2_3143.md#in-english) | Generalized Top-k Mallows Model for Ranked Choices | NeurIPS 2025 | Theorem 5.1 | high | medium |
| [PH2_3169](cases/PH2_3169.md#in-english) | From Sets to Points: Simplifying MSO Interpretations via Reparameterizations | ICALP 2026 | Theorem 3.1 | high | medium |
| [PH2_3188](cases/PH2_3188.md#in-english) | Diffusion Models Are Statistically Optimal for Learning Low-Dimensional Multi-Modal Distributions | ICML 2026 | Theorem 2 | high | high |
| [PH2_3203](cases/PH2_3203.md#in-english) | Sliced Wasserstein Regression | JMLR 2026 | Theorem 2 | high | medium |
| [PH2_3228](cases/PH2_3228.md#in-english) | Sharp Inequalities between Total Variation and Hellinger Distances for Gaussian Mixtures | ICML 2026 | Theorem 4.3 | high | high |
| [PH2_3270](cases/PH2_3270.md#in-english) | Improved Coresets for Vertical Federated Learning: Regularized Linear and Logistic Regressions | ICML 2025 | Lemma B.3 | high | medium |
| [PH2_3371](cases/PH2_3371.md#in-english) | Risk-Bounded Distribution Reconstruction: Stable Statistic Calibration for Long-Tailed Recognition | ICML 2026 | Proposition 2.11 | high | medium |
| [PH2_3438](cases/PH2_3438.md#in-english) | Online Covering with Multiple Experts | ALT 2026 | Theorem 3 | high | medium |
| [PH2_3450](cases/PH2_3450.md#in-english) | Generative Social Choice: The Next Generation | ICML 2025 | Theorem 3.2 | high | high |
| [PH2_3691](cases/PH2_3691.md#in-english) | Looped ReLU MLPs May Be All You Need as Practical Programmable Computers | AISTATS 2025 | Lemma D.1 | high | high |
| [PH2_3825](cases/PH2_3825.md#in-english) | Implicit vs Unfolded Graph Neural Networks | JMLR 2025 | Theorem 9 | high | high |
| [PH2_3866](cases/PH2_3866.md#in-english) | Kernel-based Maximum-of-difference Test for Two-sample Comparison | ICML 2026 | Theorem 3.2 | high | medium |
| [PH2_3932](cases/PH2_3932.md#in-english) | Conservative classifiers do consistently well with improving agents: characterizing statistical and online learning | NeurIPS 2025 | Theorem 6.2 | high | medium |
| [PH2_4001](cases/PH2_4001.md#in-english) | Conservation Laws for Modern Neural Architectures | ICML 2026 | Theorem 4.7 | high | medium |
| [PH2_4022](cases/PH2_4022.md#in-english) | A Unifying Relational Perspective on Expressive Lottery Tickets | ICML 2026 | Theorem B.1 | high | high |
| [PH2_4080](cases/PH2_4080.md#in-english) | Secretary Problem with Predictions and Ordering | AISTATS 2026 | Theorem 1 | high | high |
| [PH2_4168](cases/PH2_4168.md#in-english) | Parametric Scaling Law of Tuning Bias in Conformal Prediction | ICML 2025 | Proposition 4.6 | high | medium |
| [PH2_4230](cases/PH2_4230.md#in-english) | Contextual Bandits for Unbounded Context Distributions | ICML 2025 | Theorem 4 | high | medium |
| [PH2_4266](cases/PH2_4266.md#in-english) | Simplex Constrained Sparse Optimization via Tail Screening | JMLR 2025 | Theorem 15 | high | high |
| [PH2_4290](cases/PH2_4290.md#in-english) | Emergence of Globally Attracting Fixed Points in Deep Neural Networks With Nonlinear Activations | AISTATS 2025 | Proposition 1 | high | high |
| [PH2_4299](cases/PH2_4299.md#in-english) | Certificates for Complex-Compatible Learned Cochain Laplacians | ICML 2026 | Theorem 5.6 | high | medium |
| [PH2_4306](cases/PH2_4306.md#in-english) | Extracting Rare Dependence Patterns via Adaptive Sample Reweighting | ICML 2025 | Theorem 3.7 | high | high |
| [PH2_4318](cases/PH2_4318.md#in-english) | Stepsize anything: A unified learning rate schedule for budgeted-iteration training | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_4339](cases/PH2_4339.md#in-english) | Sparse-pivot: Dynamic correlation clustering for node insertions | ICML 2025 | Theorem 2.1 | high | high |
| [PH2_4346](cases/PH2_4346.md#in-english) | Tree-Sliced Entropy Partial Transport | NeurIPS 2025 | Theorem 3.3 | high | high |
| [PH2_4386](cases/PH2_4386.md#in-english) | Geometric Convergence of Gauss–Newton for Neural Networks: Riemannian Geometry and Adaptive Damping | ICML 2026 | Theorem 3.8 | high | high |
| [PH2_4416](cases/PH2_4416.md#in-english) | Probabilistic Factorial Experimental Design for Combinatorial Interventions | ICML 2025 | Theorem 4.4 | high | medium |
| [PH2_4419](cases/PH2_4419.md#in-english) | Bridging Arbitrary and Tree Metrics via Differentiable Gromov Hyperbolicity | NeurIPS 2025 | Theorem 3.3 | high | high |
| [PH2_4420](cases/PH2_4420.md#in-english) | Learning Optimal Multimodal Information Bottleneck Representations | ICML 2025 | Proposition 5.7 | high | high |
| [PH2_4421](cases/PH2_4421.md#in-english) | A High-Dimensional Statistical Method for Optimizing Transfer Quantities in Multi-Source Transfer Learning | NeurIPS 2025 | Theorem 7 | high | medium |
| [PH2_4471](cases/PH2_4471.md#in-english) | Trees to Flows and Back: Unifying Decision Trees and Diffusion Models | ICML 2026 | Theorem 2.9 | high | high |
| [PH2_4486](cases/PH2_4486.md#in-english) | Autoencoding Random Forests | NeurIPS 2025 | Theorem 3.4(c) | high | high |
| [PH2_4533](cases/PH2_4533.md#in-english) | Kernel Learning with Adversarial Features: Numerical Efficiency and Adaptive Regularization | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_4541](cases/PH2_4541.md#in-english) | The Geometry of Projection Heads: Conditioning, Invariance, and Collapse | ICML 2026 | Theorem 3.2 | high | high |
| [PH2_4544](cases/PH2_4544.md#in-english) | Multi-agent imitation learning with function approximation: linear Markov games and beyond | ICML 2026 | Theorem 3.3 | high | high |
| [PH2_4548](cases/PH2_4548.md#in-english) | Complexity of Vector-valued Prediction: From Linear Models to Stochastic Convex Optimization | ALT 2026 | Theorem 4 | high | high |
| [PH2_4556](cases/PH2_4556.md#in-english) | Convex Basins in Single-Index Model Loss Landscapes: Applications to Robust Recovery under Strong Adversarial Corruption | ICML 2026 | Theorem 4.3 | high | high |
| [PH2_4561](cases/PH2_4561.md#in-english) | Observation Interference in Partially Observable Assistance Games | ICML 2025 | Theorem 4.7 | high | medium |
| [PH2_4842](cases/PH2_4842.md#in-english) | BCE vs. CE in Deep Feature Learning | ICML 2025 | Theorem 3.2 | high | medium |
| [PH2_4973](cases/PH2_4973.md#in-english) | Nonconvex Theory of $`M`$-estimators with Decomposable Regularizers | ICML 2025 | Theorem 4.2 | high | high |
| [PH2_5045](cases/PH2_5045.md#in-english) | SONAR: Long-Range Graph Propagation Through Information Waves | NeurIPS 2025 | Theorem 3.4 | high | high |
| [PH2_5099](cases/PH2_5099.md#in-english) | A Classification View on Meta Learning Bandits | ICML 2025 | Theorem 4.4 | high | high |
| [PH2_5173](cases/PH2_5173.md#in-english) | qPOTS: Efficient Batch Multiobjective Bayesian Optimization via Pareto Optimal Thompson Sampling | AISTATS 2025 | Theorem 3.4 | high | medium |
| [PH2_5185](cases/PH2_5185.md#in-english) | Optimising Utility Functions in Multi-Objective Markov Decision Processes | JMLR 2026 | Theorem 8(2) | high | high |
| [PH2_5298](cases/PH2_5298.md#in-english) | Stabilizing Welfare-Maximizing Decisions via Endogenous Transfers | IJCAI 2026 | Theorem 1 | high | high |
| [PH2_5303](cases/PH2_5303.md#in-english) | Learning the Best Under Constraints: A Duality-Based Framework | ICML 2026 | Theorem 3.1 | high | medium |
| [PH2_5309](cases/PH2_5309.md#in-english) | Automatic Visual Instrumental Variable Learning for Confounding-Resistant Domain Generalization | NeurIPS 2025 | Theorem 1 | medium | high |
| [PH2_5360](cases/PH2_5360.md#in-english) | Fixed-Confidence Multiple Change Point Identification under Bandit Feedback | ICML 2025 | Theorem 5.2 (13), Theorem 5.4 and Theorem 5.5 (18) | high | medium |
| [PH2_5407](cases/PH2_5407.md#in-english) | Proximal Policy Optimization Suffices for On-Policy Reinforcement Learning | UAI 2026 | Theorem 2 | high | high |
| [PH2_5415](cases/PH2_5415.md#in-english) | In-Context Learning as Rate–Distortion Optimization | ICML 2026 | Theorem 4.1 | high | high |
| [PH2_5546](cases/PH2_5546.md#in-english) | Trajectory-Aware Certified Decentralized Unlearning via SGD Stability | ICML 2026 | Theorem 4.4 | high | medium |
| [PH2_5549](cases/PH2_5549.md#in-english) | Is Spurious Correlation Removal Always Learnable? | ICML 2026 | Theorem 4.15 | high | medium |
| [PH2_5566](cases/PH2_5566.md#in-english) | Multiresolution Analysis and Statistical Thresholding on Dynamic Networks | NeurIPS 2025 | Theorem 4.1 | high | high |
| [PH2_5574](cases/PH2_5574.md#in-english) | FedIGL: Federated Invariant Graph Learning for Non-IID Graphs | NeurIPS 2025 | Theorem 4.1 | high | medium |
| [PH2_5630](cases/PH2_5630.md#in-english) | Graph–Smoothed Bayesian Black-Box Shift Estimator and Its Information Geometry | NeurIPS 2025 | Theorem 2 | high | medium |
| [PH2_5672](cases/PH2_5672.md#in-english) | Graph-based Symbolic Regression with Invariance and Constraint Encoding | NeurIPS 2025 | Theorem 3.2 | high | high |
| [PH2_5681](cases/PH2_5681.md#in-english) | Tracking Most Significant Shifts in Infinite-Armed Bandits | ICML 2025 | Corollary 5 | high | medium |
| [PH2_5755](cases/PH2_5755.md#in-english) | STITCH-OPE: Trajectory Stitching with Guided Diffusion for Off-Policy Evaluation | NeurIPS 2025 | Theorem 3.3 | medium | high |
| [PH2_5822](cases/PH2_5822.md#in-english) | Tight High-Probability Bounds for Nonconvex Heavy-Tailed Scenario under Weaker Assumptions | NeurIPS 2025 | Theorem 3 | high | medium |
| [PH2_5837](cases/PH2_5837.md#in-english) | Limitations on Accurate, Trusted, Human-Level Reasoning | FORC 2026 | Theorem 24 | high | high |
| [PH2_5945](cases/PH2_5945.md#in-english) | QuanONet: Quantum Neural Operator with Application to Differential Equation | ICML 2025 | Theorem 3.1 | high | high |
| [PH2_6031](cases/PH2_6031.md#in-english) | On the Clean Generalization and Robust Overfitting in Adversarial Training from Two Theoretical Views: Representation Complexity and Training Dynamics | ICML 2025 | Theorem 4.4 | high | medium |
| [PH2_6050](cases/PH2_6050.md#in-english) | Clustering and Pruning in Causal Data Fusion | JMLR 2026 | Theorem 8 | high | medium |
| [PH2_6221](cases/PH2_6221.md#in-english) | Dynamic Necklace Splitting | ICDT 2026 | Proposition 10 | high | high |
| [PH2_6256](cases/PH2_6256.md#in-english) | Rethinking Gradient Step Denoiser: Towards Truly Pseudo-Contractive Operator | NeurIPS 2025 | Theorem 4.5 | high | high |
| [PH2_6317](cases/PH2_6317.md#in-english) | Semi-Supervised Regression with Heteroscedastic Pseudo-Labels | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_6346](cases/PH2_6346.md#in-english) | Minimizing Upper Confidence Bounds: A Data-Driven Framework for Stochastic Programming | ICML 2026 | Theorem 3.4 | high | medium |
| [PH2_6356](cases/PH2_6356.md#in-english) | Quantum Optimization via Gradient-Based Hamiltonian Descent | ICML 2025 | Theorem 6 | medium | medium |
| [PH2_6407](cases/PH2_6407.md#in-english) | Gaussian Approximation for Two-Timescale Linear Stochastic Approximation | AAAI 2026 | Theorem 2 | high | medium |
| [PH2_6446](cases/PH2_6446.md#in-english) | Efficient Diffusion Models under Nonconvex Equality and Inequality constraints via Landing | ICML 2026 | Proposition 1 | high | medium |
| [PH2_6511](cases/PH2_6511.md#in-english) | A Time-Reparameterized Cumulative Intensity Extrapolation Sampler for Discrete Flow Matching | ICML 2026 | Equation (21) | high | high |
| [PH2_6544](cases/PH2_6544.md#in-english) | Mean-Payoff-Parity and Lifting Strategies from MDPs to 2-Player Stochastic Games | CONCUR 2026 | Proposition 8 | high | high |
| [PH2_6551](cases/PH2_6551.md#in-english) | Optimal Conformal Prediction under Epistemic Uncertainty | UAI 2026 | Proposition 4.6 | high | high |
| [PH2_6606](cases/PH2_6606.md#in-english) | Beyond Bounds: Quantifying the Probability of Counterfactual Fairness | UAI 2026 | Lemma 2 | high | medium |
| [PH2_6810](cases/PH2_6810.md#in-english) | Neural Representational Consistency Emerges from Probabilistic Neural-Behavioral Representation Alignment | ICML 2025 | Theorem 3.1 | high | medium |
| [PH2_6988](cases/PH2_6988.md#in-english) | Conformal Prediction with Cellwise Outliers: A Detect-then-Impute Approach | ICML 2025 | Theorem 4.3 | high | high |
| [PH2_7016](cases/PH2_7016.md#in-english) | Counting Patterns in Degenerate Graphs in Constant Space | MFCS 2026 | Theorem 4 | high | high |
| [PH2_7036](cases/PH2_7036.md#in-english) | Bilateral Treewidth for QBF: Where Strategies and Resolution Meet | SAT 2026 | Lemma 12 | high | medium |
| [PH2_7111](cases/PH2_7111.md#in-english) | A Certified Unlearning Approach without Access to Source Data | ICML 2025 | Theorem 4.2 | high | medium |
| [PH2_7128](cases/PH2_7128.md#in-english) | Class-Grouped Normalized Momentum and Faster Hyperparameter Exploration to Tackle Class Imbalance in Federated Learning | ICML 2026 | Theorem 3.6 | high | high |
| [PH2_7182](cases/PH2_7182.md#in-english) | KeeA*: Epistemic Exploratory A* Search via Knowledge Calibration | NeurIPS 2025 | Theorem 4.1 | high | medium |
| [PH2_7226](cases/PH2_7226.md#in-english) | Mixture-of-Experts Meets In-Context Reinforcement Learning | NeurIPS 2025 | Theorem 1 | high | high |
| [PH2_7232](cases/PH2_7232.md#in-english) | Functional Adjoint Sampler: Scalable Sampling on Infinite Dimensional Spaces | ICML 2026 | Theorem 2 | high | high |
| [PH2_7386](cases/PH2_7386.md#in-english) | Semi-infinite Nonconvex Constrained Min-Max Optimization | NeurIPS 2025 | Theorem 4.2, part 2 | high | high |
| [PH2_7433](cases/PH2_7433.md#in-english) | ODD: Overlap-aware Estimation of Model Performance under Distribution Shift | UAI 2025 | Theorem 3.7 | high | medium |
| [PH2_7460](cases/PH2_7460.md#in-english) | Lazy Intermediate Representations for Algebraic Effects | LICS 2026 | Lemma 6 | high | high |
| [PH2_7543](cases/PH2_7543.md#in-english) | Learning Policy Committees for Effective Personalization in MDPs with Diverse Tasks | ICML 2025 | Theorem 3.4 | high | high |
| [PH2_7794](cases/PH2_7794.md#in-english) | Universal Properties of Petri Net Unfoldings | FSCD 2026 | Theorem 20 | high | high |
| [PH2_8125](cases/PH2_8125.md#in-english) | Abstracting the Indistinguishable in ASP | IJCAI 2026 | Theorem 35 | high | high |
| [PH2_8154](cases/PH2_8154.md#in-english) | Parallel Query Processing with Heterogeneous Machines | ICDT 2025 | Theorem 1 | high | high |
| [PH2_8336](cases/PH2_8336.md#in-english) | R3DM: Enabling Role Discovery and Diversity Through Dynamics Models in Multi-agent Reinforcement Learning | ICML 2025 | Theorem 4.1 | high | medium |
| [PH2_8342](cases/PH2_8342.md#in-english) | AT-Field: Rethinking the Games in Adversarial Training | AAAI 2026 | Theorem 3 | medium | medium |
| [PH2_8345](cases/PH2_8345.md#in-english) | The Power of Random Features and the Limits of Distribution-Free Gradient Descent | ICML 2025 | Theorem C.7 | high | medium |
| [PH2_8441](cases/PH2_8441.md#in-english) | Expectation in Stochastic Games with Prefix-Independent Objectives | CONCUR 2025 | Theorem 7 | high | high |
| [PH2_8442](cases/PH2_8442.md#in-english) | Reconstructing Network Outbreaks under Group Surveillance | AAMAS 2026 | Theorem 4 | medium | medium |
| [PH2_8476](cases/PH2_8476.md#in-english) | Mitigating Gradient Pathology in PINNs through Aligned Constraint | ICML 2026 | Theorem 4.1 | high | high |
| [PH2_8508](cases/PH2_8508.md#in-english) | Federated Learning with Unlabeled Clients: Personalization Can Happen in Low Dimensions | ICML 2026 | Theorem 4.1 | high | medium |
| [PH2_8565](cases/PH2_8565.md#in-english) | Riemann Tensor Neural Networks: Learning Conservative Systems with Physics-Constrained Networks | ICML 2025 | Theorem 2.4 | high | high |
| [PH2_8592](cases/PH2_8592.md#in-english) | Hessian Geometry of Latent Space in Generative Models | ICML 2025 | Theorem 3.2 | high | medium |
| [PH2_8697](cases/PH2_8697.md#in-english) | Sparse Causal Discovery with Generative Intervention for Unsupervised Graph Domain Adaptation | ICML 2025 | Theorem 3.1 | high | medium |
| [PH2_8719](cases/PH2_8719.md#in-english) | Distributionally Robust Causal Abstractions | ICML 2026 | Theorem 4.1 | high | high |
| [PH2_9110](cases/PH2_9110.md#in-english) | HEAP: Hyper Extended A-PDHG Operator for Constrained High-dim PDEs | ICML 2025 | Theorem 3.2 | high | medium |
| [PH2_9370](cases/PH2_9370.md#in-english) | Score matching for bridges without learning time-reversals | AISTATS 2025 | Theorem 4.1 | high | high |
| [PH2_9608](cases/PH2_9608.md#in-english) | When Maximum Entropy Misleads Policy Optimization | ICML 2025 | Theorem 5.5 | high | medium |
| [PH2_9957](cases/PH2_9957.md#in-english) | Compressibility Measures and Succinct Data Structures for Piecewise Linear Approximations | ISAAC 2025 | Theorem 8 | high | high |
| [PH2_9989](cases/PH2_9989.md#in-english) | A Sobering Look at Tabular Data Generation via Probabilistic Circuits | UAI 2026 | Theorem 2.1 | high | medium |

### Round 4 (award papers of 2025 and 2026, orals of NeurIPS 2026): 4

| ID | Paper | Venue | Claim that fails | Confidence, external review | Confidence, recheck |
|---|---|---|---|---|---|
| [PH4_0016](cases/PH4_0016.md#in-english) | Gaussian Process Limit Reveals Structural Benefits of Graph Transformers | UAI 2026 | Corollary 2 | high | high |
| [PH4_0021](cases/PH4_0021.md#in-english) | Why Diffusion Models Don't Memorize: The Role of Implicit Dynamical Regularization in Training | NeurIPS 2025 | Theorem 3.1 | high | high |
| [PH4_1017](cases/PH4_1017.md#in-english) | Binding Multiple Modalities via Multimodal Wasserstein Barycenter | NeurIPS 2026 | Theorem 3.2 | high | medium |
| [PH4_1106](cases/PH4_1106.md#in-english) | Can In-Context Learning Support Intrinsic Curiosity? | NeurIPS 2026 | Corollary 6.1 | high | high |

## No verdict in the recheck: 6

The external review kept these papers as refuted main results. We did not recheck the papers on cryptography. In 3 papers a safety filter of the AI service stopped the answer of the checking agent. The table [real-main.tsv](real-main.tsv) includes them, without a confidence of the recheck.

| ID | Paper | Venue | Claim that fails | Confidence, external review | Confidence, recheck |
|---|---|---|---|---|---|
| [PH2_0771](cases/PH2_0771.md) | Information-computation gaps in quantum learning via low-degree likelihood | COLT 2026 | Theorem 25 | high | - |
| [PH2_1091](cases/PH2_1091.md) | Classical Commitments to Quantum States | STOC 2025 | Theorem B.8 | high | - |
| [PH2_4172](cases/PH2_4172.md#in-english) | Improved Approximations for Hard Graph Problems using Predictions | ICML 2025 | Theorem B.2 | high | - |
| [PH2_4671](cases/PH2_4671.md) | Powerful and Theoretically Guaranteed Independence Testing on Heterogeneous Federated Clients | ICML 2026 | Theorem 5.1 | high | - |
| [PH2_6296](cases/PH2_6296.md#in-english) | Hardness of Clique Approximation for Monotone Circuits | CCC 2025 | Theorem 4 | high | - |
| [PH2_7475](cases/PH2_7475.md#in-english) | Monotone Bounded-Depth Complexity of Homomorphism Polynomials | MFCS 2025 | Theorem 2 | high | - |

## Smaller errors found earlier: 95

These papers were once thought to have a refuted main result. The external review found that the main result survives. They were not part of the recheck. For a "repairable" counterexample a numbered claim is false as printed, but a natural repair keeps what the paper promises. For a gap a step of the proof is wrong or unsupported; the claim itself has not been shown to be false. The files of these papers are in Japanese. [Table (TSV)](secondary.tsv)

| ID | Paper | Venue | Class | Confidence of the external review |
|---|---|---|---|---|
| [PH1_067](cases/PH1_067.md) | Automating the Refinement of Reinforcement Learning Specifications | ICLR 2026 | counterexample, repairable | medium |
| [PH1_128](cases/PH1_128.md) | Learning in Zero-Sum Markov Games: Relaxing Strong Reachability and Mixing Time Assumptions | AAAI 2026 | gap in the proof | high |
| [PH1_141](cases/PH1_141.md) | Policy Newton Algorithm in Reproducing Kernel Hilbert Space | ICLR 2026 | counterexample, repairable | medium |
| [PH1_236](cases/PH1_236.md) | Online Robust Planning Under Model Uncertainty: A Sample-Based Approach | AAAI 2026 | gap in the proof | high |
| [PH2_0365](cases/PH2_0365.md) | Flexible Demand Manipulation | EC 2026 | counterexample, repairable | high |
| [PH2_0531](cases/PH2_0531.md) | Fair Continuous Resource Allocation with Equality of Impact | NeurIPS 2025 | gap in the proof | medium |
| [PH2_0535](cases/PH2_0535.md) | A Unified Framework for Variable Selection in Model-Based Clustering with Missing Not at Random | NeurIPS 2025 | gap in the proof | high |
| [PH2_0621](cases/PH2_0621.md) | What and How does In-Context Learning Learn? Bayesian Model Averaging, Parameterization, and Generalization | AISTATS 2025 | gap in the proof | medium |
| [PH2_0852](cases/PH2_0852.md) | Causal discovery in mixed additive noise models | AISTATS 2025 | gap in the proof | medium |
| [PH2_1074](cases/PH2_1074.md) | EVODiff: Entropy-aware Variance Optimized Diffusion Inference | NeurIPS 2025 | gap in the proof | high |
| [PH2_1159](cases/PH2_1159.md) | Online robust locally differentially private learning for nonparametric regression | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_1205](cases/PH2_1205.md) | Consistent PCA and Spectral Clustering | AISTATS 2026 | counterexample, repairable | medium |
| [PH2_1234](cases/PH2_1234.md) | Adam Reduces a Unique Form of Sharpness: Theoretical Insights Near the Minimizer Manifold | NeurIPS 2025 | counterexample, repairable | medium |
| [PH2_1274](cases/PH2_1274.md) | Finding Interior Optimum of Black-box Constrained Objective with Bayesian Optimization | UAI 2025 | gap in the proof | medium |
| [PH2_1396](cases/PH2_1396.md) | Embedding Network Autoregression for Time Series Analysis and Causal Peer Effect Inference | JMLR 2026 | counterexample, repairable | medium |
| [PH2_1412](cases/PH2_1412.md) | Continuous-time Riemannian SGD and SVRG Flows on Wasserstein Probabilistic Space | NeurIPS 2025 | gap in the proof | high |
| [PH2_1577](cases/PH2_1577.md) | Scalable Valuation of Human Feedback through Provably Robust Model Alignment | NeurIPS 2025 | gap in the proof | high |
| [PH2_1652](cases/PH2_1652.md) | Towards Unified Native Spaces in Kernel Methods | JMLR 2025 | counterexample, repairable | high |
| [PH2_1737](cases/PH2_1737.md) | Unbalanced Optimal Total Variation Transport: A Theoretical Approach to Spatial Resource Allocation Problems | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_1771](cases/PH2_1771.md) | Consistency of Augmentation Graph and Network Approximability in Contrastive Learning | JMLR 2026 | gap in the proof | high |
| [PH2_1782](cases/PH2_1782.md) | On the Convergence of Stochastic Smoothed Multi-Level Compositional Gradient Descent Ascent | NeurIPS 2025 | counterexample, repairable | medium |
| [PH2_1825](cases/PH2_1825.md) | Utility Boundary of Dataset Distillation: Scaling and Coverage Laws | ICML 2026 | gap in the proof | high |
| [PH2_1885](cases/PH2_1885.md) | Provably Efficient RL under Episode-Wise Safety in Constrained MDPs with Linear Function Approximation | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_1886](cases/PH2_1886.md) | Pure and Strong Nash Equilibrium Computation in Compactly Representable Aggregate Games | UAI 2025 | counterexample, repairable | medium |
| [PH2_2202](cases/PH2_2202.md) | Data- and Variance-dependent Regret Bounds for Online Tabular MDPs | ICML 2026 | gap in the proof | medium |
| [PH2_2220](cases/PH2_2220.md) | Adversarial generalization of unfolding (model-based) networks | NeurIPS 2025 | gap in the proof | medium |
| [PH2_2223](cases/PH2_2223.md) | Adversarial Training in High-Dimensional Regression: Generated Data and Neural Networks | AISTATS 2025 | gap in the proof | high |
| [PH2_2232](cases/PH2_2232.md) | Generalization Bounds for Kolmogorov-Arnold Networks (KANs) and Enhanced KANs with Lower Lipschitz Complexity | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_2326](cases/PH2_2326.md) | ENSUR: Equitable and Statistically Unbiased Recommendation | ICML 2025 | counterexample, repairable | high |
| [PH2_2438](cases/PH2_2438.md) | Gradient Regularized Natural Gradients | AISTATS 2026 | counterexample, repairable | high |
| [PH2_2474](cases/PH2_2474.md) | Estimating Hitting Times Locally at Scale | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_2478](cases/PH2_2478.md) | FedCCA: Federated Canonical Correlation Analysis | AISTATS 2026 | counterexample, repairable | high |
| [PH2_2479](cases/PH2_2479.md) | TRACE: Trajectory Recovery for Continuous Mechanism Evolution in Causal Representation Learning | ICML 2026 | gap in the proof | medium |
| [PH2_2697](cases/PH2_2697.md) | Robust Offline Policy Learning with Observational Data from Multiple Sources | AISTATS 2025 | counterexample, repairable | high |
| [PH2_2707](cases/PH2_2707.md) | Computational Intractability of Strategizing against Online Learners | COLT 2025 | gap in the proof | high |
| [PH2_2800](cases/PH2_2800.md) | Optimization for Neural Operators can Benefit from Width | ICML 2025 | gap in the proof | medium |
| [PH2_2818](cases/PH2_2818.md) | MIRO: MultI-Reward cOnditioned pretraining improves T2I quality and efficiency | ICML 2026 | counterexample, repairable | medium |
| [PH2_2822](cases/PH2_2822.md) | DualCOIL: Offline Imitation Learning from Contrasting Demonstrations | ICML 2026 | counterexample, repairable | high |
| [PH2_2987](cases/PH2_2987.md) | Structure-Aware Spectral Sparsification via Uniform Edge Sampling | NeurIPS 2025 | counterexample, repairable | medium |
| [PH2_3110](cases/PH2_3110.md) | An Improved Algorithm for Adversarial Linear Contextual Bandits via Reduction | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_3153](cases/PH2_3153.md) | One-Pass Feature Evolvable Learning with Theoretical Guarantees | ICML 2025 | counterexample, repairable | high |
| [PH2_3273](cases/PH2_3273.md) | Composing Linear Layers from Irreducibles | NeurIPS 2025 | counterexample, repairable | medium |
| [PH2_3505](cases/PH2_3505.md) | Noisy SIGNSGD Is More Differentially Private Than You (Might) Think | ICML 2025 | counterexample, repairable | medium |
| [PH2_3762](cases/PH2_3762.md) | A Direct Second-Order Method for Solving Two-Player Zero-Sum Games | ICML 2026 | gap in the proof | high |
| [PH2_3949](cases/PH2_3949.md) | Efficient Bisection Projection to Ensure Neural-Network Solution Feasibility for Optimization over General Set | ICML 2025 | counterexample, repairable | high |
| [PH2_3997](cases/PH2_3997.md) | Harmful Overfitting in Sobolev Spaces | ICML 2026 | counterexample, repairable | high |
| [PH2_4025](cases/PH2_4025.md) | Extrapolation-Aware Nonparametric Statistical Inference | JMLR 2026 | counterexample, repairable | medium |
| [PH2_4027](cases/PH2_4027.md) | CUPS: Improving Human Pose-Shape Estimators with Conformalized Deep Uncertainty | ICML 2025 | counterexample, repairable | medium |
| [PH2_4179](cases/PH2_4179.md) | Diversity By Design: Leveraging Distribution Matching for Offline Model-Based Optimization | ICML 2025 | counterexample, repairable | medium |
| [PH2_4319](cases/PH2_4319.md) | Formalizing Learning from Language Feedback with Provable Guarantees | ICML 2026 | counterexample, repairable | medium |
| [PH2_4484](cases/PH2_4484.md) | Approximation Rates for Schrödinger Bridge Potentials via Fixed-Point ERM | UAI 2026 | gap in the proof | high |
| [PH2_4584](cases/PH2_4584.md) | High-order Interactions Modeling for Interpretable Multi-Agent Q-Learning | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_4647](cases/PH2_4647.md) | Zeroth-Order Non-Log-Concave Sampling with Variance Reduction and Applications to Inverse Problems | ICML 2026 | counterexample, repairable | medium |
| [PH2_4707](cases/PH2_4707.md) | Learning Partial Concept Classes and Universal Rates Under Massart Noise | ICML 2026 | counterexample, repairable | medium |
| [PH2_4905](cases/PH2_4905.md) | Mind the Gap: a Spectral Analysis of Rank Collapse and Signal Propagation in Attention Layers | ICML 2025 | counterexample, repairable | medium |
| [PH2_5154](cases/PH2_5154.md) | Calm Composite Losses: Being Improper Yet Proper Composite | AISTATS 2025 | counterexample, repairable | medium |
| [PH2_5280](cases/PH2_5280.md) | HiPoNet: A Multi-View Simplicial Complex Network for High Dimensional Point-Cloud and Single-Cell data | NeurIPS 2025 | counterexample, repairable | medium |
| [PH2_5518](cases/PH2_5518.md) | A Square Peg in a Square Hole: Meta-Expert for Long-Tailed Semi-Supervised Learning | ICML 2025 | gap in the proof | high |
| [PH2_5772](cases/PH2_5772.md) | Near-Optimal Dropout-Robust Sortiton | AISTATS 2026 | counterexample, repairable | high |
| [PH2_5900](cases/PH2_5900.md) | Accelerating Constrained Sampling: A Large Deviations Approach | JMLR 2026 | counterexample, repairable | high |
| [PH2_5954](cases/PH2_5954.md) | Reinforcement Learning for Infinite-Dimensional Systems | JMLR 2025 | counterexample, repairable | medium |
| [PH2_6077](cases/PH2_6077.md) | Optimal Survey Design for Private Mean Estimation | ICML 2025 | counterexample, repairable | high |
| [PH2_6143](cases/PH2_6143.md) | Dynamics-Aligned Latent Imagination in Contextual World Models for Zero-Shot Generalization | NeurIPS 2025 | gap in the proof | high |
| [PH2_6190](cases/PH2_6190.md) | Hyperbolic Belief Propagation | UAI 2026 | counterexample, repairable | high |
| [PH2_6251](cases/PH2_6251.md) | Measuring Representational Shifts in Continual Learning: A Linear Transformation Perspective | ICML 2025 | counterexample, repairable | medium |
| [PH2_6284](cases/PH2_6284.md) | Reparameterizing Hybrid Markov Logic Networks to handle Covariate-Shift in Representations | UAI 2025 | counterexample, repairable | high |
| [PH2_6286](cases/PH2_6286.md) | Merge to Remember: Sharpness-Aware Isotropic Merging for Continual Learning | ICML 2026 | counterexample, repairable | medium |
| [PH2_6303](cases/PH2_6303.md) | A Geometry-Aware Metric for Mode Collapse in Time Series Generative Models | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_6340](cases/PH2_6340.md) | Balancing Model Efficiency and Performance: Adaptive Pruner for Long-tailed Data | ICML 2025 | counterexample, repairable | medium |
| [PH2_6418](cases/PH2_6418.md) | HDFlow: Hierarchical Diffusion-Flow Planning for Long-horizon Tasks | ICML 2026 | counterexample, repairable | high |
| [PH2_6524](cases/PH2_6524.md) | CARE: Class-Adaptive Expert Consensus for Reliable Learning with Long-Tailed Noisy Labels | ICML 2026 | counterexample, repairable | high |
| [PH2_6543](cases/PH2_6543.md) | Learning Chern Numbers of Multiband Topological Insulators with Gauge Equivariant Neural Networks | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_6563](cases/PH2_6563.md) | AF-UMC: An Alignment-Free Fusion Framework for Unaligned Multi-View Clustering | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_6664](cases/PH2_6664.md) | Geometric Median (GM) Matching for Robust k-Subset Selection from Noisy Data | ICML 2025 | counterexample, repairable | high |
| [PH2_6776](cases/PH2_6776.md) | Flexible, Efficient, and Stable Adversarial Attacks on Machine Unlearning | ICML 2025 | counterexample, repairable | medium |
| [PH2_6780](cases/PH2_6780.md) | GAMMA: Gated Multi-hop Message Passing for Homophily-Agnostic Node Representation in GNNs | NeurIPS 2025 | counterexample, repairable | high |
| [PH2_6844](cases/PH2_6844.md) | Root Cause Analysis of Failures from Partial Causal Structures | UAI 2025 | gap in the proof | medium |
| [PH2_6868](cases/PH2_6868.md) | HYGMA: Hypergraph Coordination Networks with Dynamic Grouping for Multi-Agent Reinforcement Learning | ICML 2025 | counterexample, repairable | medium |
| [PH2_6889](cases/PH2_6889.md) | The Perception–Physics Paradox: Probing Scientific Alignment with TC-Bench | ICML 2026 | counterexample, repairable | medium |
| [PH2_6951](cases/PH2_6951.md) | AdaS: Adaptive Gradient Descent for Spiking Transformers | ICML 2026 | counterexample, repairable | medium |
| [PH2_7050](cases/PH2_7050.md) | Decoupled SGDA for Games with Intermittent Strategy Communication | ICML 2025 | counterexample, repairable | high |
| [PH2_7171](cases/PH2_7171.md) | Volume-Aware Distance for Robust Similarity Learning | ICML 2025 | counterexample, repairable | medium |
| [PH2_7222](cases/PH2_7222.md) | Active Feature Acquisition for Personalised Treatment Assignment | AISTATS 2025 | counterexample, repairable | high |
| [PH2_7224](cases/PH2_7224.md) | Connectivity Oracle Under Vertex Failures by Shortcutting Unbreakable Decomposition | ICALP 2026 | counterexample, repairable | high |
| [PH2_7233](cases/PH2_7233.md) | Towards Rule-Based Knowledge Sharing in Federated Learning | ICML 2026 | counterexample, repairable | high |
| [PH2_8611](cases/PH2_8611.md) | SCOUT: Cyclic Causal Discovery Under Soft Interventions with Unknown Targets | ICML 2026 | gap in the proof | high |
| [PH2_8701](cases/PH2_8701.md) | Gradient Aligned Regression via Pairwise Losses | ICML 2025 | counterexample, repairable | medium |
| [PH2_8808](cases/PH2_8808.md) | Implicit Learning for Reasoning in First-Order Probabilistic Logic | UAI 2026 | counterexample, repairable | high |
| [PH2_9068](cases/PH2_9068.md) | SGD Jittering: A Training Strategy for Robust and Accurate Model-Based Architectures | ICML 2025 | counterexample, repairable | medium |
| [PH2_9075](cases/PH2_9075.md) | GPEN: Global Position Encoding Network for Enhanced Subgraph Representation Learning | ICML 2025 | counterexample, repairable | medium |
| [PH2_9216](cases/PH2_9216.md) | Conditional Clifford-Steerable CNNs for PDE Modeling | ICML 2026 | counterexample, repairable | high |
| [PH2_9645](cases/PH2_9645.md) | Non-Parametric Optimization for Scalable Learning in Stochastic Decision Problems | ICML 2026 | counterexample, repairable | high |
| [PH2_9880](cases/PH2_9880.md) | Learning to Watch: Active Video Anomaly Understanding via Interleaved Policy Optimization | ICML 2026 | counterexample, repairable | high |
| [PH2_9938](cases/PH2_9938.md) | PID-Controlled Constrained RL for Hub-based Joint Pricing, Dispatching, and Routing with Service Guarantees | IJCAI 2026 | gap in the proof | medium |
| [PH3_10352](cases/PH3_10352.md) | On metacyclic p-group codes | DM 2026 | counterexample, repairable | medium |

## License

The records and scripts are under the [MIT License](LICENSE). Text quoted from the papers (theorem statements and excerpts) is not covered by this license; its rights remain with the authors and publishers of the papers.
