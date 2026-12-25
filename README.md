# Static charged black holes that branch off the round ones at the onset of instability

**Arhan Canli** (Quantavane). Preprint, version 1.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## What was known
- R. A. Konoplya and A. Zhidenko ([arXiv:0809.2822](https://arxiv.org/abs/0809.2822)) discovered that static charged black holes with a positive cosmological constant are unstable in D ≥ 7 dimensions if the charge is large. At the threshold they found a static deformation with l = 2.
- K. Tanabe ([arXiv:1511.06059](https://arxiv.org/abs/1511.06059)) constructed static solutions there that are not round, at leading order in 1/D. P.-C. Li, C.-Y. Zhang and B. Chen ([arXiv:1909.02685](https://arxiv.org/abs/1909.02685)) followed the evolution at large D and called these solutions lumpy black holes.
- When the two horizons come close to each other, the problem becomes one of warped products of de Sitter space with a sphere. There S. Kinoshita ([arXiv:0710.0707](https://arxiv.org/abs/0710.0707)) found a branch of deformed solutions numerically, and S. Kinoshita and S. Mukohyama ([arXiv:0903.4782](https://arxiv.org/abs/0903.4782)) compared the entropies, both for a four-dimensional de Sitter space.
- Static black holes with a positive cosmological constant need not be round: the sphere can be replaced by any other Einstein metric with the same constant. G. W. Gibbons, S. A. Hartnoll and C. N. Pope ([arXiv:hep-th/0208031](https://arxiv.org/abs/hep-th/0208031)) used this for D = 7 to 11 with the topology of a sphere. Those black holes are not close to the round one.

## Results
Einstein–Maxwell theory, Λ > 0, D ≥ 7, the region between the event horizon r_h and the cosmological horizon r_c. Q₂ is the critical charge: for a given ratio r_h/r_c the round black hole has a growing mode if and only if its charge is larger than Q₂.

**Theorem 1 (the branch).** For every ratio r_h/r_c and every p with 1 ≤ p ≤ (D−1)/2, a family of static charged black holes with the symmetry O(p) × O(D−1−p) and the same Λ passes through the round black hole with the charge Q₂. Its other members are not spherically symmetric. For D = 6 the same holds for the ratios for which Q₂ exists.

**Theorem 2 (both sides).** For p < (D−1)/2 and all ratios outside a discrete set, which is the same for all p and contains no ratio near 1, these black holes exist for charges above and below the critical one. For p = (D−1)/2 the side is open.

**Theorem 3 (areas).** For the same p and ratios, compare such a black hole near the critical one with the round one that has the same Λ, the same charge and the same area of the event horizon. Its cosmological horizon is larger if the round black hole is unstable, and smaller if it is not. The difference is of third order in the deformation.

**Theorem 4 (no others).** For the same ratios, every static electric solution close enough to the critical black hole is a round one or one of those of Theorem 1.

The paper also explains why several charges with a static l = 2 deformation do not contradict "exactly one critical charge", and why the uniqueness theorems that we know are not contradicted.

## What is not shown
- Whether the new black holes are stable.
- What an unstable round black hole evolves to. There is no statement that nature prefers the new black holes; a larger area is a comparison of two solutions.
- How large the deformation may be. No bound is computed.
- The side and the areas for D = 6, and anything for D ≤ 5, where there is no critical charge.
- The proofs use three earlier preprints of the author, on the [critical charge](https://github.com/arhancanli/quantavane-charged-black-hole-stability), on the [order of the harmonics](https://github.com/arhancanli/quantavane-l2-decides-charged-black-holes) and on [rotating black holes](https://github.com/arhancanli/quantavane-rotating-black-holes-every-dimension). The second one is computer-assisted for D ≥ 8. Without it Theorems 1 to 3 hold for all ratios outside a discrete set.

## Programs
See [`programs/README.md`](programs/README.md); `./run_and_check.sh` runs everything in a few minutes. The proofs in the paper do not use a computer. One program tests formulas in exact arithmetic, the others compute the critical charges, the direction of the branch and, in the limit r_h → r_c, the non-linear solutions in floating point.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. Artificial intelligence was used for assistance. The author takes responsibility for the content. Contact: arhan@quantavane.com

Text: CC BY 4.0 (`LICENSE`). Programs: MIT License (`LICENSE-CODE`).
