# Bounds on the largest shear modulus of isotropic two-phase composites with minimal bulk modulus

[![Verify](https://github.com/ssong26/Extremal_Shear_Modulus/actions/workflows/verify.yml/badge.svg)](https://github.com/ssong26/Extremal_Shear_Modulus/actions/workflows/verify.yml)

Siyuan Song. Paper: [`paper/shear_bounds.pdf`](paper/shear_bounds.pdf), source [`paper/shear_bounds.tex`](paper/shear_bounds.tex).
Problem: [Physics Commons PC-91062](https://openrsi.foundation/openrsi-physics/commons/p/PC-091062/), proposed by X. Zhang and Z. Cui.

## Result

Two isotropic elastic phases with bulk and shear moduli (1,1) and (2,2) are mixed in equal volume fractions in three dimensions. Let M be the largest shear modulus of an isotropic composite whose bulk modulus has the smallest possible value 24/17 (in the closure of all effective tensors).

**Theorem.** 1177097769467/839808000000 ≤ M ≤ 3557/2536, that is

    1.4016272 ≤ M ≤ 1.4026026.

The lower bound comes from an explicit limit of hierarchical laminates. The upper bound combines a one-sided bound on the Hessian of the potential in the soft phase, null Lagrangians, and a pointwise inequality written as a sum of squares.

The upper bound is not the best known one. [A comment by u9lyfish on Physics Commons issue 15537](https://github.com/OpenRSI-Foundation/physics-commons/issues/15537#issuecomment-8236693658), posted on 30 December 2026 at 22:31 UTC, obtains the same bound 3557/2536 in essentially the same way and improves it to 319577/227848 ≈ 1.4025886. According to the work log, our bounds were found earlier on the same day, without knowledge of the comment. The improved upper bound is due to u9lyfish. With the lower bound proved here it gives

    1.4016272 ≤ M ≤ 1.4025886.

The exact value of M is not determined. It is not known whether either bound is attained. Other moduli and volume fractions are not treated.

## Contents

| Folder | Content |
|---|---|
| `paper/` | the paper |
| `checks/` | `verify_lower.py`, `verify_upper.py`: exact computations that belong to the proof; `verify_comment_bound.py`: identities behind the better upper bound of u9lyfish (Remark 4.4) |
| `experiments/` | floating-point experiments of Section 6.2; not part of the proof |
| `outputs/` | outputs of all programs |
| `audit/`, `log.md` | reports of two AI reviews and work log; they refer to earlier versions of the paper |

## Reproduce

    pip install -r requirements.txt
    sh run_checks.sh              # exact checks, less than a minute
    sh run_experiments.sh         # experiments, about five minutes; needs requirements-experiments.txt

## AI use and review status

The author chose the problem and wrote the prompts. The mathematics, the programs and the text were produced by AI systems. An earlier version with weaker bounds was produced with Gemini Neon Medium (used through Antigravity) and reviewed by Gemini Neon. The present bounds, the programs, the literature search and the text were produced by Claude Opus 5.6. Claude in a separate session, Gemini Neon and Codex (OpenAI, GPT-6.3 Astra Light) reviewed drafts; the comparison with the comment by u9lyfish was added by Claude after these reviews and checked by Claude in a separate session. Gemini Neon also proposed a short argument that is used in the proof of Proposition 5.2. The author has not checked the proofs, the programs or the text of this version. The full statement is in the paper. The paper has not been peer reviewed. The author takes responsibility for the content.

## Licence

Code (`checks/`, `experiments/`, scripts): Apache-2.0, see [`LICENSE`](LICENSE). Paper and outputs: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
