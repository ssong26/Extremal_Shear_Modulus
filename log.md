# Work log

Times in UTC. Entries refer to the versions of that time.

## 2026-12-29 07:59 to 2026-12-30 18:03: First version
- Done by: Gemini Neon Medium, used through Antigravity; two rounds of review by Gemini Neon.
- Result: 7/5 ≤ M ≤ 1493/1064 − 1.0026e-6. The lower bound mixes rotated copies of a sequential laminate with three orthogonal normals. The upper bound uses a trial field and a mixed determinant of Hessians.
- Without success: optimised periodic inclusions on grids, and translations added to the Hashin-Shtrikman bound.

## 2026-12-30 21:17 to 21:41: Better lower bounds
- Done by: Claude Opus 5.6. Checked the first version; the constant in one estimate had been attributed to the wrong paper. Laminates of already mixed materials gave M ≥ 1.401378. The limit of infinitely many thin layers then gave M ≥ 1.4016272, with a certificate in rational arithmetic. Checked by Claude in a separate session.

## 2026-12-30 21:41 to 21:52: Better upper bound
- Done by: Claude Opus 5.6. Positivity of the field W in the soft phase and a null Lagrangian gave M ≤ 3557/2536. Checked by Claude in a separate session.

## 2026-12-30 21:55 to 22:02: Attempts to close the gap
- Done by: Claude Opus 5.6. No success. Ten auxiliary fields in a semidefinite program gave no better upper bound, and 60 other inserted materials gave no better lower bound (`experiments/`).

## 2026-12-30 22:08 to 22:21: Paper, first and second draft
- Done by: Claude Opus 5.6. The pointwise inequality was rewritten as a sum of squares. The review in a separate session found no mathematical error; the description of earlier work was corrected.

## 2026-12-30 22:38 to 22:51: Third draft
- `audit/gemini_review.md`: review of the second draft by Gemini Neon. No error in the theorem. Three small gaps were closed, and a lemma was replaced by a shorter argument that it proposed.
- A check by Claude in a separate session found that two end cases were missing in Section 5.1; added.

## 2026-12-30 23:08 to 23:16: Fourth draft
- `audit/codex_review.md`: review of the third draft by Codex (OpenAI, GPT-6.3 Astra Light). No error in the two bounds. A wrong description of three directions, a limit that need not exist, and statements without a needed condition were corrected.
- The changes were checked by Claude in a separate session. Programs for the tensor equations and for the parameter eta were added to `experiments/`.

## 2026-12-30 23:15 to 23:21: A comment with a better upper bound, fifth draft
- The author pointed out a comment by u9lyfish on Physics Commons issue 15537, posted at 22:31. It contains the bound 3557/2536, improves it to 319577/227848, and gives a lower bound of about 1.40113.
- Claude Opus 5.6 went through the argument for the upper bound and found it correct. `checks/verify_comment_bound.py` checks its identities. The lower bound of the comment was not checked.
- The paper now cites the comment and attributes the better upper bound to it. The theorem is unchanged.
- Claude in a separate session proved the improved upper bound again from a summary of the argument, and checked the new passages of the paper. No error found; two wordings were made more precise.
