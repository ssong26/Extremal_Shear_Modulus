# AI reviews

Two reports by AI systems, in Chinese, as received. They are not peer review. They refer to earlier drafts, so some numbers of lemmas and equations differ from the final paper. Numbers in the reports were not all recomputed, and the programs of the reviewers are not included.

| File | Reviewer | Draft | Outcome |
|---|---|---|---|
| `gemini_review.md` | Gemini Neon (Google) | second | No error in the theorem. Three small gaps (continuity in the volume fraction, an unstated smallness condition in a lemma, the word "measurable"), all closed. It proposed the shorter argument now used in stage 3 of Proposition 5.2. |
| `codex_review.md` | Codex (OpenAI, GPT-6.3 Astra Light) | third | No error in the two bounds. Three wrong or incomplete statements (the directions in stage 2, a limit before (4.11), a missing condition in the introduction and in Remark 5.3), all corrected. |

Two statements in `gemini_review.md` are not correct and do not concern the paper: coated spheres attain the bound for the bulk modulus but not the one for the shear modulus (item 1.1), and for general volume fractions W should be (f1/3) I − R (item 5.2).

The Codex report calls its model "OpenAI GPT-6" and says that no finer version was shown in the session. The model name in the table was given by the author.
