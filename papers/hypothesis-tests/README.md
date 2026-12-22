# Paper 11: pre-registered hypothesis tests of a neural chemistry surrogate in coupled flames (draft v0, 22 Dec 2026)

- `hypothesis_tests.tex` + `refs.bib` (elsarticle, target Combustion and Flame), compiled `hypothesis_tests.pdf` (19 p).
- Covers E0-E12 of docs/experiments/LOG.md (branch claude/project-thread-aow9v4): s_k sensitivity, E0/E1 retrospective
  and bench, H9, E2/E2f scatter, E6/E6b NOx, E8/E10/E10b data, E9 long runs, E11/E11b architecture mixing, E12 rollout loss.
- Figures: `python scripts/make_figs.py` (numbers copied from results/*, cited in the script header).
- Red `[TODO]` = before submission (authors, ARC22/burner citations, cross-citation of paper 10, repository DOI).
- Build: `pdflatex; bibtex; pdflatex; pdflatex`.
