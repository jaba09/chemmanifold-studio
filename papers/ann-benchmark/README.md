# Paper 10: pre-registered benchmark of ANN families for ARC22 chemistry (draft v0, 13 Dec 2026)

- `ann_benchmark.tex` + `refs.bib` (elsarticle, target Combustion and Flame), compiled `ann_benchmark.pdf`.
- Data: `results/annbench/{s1,s3,s4}` and `docs/experiments/LOG.md` section ANNBENCH (pre-registration 6824cb4,
  S4 verdicts 5434177, S5 pre-registration 725fe57).
- Figures: `python make_figs.py ../../results/annbench figs` (S4 numbers copied from `s4/summary.md`).
- Section 6 = S5 long legs (Case B 10 ms, Case A 25 ms, ResNet-FiLM vs MoE), from results/annbench/s5/summary.md (a20cef3).
- Section 9 = S11, one ResNet-FiLM per species, from results/annbench/s11/summary.md.
- Red `[TODO]` = before submission. Build: `pdflatex; bibtex; pdflatex; pdflatex`.
