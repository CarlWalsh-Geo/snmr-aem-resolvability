Figures and the numbers behind them live in `../figures`: one script per figure
(`figNN_<slug>.jl`, sharing `figstyle.jl`) and `captions.md` for the captions.

**What a clone does not have.** The rendered PNGs and every `numbers*.csv` are
build products and are git-ignored (`.gitignore`: `figures/*.png`,
`figures/numbers*.csv`); they exist beside the scripts in the maintainer's
working copy and nowhere in this repository. Rebuild them by running the figure
scripts against the Stage outputs, or ask the authors for the set of record,
tagged `paper-snapshot-20261124`.

**The band edges have moved since the figures were drawn.** The captions quote
gate edges from the two-pass `:cond` gate of November 2026. Nine gate nodes were
later found priced on one λ² rung of four (2 Dec 2026), and the gate itself was
replaced by a single-pass `:uniform` gate on 4 Dec 2026; the measured bands are
tabulated in `../docs/GATE.md`. Figures 7 and S8 and the Stage 4 rows of
`numbers.csv` are not current, and no figure has been redrawn.

The manuscript itself is not in this repository.
