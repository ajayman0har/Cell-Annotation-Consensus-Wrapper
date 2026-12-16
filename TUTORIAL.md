# Tutorial: Running the Pipeline End-to-End

This walks through running the full consensus pipeline on a small,
real test dataset included in this repo (`tutorial_data/tutorial_test_data.h5ad`)
- 307 cells, stratified across 3 disease conditions (Healthy, Acute CCl4
injury, Chronic CCl4 fibrosis) and 12 clusters from a mouse liver
fibrosis dataset (Dobie et al., GSE137720). Small enough to run in a few
minutes, including scANVI's training step.

## 1. Install

```bash
pip install -r requirements.txt
```

You'll also need R with the packages listed in `docker/install_r_packages.R`
(or use the Docker image - see `Dockerfile`).

## 2. Run the pipeline

```bash
python pipeline.py --input tutorial_data/tutorial_test_data.h5ad --output tutorial_data/tutorial_output.h5ad
```

## 3. What to expect

All 5 methods will run fresh (no cached columns exist yet for this file).
scANVI's training step is the slowest part - with only 307 cells this
should take under a minute, far faster than on a full dataset.

**One expected, intentional failure worth noting**: SCINA will likely
fail and be excluded, printing a warning like:

```
WARNING: [scina_label] failed and will be EXCLUDED from this run: ...
```

This is not a bug - this specific dataset was captured on a restricted
gene panel (15,021 genes, likely filtered to highly-variable genes
during an earlier processing step) that happens to exclude several of
SCINA's marker genes (e.g. `Clec4f`, `Cd3e`, `Ccr2`). The pipeline is
*designed* to handle a single method's failure gracefully and continue
with the rest - this run demonstrates that behavior directly rather than
crashing entirely, which is what happened before this handling was added
(see pipeline.py's try/except around each method's execution).

You should see a final consensus summary resembling:

```
-- Consensus label distribution --
consensus_label
<some cell type>    <count>
...

-- Consensus score summary --
count    307.000000
mean     <some value>
...
```

Given this dataset's cell-sorting protocol (FACS-enriched for
mesenchymal/stellate cells), expect the consensus to be heavily weighted
toward **Fibroblast/Stromal** - this is the correct, expected result for
this specific dataset, not an error. See `CONFIDENCE_COMPARABILITY.md`
and `METHODS.md` for why different datasets can legitimately produce very
different cell-type distributions depending on how they were collected.

## 4. Next steps

- Try `--methods ct_label,scanvi_label,singler_label` to run only a
  subset of methods (see README.md's "Using a subset of methods" section).
- Run `figures/combination_search.py` on your own data to see which
  method combinations actually find real disagreement vs. trivial
  agreement (see `figures/combination_justification_figure.py`).
- For a full-scale example (not just the tutorial subset), see the
  Xiong (GSE129516) and GSE166504 analyses described in `METHODS.md`.
