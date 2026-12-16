# Making Confidence Comparable Across Tools

*This is the core methodological contribution of this project. The full
methodology is in METHODS.md; this page focuses on just this one point,
since it is the piece most likely to be scrutinized by reviewers.*

## The problem

Five annotation tools are combined by vote. Each reports "confidence,"
but these numbers are not the same kind of quantity:

| Tool | Native output | What it actually measures |
|---|---|---|
| CellTypist | Classifier probability (0-1) | How likely this specific label is |
| scANVI | Posterior probability (0-1) | How likely this specific label is |
| SingleR | Correlation score (~0-1) | How similar this cell is to a reference profile |
| scType | Raw enrichment sum (unbounded, can exceed 20) | How strongly marker genes match |
| SCINA | EM posterior probability (0-1) | How likely this specific label is |

Naively averaging or voting with these numbers treats a SingleR score of
0.7 as equivalent to a CellTypist score of 0.7, when they answer
different questions and live on different scales.

## What we tried first, and why it failed

**A fixed threshold** (e.g., "low confidence below 0.5") is unfair:
SingleR's scores on this data rarely exceed ~0.78 regardless of true
certainty, while scANVI rarely falls below ~0.94. A single cutoff flags
SingleR as perpetually uncertain and scANVI as perpetually certain,
independent of the actual data.

**Min-max normalization per tool** distorts in both directions:
compressing SingleR's narrow native range barely differentiates clusters,
while stretching scANVI's narrow high range manufactures uncertainty
that isn't really there.

## The fix: cluster purity

Instead of using each tool's native confidence number, we measure
something every tool can express identically:

> **For method *m* and cluster *c*: what fraction of the cluster's cells
> does *m* itself agree are the same label?**

```
purity(m, c) = (cells where m's label == m's own majority label for c)
               / (total cells m labeled in c)
```

This never touches the native probability, correlation, or enrichment
value - it only asks whether the tool is internally consistent within a
cluster. That question is answerable the same way regardless of what the
tool's raw output looks like, so **0.9 purity means the same thing for
every tool**.

Each tool's vote weight for a cell is then `trust_weight × purity(m,
cluster)`, and the consensus label is the weighted plurality.

## Known limitation

Purity measures *internal self-consistency*, not *correctness* - a tool
could in principle be confidently and consistently wrong across an
entire cluster and still score high purity. This is why external
validation against independent published ground truth (see
METHODS.md Section 8.2 - 90.1% agreement on GSE166504) matters: it is
the check that purity alone cannot provide.
