# sta426_truth

Omnibenchmark **truth** module for the STA426 replicate benchmark.

Builds the reference DE set of a dataset from all its replicates. DESeq2, edgeR,
limma-voom and Wilcoxon are each run on the full data, and a gene is called DE when
**at least 3 of the 4** report BH-adjusted p < 0.05. A consensus avoids favouring the
one tool that would otherwise define the truth. No fold-change cutoff is applied.

## Interface

```
run.R --data.counts counts.tsv.gz --data.coldata coldata.tsv \
      --output_dir DIR --name ID [--output truth.table=PATH]
```

The output is `truth.tsv` (tab-separated), with every input gene in input order:

| Column | Description |
|---|---|
| `gene` | gene identifier |
| `is_DE` | `TRUE` if at least 3 methods have padj < 0.05, else `FALSE` |
| `logFC` | median log2 fold change (case / control) over the methods that report one |
| `padj` | third-smallest of the 4 adjusted p-values; `NA` if fewer than 3 methods tested the gene |
| `n_called` | number of methods with padj < 0.05 |

`padj < x` holds exactly when at least 3 methods have padj < x, so the reference can
be re-thresholded without rerunning this module. Genes that too few methods tested
are `FALSE` in `is_DE`; use `is.na(padj)` to tell them apart.

## Keep in step with sta426_de

The four method functions in `run.R` use the same settings as the entrypoints of
`sta426_de`. If a method changes there, change it here too.

## Environment

R with `DESeq2`, `edgeR`, `limma` and `optparse` >= 1.8.2 (`envs/r_de.yaml` in the
benchmark repository).
