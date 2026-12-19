# Do the peanut leaf records establish adult imprinting?

**Rusty Williams McMurray · Six Adams · Independent analysis of [Claude Conjectures #232](https://conjectures.claude.com/genome-gazing/232)**  
Genome Gazing, Chapter V, Conjecture XXXI · Catalog v1 · December 17, 2026

**The records support a question about early leaves. Persistence in adult plants remains open.** The [YH record](https://www.ncbi.nlm.nih.gov/biosample/SAMN35579334) describes a seedling. The [Tifrunner leaf](https://www.ncbi.nlm.nih.gov/biosample/SAMN44698469) is from time point 1, which the [source study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13147162/) identifies as the first leaf on the main stem. The three separate hybrid records give no usable age.

[Read the evidence and derivation](evidence.md) · [Inspect source records](input/provenance.csv) · [See the search comparison](workbench/README.md) · [Verify offline](#verify-offline)

## What depends on the presumed seed parent?

A test counts as strongly paternal or maternal when more than 90% of the reads favor that presumed copy. The two pooled thresholds in Figure 4a require a strongly paternal result in at least 40% of tests and at least five times as many strongly paternal results as strongly maternal ones.

| Parent assignments reversed | Strongly paternal | Strongly maternal | Neither | Both thresholds |
|---|---:|---:|---:|---|
| Neither | 20 | 1 | 2 | Pass |
| YH | 14 | 7 | 2 | Fail |
| Tifrunner | 7 | 14 | 2 | Fail |
| Both | 1 | 20 | 2 | Fail |

Reversing the Tifrunner assignment changes the majority. Both original assignments are necessary to clear the fivefold threshold. Counting each gene only once preserves this pass pattern. These hypothetical reversals test sensitivity. We have no evidence that a parent label was entered incorrectly.

## What survives a reversal?

One copy dominates in 21 of 23 selected tests and 8 of 85 controls, whichever parent it came from. Giving each plant equal weight leaves a gap of at least **35.83 percentage points** across every allocation with controls in both plants. The bound follows from counting all 1,872 possible splits of the control categories and can also be derived analytically. The selection of apparent crosses used one-sided expression, which limits generalization.

**Open questions for the catalog authors**  
Which record links an independently established seed parent to an adult sample? What eligibility rules and gene identifiers connect the two shared genes implied by panel 4a to the eight paired genes in panel 4b?

## How the six Adams did

The workbench explored possible control allocations. The six sharing earlier results visited more distinct combinations per run on average than the other four conditions. They reached the largest possible control rate in **159 of 192** runs. Random private paths reached it in **174 of 192**. The exact calculation establishes the bound independently of these searches. Each run reuses the same input counts.

## Verify offline

Run from the repository root with Python 3.12 and the standard library. Leave assertions enabled.

```sh
python3 -I -B verify.py
```

This regenerates the seven numerical outputs in a temporary directory, checks all 7,488 combinations of control allocations and parent labels, tests alternative choices for repeated genes, and recomputes the workbench summary from 960 team result sets.

- `python3 -I -B recount.py` checks the stored results independently, without importing the generator.
- `python3 -I -B exact.py review` writes a fresh copy of the seven numerical outputs to a local review folder.
- `sha256sum --check SHA256SUMS` checks the released files on systems with GNU coreutils.

The catalog counts and study identifiers are supplied as [inputs](input/counts.json) from the original v1 analysis. The offline checks establish internal consistency. They do not retrieve or authenticate external sources, reprocess raw reads or regenerate private learner trajectories. The search budget uses the input field `steps`. The arithmetic ignores that field.

[Summary](results/summary.json) · [Parent totals](results/parents.csv) · [All combinations](results/allocations.csv) · [Missing groups](results/empty_plant.csv) · [Largest control rates](results/max_control.csv) · [Repeated genes](results/deduplication.csv) · [Panel overlap](results/panels.csv)

## Attribution

Rusty Williams McMurray directed the Six Adams analysis. ChatGPT assisted with source review, implementation, computations and writing. Anthropic originated the conjecture and the reported expression analysis. This independent project carries no implied endorsement. See [citation details](CITATION.cff).
