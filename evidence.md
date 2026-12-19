# What the peanut records establish

**Source** · Anthropic, [Claude Conjectures, Genome Gazing #232](https://conjectures.claude.com/genome-gazing/232), Catalog I, Chapter V, Conjecture XXXI, v1, December 17, 2026. We examine whether the cultivated leaf observations establish persistence into adulthood and whether the presumed maternal allele is consistently the quieter copy. The catalog itself flags uncertainty about the seed parents. We checked the source records and computed how far the conclusions can change.

## 1. Which leaves were measured?

We followed the RNA run identifiers in supporting evidence 2 and 3 through NCBI’s Sequence Read Archive to BioSample. The [accession table](input/provenance.csv) links every run and specimen. The table records specimen metadata. It contains no RNA reads.

| Material | What the original record says | Inference |
|---|---|---|
| [Tifrunner leaf, T002](https://www.ncbi.nlm.nih.gov/biosample/SAMN44698469) | [SRR31669366](https://www.ncbi.nlm.nih.gov/sra/?term=SRR31669366) belongs to PRJNA1185251 and is labeled time point 1. | The study defines T1 as the first leaf appearing on the main stem. First bloom came at T3. |
| [Tifrunner shoot tip, T001](https://www.ncbi.nlm.nih.gov/biosample/SAMN44698534) | Same project, time point and collection date as the leaf. | A separate tissue record. These fields alone establish neither a second plant nor a second age. |
| [YH leaf, YH12h_3](https://www.ncbi.nlm.nih.gov/biosample/SAMN35579334) | [SRR24825380](https://www.ncbi.nlm.nih.gov/sra/SRX20590487) links to a leaf from a seedling. | The run name does not establish plant age or seed parent. |
| [Hybrid 1](https://www.ncbi.nlm.nih.gov/biosample/SAMN06658942), [2](https://www.ncbi.nlm.nih.gov/biosample/SAMN06658943), [3](https://www.ncbi.nlm.nih.gov/biosample/SAMN06658944) | All three records describe leaves. Each age field reads “not applicable.” | Plant age cannot be assigned from these records. The catalog treats the data as one hybrid comparison. |

For T1 see Cardon et al., [Gene Expression Patterns Regulating Peanut Reproductive Phenology](https://pmc.ncbi.nlm.nih.gov/articles/PMC13147162/), Figure 2 and sections 5.1–5.2. The authors link their data to PRJNA1185251 and describe different plants at different times. A later time point in the project does not document the later state of this particular outcross.

**Interpretation.** The two cultivated leaf records support expression beyond the seed, at early stages. They cannot by themselves demonstrate persistence into a later adult stage. This depends on how “adult” is used in the catalog. A non-seed tissue and a mature plant are different criteria. Neither cultivated leaf record names the seed parent of the suspected cross. We found no usable age for the separate hybrid in these three records. We have no evidence of incorrect labeling.

## 2. Does parent assignment change the result?

Panel 4a counts one test per eligible gene and plant. We use P and M when more than 90% of the reads favor the presumed paternal or maternal allele respectively. Everything else is grouped as other. The label reversals are hypothetical and have no assigned probabilities. They exchange P and M for a whole plant, including its controls, with the eligible rows fixed. They do not reselect the samples or change the reads.

| Label reversed | P | M | Other | P / 23 | P ≥ 5M | Both catalog thresholds |
|---|---:|---:|---:|---:|---|---|
| Neither | 20 | 1 | 2 | 87.0% | Yes | Pass |
| YH | 14 | 7 | 2 | 60.9% | No | Fail |
| Tifrunner | 7 | 14 | 2 | 30.4% | No | Fail |
| Both | 1 | 20 | 2 | 4.3% | No | Fail |

The catalog’s pooled criteria require at least 40% P and at least five times as many P as M. The original counts in Tifrunner are 13 P and 0 M. In YH they are 7 P and 1 M. The pooled margin P − M is therefore ±13 ±6. Tifrunner alone determines the majority. The fivefold criterion needs both original assignments. The plastid check reported by Anthropic did not resolve Tifrunner and yielded conflicting indications for YH.

There are 21 distinct genes and 23 tests. Every possible way of keeping one test for each shared gene preserves the same majority and the same pass pattern. The smallest absolute margin is five. Dropping the two repeated genes entirely leaves 19 genes and a minimum margin of four. These are sensitivity checks. The original pooled rule was specified for the full test set. See [all duplicate choices](results/deduplication.csv), which groups equivalent choices by category.

## 3. How much survives if the parental labels are unknown?

The share of tests in either extreme remains 21/23 (91.30%) for the half-methylated group and 8/85 (9.41%) for the controls. The observed rate ratio is 1785/184, about 9.70. This is a comparison within the selected records. Anthropic used excess one-sided expression in this gene class to decide which apparent crosses to count. That selection can inflate the contrast. A prevalence estimate or independent confirmation would require different evidence.

The published control totals omit their split between plants. Equal weighting asks what happens when each plant contributes half, even if one contributed most of the controls. The target rate is (13/13 + 8/10)/2 = 90%. Assign 0 through 3 P controls, 0 through 5 M controls and 0 through 77 others to Tifrunner. YH gets the remainder. This gives 4 × 6 × 78 = 1,872 possible count allocations. Four orientations give 7,488 joint states. These are numerical possibilities for the same two plants. The orientations change the names of the extremes, never their sum.

If both plants have controls, the equal-weight control rate is at most **13/24 = 54.17%**. One plant gets one extreme in one test, the other seven in 84. Thus the minimum gap is **43/120 = 35.83 percentage points**. This does not guarantee a positive difference within each plant.

To see why, call the smaller control group size s, from 1 to 42. An extreme in that group has more weight, so put as many there as possible. For s ≤ 8 the maximum is (1 + (8 − s)/(85 − s))/2, decreasing from s = 1. For s ≥ 8 it is 4/s, never above 1/2. This proof ignores the search algorithm. The program also checks every [allocation](results/allocations.csv) and lists [all four maximizing splits](results/max_control.csv).

If all controls came from one plant, the missing rate would be undefined. Even assigning it 100% as an upper bound gives (1 + 8/85)/2, leaving 35.29 points. See [the missing cases](results/empty_plant.csv). With weights 13/23 and 10/23 matching the target mix, the smallest gap is 31.16 points with both plants observed and 30.69 points allowing a fully extreme missing plant. These exercises address composition only. They cannot repair sample selection or validate ancestry.

## 4. Can the eight paired genes be recovered from panel 4a alone?

Under consistent gene identifiers and one test per gene per plant, 13 + 10 − 21 = **two genes** met the panel 4a criteria in both plants. The exploratory SNP comparison in panel 4b reports eight target genes assessed in both plants, with a paternal bias in both for all eight. It reports three of 18 among controls.

So at least six of the eight target pairs need evidence from a gene–plant combination beyond the 23 qualifying tests. Six is attainable using the two shared genes and six single-plant genes, with a second observation for each of those six. Zero new gene names are needed. [All 109 possible overlap patterns](results/panels.csv) check this count without assigning identities. “Biased” and “above 90%” may use different cutoffs. Different coverage or eligibility rules can reconcile the panels. The discrepancy warrants clarification and could arise from different inclusion rules.

Panel 4b also selects sites where parental roles are opposite across plants. Reversing only one parent assignment changes which sites qualify. Its eight-gene result cannot simply be carried into either single-reversal scenario. Reversing both assignments preserves opposite roles and reverses the direction on the same sites.

## 5. What else supports the hypothesis?

- In Figure 3 the separate wild-species hybrid has 64 P and one M among 98 target genes. Either extreme accounts for 65/98 (66.33%) versus 612/15,480 (3.95%) in other genes. The catalog reports expression returning for 63 of 64 previously quiet alleles in the first tetraploid generation. This is consistent with reversibility. The different species and parental roles coincide in that hybrid, and the separate analysis ignoring methylation missed its predicted excess.
- In Figure 2 four backcross siblings have estimated methylation of 95% on the maternal side and 6% on the paternal side across 641 regions. Cultivated ancestry was maternal throughout. The estimates are indirect, and these are different plants from the expression comparison.

These data leave several explanations open. The calculations establish what relabeling, repeated genes and unequal control counts can change. They cannot identify the seed parent, determine whether methylation caused silencing or establish how long the pattern persists.

## Questions for the catalog authors

1. Which age-documented sample shows the same allelic pattern in an adult plant? Does the title use adult to mean any tissue after the seed stage?
2. Is there an independent record of which parent supplied the seed for Tifrunner and YH? Can the archive link T001 and T002 to a specific individual?
3. Which gene and plant identifiers, inclusion rules and bias thresholds connect panels 4a and 4b? How were the 85 controls distributed between plants?
