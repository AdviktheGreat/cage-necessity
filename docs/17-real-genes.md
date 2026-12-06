# 17. What real genes look like, and how far the designs are from them

Yash asked for this directly: *"can we for like 5-10 genes, plot the cage, rnaseq and procap
predictions for a cell type just so we can get a sense of how these look like for genes in the
genome."*

Every number in this repository up to now was either a design target or a comparison between
designs. There was no yardstick. This adds one: twelve real genes in K562, through AlphaGenome 1,
which is the only model used here that predicts CAGE, RNA-seq and PRO-cap for the same cell type at
1 bp and sits in no design loss.

Figures: [fig22](../figures/fig22_real_gene_survey.png) (the survey),
[fig23](../figures/fig23_designed_vs_real.png) (designs against the yardstick).
Tables: [table17](../data/tables/table17_real_genes.csv),
[table18](../data/tables/table18_designed_vs_real.csv).
Regenerate with `modal run code/alphagenome_app.py::realgenes`, then
`python3 code/make_fig22_fig23_real_genes.py`.

## The gene set

Chosen to span the range rather than to look good. K562 is an erythroleukemia line, so the
erythroid genes should be on and the tissue-inappropriate ones should be off, which gives a real
floor instead of an assumed one.

| gene | why it is here | CAGE | PRO-cap | RNA | DNase |
|---|---|---|---|---|---|
| ACTB | housekeeping, CpG island | 137,813 | 12,224 | 39.1 | 25.1 |
| GAPDH | housekeeping, CpG island | 101,880 | 9,277 | 8.9 | 59.0 |
| PGK1 | housekeeping, CpG island | 35,069 | 4,557 | 2.5 | 59.0 |
| RPL13A | housekeeping, CpG island | 21,334 | 5,648 | 1.5 | 84.0 |
| EEF1A1 | housekeeping, CpG island | 10,343 | 5,984 | 59.4 | 47.0 |
| MYC | oncogene, high in K562 | 8,698 | 2,701 | 1.1 | 35.8 |
| GATA1 | erythroid master TF | 12,322 | 744 | 0.5 | 8.0 |
| HBG1 | fetal globin, TATA box | 5,908 | 592 | 6.1 | 7.2 |
| TAL1 | erythroid TF | 1,274 | 495 | 1.0 | 19.8 |
| **ALB** | **liver, expected OFF** | **1,101** | **1.5** | **0.00** | **0.13** |
| **NEFL** | **neuron, expected OFF** | **608** | **5.4** | **0.00** | **0.37** |
| **MYOD1** | **muscle, expected OFF** | **1.9** | **1.7** | **0.00** | **0.79** |

## 1. CAGE is the worst of the three at telling a gene on from off

Median over the six active housekeeping genes, divided by the median over the three
tissue-inappropriate ones:

| readout | active | silent | separation |
|---|---|---|---|
| CAGE | 28,202 | 608 | **46×** |
| DNase | 53.0 | 0.37 | **144×** |
| PRO-cap | 5,816 | 1.7 | **3,507×** |

ALB and NEFL are the cases that matter. Both are definitively off in K562: RNA exactly 0.00, DNase
0.13 and 0.37, PRO-cap 1.5 and 5.4. CAGE nevertheless predicts **1,101** and **608** at their
promoters, within 20× of MYC, a gene that is genuinely highly expressed in this line.

The lab's pipeline filters designs on CAGE and RNA-seq. On real genes, CAGE is the least
discriminating of the three available readouts by a factor of 76 against PRO-cap. This is an
independent argument for [recommendation 1](../README.md#recommendations), reached without
reference to any design.

## 2. CAGE cannot see antisense transcription at all

Antisense/sense ratio at the six active promoters:

- in **PRO-cap**: median **0.044** (range 0.012–0.600)
- in **CAGE**: median **0.0009** (range 0.000–0.006)

Real promoters are divergently transcribed; this is well established, and PRO-cap reports it.
CAGE puts antisense at roughly one thousandth of sense at the same promoters, so a CAGE-based
directionality score has almost no signal to work with.

This matters because of [correction 18](08-corrections.md), where a Borzoi orientation index
scored the lab's `final` at 0.991–0.994 while it was running 1.74–3.66× more antisense than sense.
That correction diagnosed the failure as a window placed downstream of where divergent initiation
happens. The real-gene data adds a second, independent reason the measurement could not have
worked: **the assay itself barely registers antisense, even where antisense is real.** Two
different causes, same conclusion, which is that directionality has to be judged in PRO-cap.

## 3. Real promoters fire at one base; the designs smear over forty

Width of the PRO-cap peak at half maximum, reported only where there is initiation to measure
(sense ≥ 100, a floor well under every real active promoter, the lowest of which is 495):

| | widths (bp) | median |
|---|---|---|
| real active promoters | 1, 2, 2, 2, 4, 8 | **2** |
| designed promoters | 1, 32, 53, 309 | **42** |

A real housekeeping promoter in this model initiates at essentially a single base. The designed
promoters spread initiation over tens to hundreds of bases. Borzoi's CAGE is binned at 32 bp and
cannot express the difference, which is why no earlier figure in this repo showed it.

Magnitude is also still far off. Real active promoters sit at a median PRO-cap of 5,816. The best
designed promoter in the project reaches **519** (`final` at TagBFP) and the median designed
promoter reaches **17**, against 1.7 for a silent gene. So the typical designed promoter is about
ten times above a dead gene and three hundred times below a working one.

## 4. Directionality, scored against the real range

Of twelve designed promoters, **3 pass** the divergence criterion used throughout this repo
(antisense/sense < 0.25). Six of six real active promoters pass. Only two designed promoters,
`PC_rna_procap` at eGFP (0.072) and `final` at mScarlet (0.108), land inside the real-promoter
range at all.

## Two bugs this work caught, and what they did not affect

Both were in the new code, both were caught before any result was published, and the second is a
repeat of a species of error already in the ledger.

**TSS from gene bounds instead of the canonical transcript.** Ensembl's gene-level `start` spans
every alternative first exon. For PGK1 that put the TSS **193,509 bp** from the promoter actually
used. Caught by an assertion that the lookup had to reproduce the three coordinates already
established elsewhere in the codebase; the canonical transcript reproduces all three exactly.
The lesson is that the check was cheap and existed only because there were independent values to
check against.

**Columns selected by position when a column is not an assay.** AG1 returns five K562 `rna_seq`
columns: polyA+ forward, total forward, polyA+ reverse, total reverse, polyA+ unstranded. Reading
column 1 as "the reverse strand" reads total RNA-seq on the forward strand instead, which zeroed
RNA for all five minus-strand genes. ACTB went 0.00 → 39.1 once fixed. This is the same mistake as
the LQhCAGE selection bug fixed in `d05c5dd`, so selection now goes through an assay-name map that
raises if the assay is absent.

**Audited, and not affected:** `score()` reads `cage[:, 0]`/`[:, 1]` and `procap[:, 0]`/`[:, 1]`,
which the metadata confirms are hCAGE ± and PRO-cap ±, and `rna_seq[:, 0]`, which is polyA+
forward. Every design scored in this repo is plus-strand synthetic sequence, so column 0 was the
correct choice throughout. No published number changes. Track metadata is now dumped by
`modal run code/alphagenome_app.py::tracknames`.

## Limitations

- **AlphaGenome was trained on these loci.** Predictions at GAPDH or ACTB are closer to recall than
  to prediction, while predictions on synthetic sequence are genuinely out of distribution. Part of
  the designed-versus-real gap is therefore a distribution gap rather than a promoter-quality gap.
  This cuts both ways: it weakens "the designs are worse than real promoters" as a claim about
  sequence, and it strengthens the claim that **a real promoter is what the model is confident
  about**, which is the relevant comparison when the model is being used as a filter.
- **One model.** AG2 has no PRO-cap at all, and Borzoi has none of 7,611 tracks, so the sharpness
  and directionality results here rest on AG1 alone. ProCapNet could corroborate the PRO-cap half
  and has not been run on these loci.
- **TAL1 is an outlier and is probably mis-anchored.** Peak offset +337 bp and width 328 bp suggest
  the canonical transcript is not the promoter K562 actually uses. It is left in rather than
  dropped, and excluded from the active-gene medians.
- Twelve genes is a sample, not a distribution. The separation ratios in §1 would move with a
  different gene set; the direction of the CAGE-versus-PRO-cap gap is large enough that it
  would not invert.
