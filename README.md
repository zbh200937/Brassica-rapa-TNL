# TIR-family evolution in Brassica rapa

The [Brassica-rapa-TNL](https://github.com/zbh200937/Brassica-rapa-TNL) repository contains the analysis and plotting code for *Lineage-specific selection and structural turnover of TIR-NLRs in the Brassica rapa pangenome*. The [v1.0.1 release](https://github.com/zbh200937/Brassica-rapa-TNL/releases/tag/v1.0.1) updates seven figure scripts (`01_repertoire/figure_1.R`, `03_selection/figure_3.R`, `03_selection/supplement_06.R`, `04_local_history/figure_4.R`, `04_local_history/supplement_09.R`, `05_triplication/figure_5.R` and `06_resistance/supplement_14.R`) while remaining fully compatible with the unchanged [derived data archive](https://github.com/zbh200937/Brassica-rapa-TNL/releases/download/v1.0.0/Brassica-rapa-TNL-derived-data-v1.0.0.zip) from [v1.0.0](https://github.com/zbh200937/Brassica-rapa-TNL/releases/tag/v1.0.0). The six numbered directories follow the Results sections. It starts from curated gene models, alignments, model fits and population summaries. The analysis scripts recalculate statistics from those inputs. The plotting scripts read the data used for the manuscript, so a new model fit cannot silently change a figure.

## Start here

Download the `v1.0.1` source code and the unchanged derived-data ZIP (`Brassica-rapa-TNL-derived-data-v1.0.0.zip`, linked from both the `v1.0.0` and `v1.0.1` releases). Extract the data ZIP into the repository root so that `data/`, `estimates/` and `DATA_SHA256SUMS` are next to `run.sh`. In a fresh Python environment, run the following commands from that directory.

```sh
bash run.sh verify
shasum -a 256 -c DATA_SHA256SUMS
python3 -m pip install -r requirements.txt
Rscript --vanilla shared/check_packages.R
bash run.sh all
```

The reference environment used Python 3.14.6, R 4.5.3 and Bash. The first two commands check the code and data separately. On Linux, `sha256sum -c DATA_SHA256SUMS` is equivalent to the second command. Once the software and data are installed, the default workflow runs offline. For figures, install the packages listed in [R_packages.tsv](R_packages.tsv), the Arial font family and the `rsvg-convert` executable from librsvg. The chromosome tracks use ggideogram 0.6.2. The layout code uses ggalign 1.2.0.9000 (revision 81f417f54b73f34c96c155320c240be99eeb8088). The package check reports version differences. Font substitution and graphics library versions can change line breaks and text placement.

For a shorter run, choose an action and optionally one section.

```sh
bash run.sh analysis 3
bash run.sh plots 3
bash run.sh analysis
bash run.sh check
bash run.sh plots
```

A complete analysis also runs `check`. It compares selected estimates with study tables by biological identifier, including permutation probabilities, fitted contrasts and marker counts. Run the standalone check after computing all six sections. `verify` checks the scripts and documentation in this repository against SHA256SUMS. The inputs and output directories are excluded from version control.

## From the paper to the files

| Results and code | Main figure | Supplementary figures | Tables | Calculations using the supplied data |
|---|---|---|---|---|
| [01 Repertoire](01_repertoire/) | 1 | S1–S4 | 1–3 | Orthogroup accumulation, pairwise turnover, accession-label permutations and root expression |
| [02 Phylogeny](02_phylogeny/) | 2 | S5 | 4 | Tree tip membership, domain alignments, C-JID fold criteria and short TIR models |
| [03 Selection](03_selection/) | 3 | S6–S8 | 5–6, 13–14 | Domain and pairing models, residue and surface statistics, BUSTED summaries, SOC3 diversity and gene orientation |
| [04 Local history](04_local_history/) | 4 | S9–S11 | 7–8, 15 | Matching of coding sequences, comparable codons and distances within local haplotypes |
| [05 Triplication](05_triplication/) | 5 | S12–S13 | 9–10 | RELAX contrasts by locus, cross-validated propensity estimates and population overlap |
| [06 Resistance](06_resistance/) | 6 | S14–S15 | 11–12, 16 | Paired domain contrasts, marker specificity and cohort-level tests |

Each numbered directory contains `analyse.sh`, `plot.sh` and the scripts they invoke. Shared plotting settings are in [shared/theme.R](shared/theme.R).

- `data/shared/` contains the curated family catalogue, predicted coding and protein sequences, alignments, trees and common plotting data. Accession, gene, orthogroup and copy-series identifiers join data across sections.
- The corresponding numbered subdirectory of `data/` holds the section inputs. [supplementary_tables.tsv](supplementary_tables.tsv) connects the 16 supplementary tables to their input files. [tables.tsv](tables.tsv) lists all 125 tab-delimited analysis files in the `tables/` directories. File identifiers follow the analysis scripts.
- `derived/` contains saved calculations. The R scripts read their inputs from the section tables, `plot_inputs/`, `inputs/`, `source/` and the shared data as appropriate. The nine protein views used in the figures are included.
- `estimates/` holds reference copies of the 26 result tables regenerated by the analysis scripts. A fresh run writes to `output/01_repertoire/` through `output/06_resistance/`. Set the optional environment variable `FIGURE_AUTHOR` to sign the graphics with your own name. Each section exports its main and supplementary figures together. The export step uses Pillow and PyMuPDF to preserve the target resolution and page dimensions. Figures are written to `output/figures/` as SVG, PDF and PNG.

## Additional analyses

The following commands are independent of the default run. Install the indicated programs first. Set `THREADS` to control parallelism in the shell wrappers. Stochastic tree searches and likelihood optimization may differ between runs.

| Command | Input and software |
|---|---|
| `bash run.sh structures` | Re-render views from the supplied structures with PyMOL 3.1, NumPy and Pillow. Set `PYMOL_PYTHON` to the interpreter in that environment. New views go to `output/structures/` and leave the plotting inputs intact. |
| `bash 02_phylogeny/trees.sh` | Infer both backbone trees with IQ-TREE 2.4.0. The supplied NB-ARC and TIR alignments have 242 × 705 and 383 × 326 entries, respectively. Set `REALIGN=1` to realign sequences with MAFFT first. |
| `bash 03_selection/site_tests.sh` | Run HyPhy FUBAR and MEME on 109 codon alignments. To select one alignment, append its basename without `.codon.fa`. Set `REBUILD_TREES=1` to use FastTree. |
| `bash 03_selection/branch_tests.sh` | Run HyPhy BUSTED-PH and RELAX with the supplied foreground labels. |
| `bash 03_selection/orientation_trees.sh` | Estimate local trees for the orientation comparison with IQ-TREE 3. |
| `bash 05_triplication/branch_tests.sh` | Run HyPhy RELAX for receptor and control loci with the supplied tagged trees. |
| `bash 06_resistance/compile_markers.sh` | Build the two marker counters with a C++17 compiler and zlib. |

## Steps that require external data

Raw reads, complete genome assemblies and their reference annotations are excluded. Set `TNL_EXTERNAL` to the absolute path of an input directory, or use `external/` under the repository root. Use paths without spaces for the population tools. These scripts run individual upstream analyses. They do not replace manual gene model curation or regenerate every supplied intermediate.

1. **Annotation.** Provide `assemblies.tsv` with the columns `sample`, `assembly`, `genome` and `annotation`. File paths are relative to the external directory. Place the HMM profiles, RefPlantNLR proteins and NLR-Annotator resources at the paths in `RESOURCES` in [scan.py](01_repertoire/annotation/scan.py). Install HMMER, BLAST+, Java, BEDTools and gffread. Run `bash 01_repertoire/annotate.sh --preflight` before `bash 01_repertoire/annotate.sh`.
2. **Local graphs.** Pass one bgzip-compressed FASTA of extracted syntenic haplotypes to `bash 04_local_history/graphs.sh`. Each sequence needs a unique path name. The script uses samtools, PGGB and ODGI.
3. **Population analyses.** Supply `DH40.fasta`, its index, `DH40.gff3` and interleaved `reads/<srr>.fastq.gz`. Pass each accession in the first column of `data/04_local_history/accessions.tsv` to `bash 04_local_history/map_accession.sh`. After all accessions have been processed, run `bash 04_local_history/population.sh joint`. The subcommands `genealogies` and `demography` operate on the joint calls. These jobs need substantial compute and disk space. Tools include minimap2, SAMtools, BCFtools, tabix, PLINK 2, Beagle, fastsimcoal2 (fsc28), SINGER, msprime and tskit. The genealogy script also expects `tools/BalLeRMix/BalLeRMix+_v1.py`, `tools/BetaScan/BetaScan.py` and `tools/CLUES2/` under the external directory.
4. **Assembly screening.** Pass an assembly FASTA to `bash 06_resistance/scan_assembly.sh` to count the panel of 31-mers in that assembly. Results are stored separately from the specificity tests on predicted coding sequences.

Orthogroup assignments, curated model decisions, genome-wide structural comparisons, expression model fits, protein predictions and population inference results enter the main workflow as processed inputs. The code supports reanalysis and figure generation from those data. It does not include raw-data acquisition or a complete de novo reconstruction of those inputs.
