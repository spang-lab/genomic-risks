# A computational framework for identifying patients genomically predisposed to acquire specific actionable events

## Project in a nutshell

Genomic profiling is becoming more routinely established in clinical cancer care. The presence and absence of somatic changes in certain genes are determined usually once, early in a patient's clinical history, and help guide prognosis and treatment decisions. However, it is widely recognised that the cancer genome is not static but evolves over time. Here, we employ computational cancer progression models to estimate patient-specific risks for genomic events that are absent in their genomic profile. Specifically, we train cancer-type-specific [Mutual Hazard Networks](https://doi.org/10.1007/978-1-0716-3989-4_14) which reflect the genomic accumulation dynamics of 5 major solid cancer types (bowel, breast, lung, pancreas, prostate) on more than 15,000 primary cancer genomic profiles from [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5). From these models, we forward-simulate each patient's genomic profile to obtain risk scores and labels that reflect the probability that an absent event will manifest faster than in other patients. We show that such risks for primary cancers are associated with subsequent genomic events in metastases and subclonal events from clonal-only genomic profiles. Next, we focus on genomic events that have been associated with favourable prognosis or clinical outcome (after certain treatments). We consider such putative associations from the [CIViC](https://civicdb.org/welcome) database and identify those that are applicable to [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5), i.e., those that are based on genomic events and treatment options that have been recorded in [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5). We fit time-dependent Cox regressions to test whether clinical outcome is associated with the treatment option of interest and whether the status of actionable genomic events is interacting with the treatment association. 

## Explanation of repository structure

- `data/` contains original data as downloaded from [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5), [AACR GENIE](https://genie.synapse.org/Explore/GENIE) and other sources (see [reproduction instructions](#reproduction-instructions)).
    - `data/chord/` contains original data from [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5)
    - `data/genie/` contains original data from [AACR GENIE](https://genie.synapse.org/Explore/GENIE)
    - `data/misc/` contains other original data files from various sources
    - `data/prepped/` contains results from general preprocessing
        - `data/prepped/chord/` contains preprocessed [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5) data
        - `data/prepped/genie/` contains preprocessed [AACR GENIE](https://genie.synapse.org/Explore/GENIE) data
- `docs/` contains custom-made flowcharts and manuscript figures
- `results/` contains analysis results produced in this project, mainly sorted by cancer type
    - `results/[cancer_type]/` contains files related to the main analysis on [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5) data, for each of the 5 cancer types (bowel, breast, lung, pancreas, prostate)
        - `results/[cancer_type]/training/` contains data/results related to training the MHN model of that cancer type
        - `results/[cancer_type]/bootstrap/` contains data/results related to bootstrapping the training of that cancer type's MHN model
        - `results/[cancer_type]/simulation/` contains data/results related to simulating from the MHN model and obtaining risk scores
    - `results/misc/` contains other results files that aren't strictly related to a specific cancer type
        - `results/misc/genie/` contains files related to the auxiliary analyses on [AACR GENIE](https://genie.synapse.org/Explore/GENIE) data
        - `results/misc/cox/` contains files related to testing CIViC hypotheses against MSK-CHORD clinical outcomes
        - `results/misc/bootstrap/` contains summary results from bootstrap analyses
        - `results/misc/main/` contains miscellaneous summary results
- `src/` contains original code facilitating this project
    - `src/per_type/` contains code (e.g., event calling, MHN training) that exists separately for each cancer type
    - `src/genie/` contains code that pertains to preprocessing and analysis of AACR GENIE data, see [Section D](#d-preparation-of-aacr-genie-data-and-running-associated-analyses)

Neither original [MSK-CHORD](https://doi.org/10.1038/s41586-024-08167-5) and [AACR GENIE](https://genie.synapse.org/Explore/GENIE) data nor per-patient data derived from it are git-tracked in or shared with this repository. Reproducers may obtain original data from the given sources and get derivative per-patient results from the scripts provided herein. Aggregate results, such as the trained model parameters and regression fit summaries are provided.

## Reproduction instructions

Overview of the steps below, where each arrow is a file that one step writes and a later one reads:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/workflow_dark.svg">
  <img alt="Workflow overview: the README steps and the files that connect them" src="docs/workflow_light.svg">
</picture>

### A: Preparation of MSK-CHORD data

01. Clone this repository
02. Obtain all MSK-CHORD data from [here](https://www.cbioportal.org/study/summary?id=msk_chord_2024) and unpack into `data/chord/`. We obtained this dataset on 29.06.2026
03. Obtain MSK-IMPACT341 gene list from [here](https://github.com/cBioPortal/datahub/blob/master/reference_data/gene_panels/data_gene_panel_impact341.txt) and place into `data/misc/`. We obtained this dataset on 29.06.2026
04. Obtain UCSC's human genome (hg19) chromosomal cytoband annotations from [here](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/database/cytoBand.txt.gz) and unpack into `data/misc/`. Obtained on 29.06.2026
05. Obtain CIViC evidence data, specifically the 01-Jul-2026 version of the "Accepted & Submitted EID TSV" from [here](https://civicdb.org/releases/main) and place into `data/misc/`.
06. Run `src/run_labelseg.R` to run [labelSeg](https://github.com/baudisgroup/labelSeg) on MSK-CHORD's segmented CN data. Expected runtime: 5-10 minutes
07. Run `src/prep_cn_events_by_gene.R` to call amplification and deletion events across all samples and all MSK-IMPACT341 genes. Expected runtime: 2-3 hours
08. Run `src/prep_svs.R` to preprocess MSK-CHORD's structural variant data. Expected runtime: few seconds
09. Run `src/prep_mutations.R` to call mutation events across all samples and all MSK-IMPACT341 genes. Expected runtime: few seconds
10. Run `src/prep_chord_treatment.R` to preprocess MSK-CHORD's treatment data. Expected runtime: few minutes
11. Run `src/civic_parsing.R` to parse CIViC's evidence items and match their components to MSK-CHORD. Expected runtime: few seconds

### B: Training of the main and bootstrapped oMHN models

12. Run the cancer-type-specific `src/per_type/compile_events_[cancer_type].R` scripts to compile events as MHN input. These exist per type to execute and record specific user choices on event inclusions etc. Expected runtime: few seconds per script
13. Run the cancer-type-specific `src/per_type/train_mhn_[cancer_type].py` scripts to run cross-validation and final model training per cancer type. Especially cross-validation is highly computation/runtime-intensive and is feasible only on high-performance GPUs with [CUDA](https://en.wikipedia.org/wiki/CUDA) installed. Our cross-validation runtimes on an A100-SXM4-80GB GPU were between 9h (prostate) and 313h (lung). Alternatively, reproducers may execute only final model training with a lambda chosen from our cross-validation results, which we provide with the repo, which reduces runtime to roughly 2%.
14. Run `src/main_model_plots.R` to visualise CV and final model parameters. Estimated runtime: few seconds
15. Run `src/bootstrap_training.py` to train, per cancer type, one model for each of 10 bootstrapped datasets. Does not perform CV, instead uses chosen lambda from the main CVs. Runtime on high-performance GPU: ~30h.

### C: Simulation and risk scoring for main and bootstrapped oMHN models

16. Run `src/main_simulations.py` to forward-simulate from the main models. This script produces very large matrices of patient-simulations x events, filled with accumulation times, one for each subdir/cancer type, sizes between 22GB (pancreas) and 64GB (lung). The script runs sequentially on a single CPU - we report a total runtime of ~31h on a core of an Intel Xeon Gold 6348. The full output is critically large for python memory, so that the script simulates in batches and appends their output to an open csv writer. RAM usage peaks at ~270MB.
17. Run `src/process_main_simulations.R` to derive risk scores from the main models' simulations. The script reads the large simulation files and deterministically calculates relatively small downstream metrics. Runs single-threaded on CPU with ~3-4h runtime (Intel Xeon Gold 6348) and a ~190GB RAM peak.
18. Run `src/main_risk_plots.R` to investigate risk score distributions, producing several plots. Est. runtime: few seconds
19. Run `src/bootstrap_simulations.py` - this handles both forward-simulations and their processing for all bootstrapped models. Sequentially for each model, python simulates and hands the result to a commandline version of the R processing script (`src/process_simulations_cl.R`). Large simulation files are only transiently produced; written one-at-a-time to a scratch dir (`scratch_dir`, to be set in the script to an existing, empty directory) and deleted after handing them to R (even if R errors). Only the relatively small resulting score matrices are permanently written to file. Runs single-threaded on CPU with ~215h runtime (Intel Xeon Gold 6348) and a ~270GB RAM peak.
20. Run `src/bootstrap_analysis.R` to compare bootstrap-derived risks against the main models, write summary metrics to file and visualise results. Est. runtime: <1 minute

### D: Preparation of AACR GENIE data and running associated analyses

21. Obtain the AACR GENIE 20.0-public data release from [here](https://doi.org/10.7303/syn76285058) and place/unzip into `data/genie/`. We obtained this dataset on 25.08.2026. 
22. Run `src/genie/find_samples.R` to identify samples applicable to the GENIE-related analyses. Expected runtime: few seconds
23. Run `src/genie/run_labelseg.R` to run [labelSeg](https://github.com/baudisgroup/labelSeg) on the segmented CN data of selected AACR GENIE samples. Expected runtime: <5 minutes
24. Run `src/genie/prep_cn_events_by_gene.R` to call amplification and deletion events across all selected AACR GENIE samples and all MSK-IMPACT341 genes. Expected runtime: <1 hour
25. Run `src/genie/prep_mutations.R` to call mutation events across all selected AACR GENIE samples and all MSK-IMPACT341 genes. Expected runtime: ~2 minutes
26. Run `src/genie/prep_svs.R` to preprocess structural variant data of selected AACR GENIE samples. Expected runtime: few seconds
27. Run `src/genie/compile_events.R` to compile the necessary events (the ones used in the analogous main analysis) for all selected GENIE samples, into per-cancer-type event dfs. Further, for unmatched primary tumor samples, the script identifies and masks likely subclonal mutation events and writes the resulting genomic profiles to per-cancer-type files. Expected runtime: <10 minutes
28. Run `src/genie/sc_masked_simulations.py` to forward-simulate the subclonally masked GENIE states on the respective main analysis models. Similar to step 16, this writes (streams) multiple large matrices to file (5 files, 13GB-27GB). Expected runtime, single-threaded on Intel Xeon Gold 6348 CPU: ~14h
29. Run `src/genie/process_sc_masked_sims_against_model_patients.R` to process the simulations from the previous step, i.e., to score risks for the subclonally masked genomic profiles of GENIE samples. This depends also on the raw main analysis simulations from step 16. Expected runtime, single-threaded on Intel Xeon Gold 6348 CPU: ~8h. 
30. Run `src/genie/analyse_paired_risks.R` to fit regression models between risk scores on CHORD primary tumors and absent event outcomes in paired GENIE samples. Full fit objects and associated summary stats written to `results/misc/genie/`. Est. runtime ~3.5h.
31. Run `src/genie/analyse_clonal_risks.R` to fit regression models between risk scores on subclonal-masked GENIE primary tumors and their original unmasked counterparts. Full fit objects and associated summary stats written to `results/misc/genie/`. Est. runtime ~1.5h.
32. Run `src/genie/plot_paired_clonal_risks.R` to visualise results from the two previous steps. .pdfs are written to `results/misc/genie/`. Some summary stats are printed to the console. Est. runtime: <1 minute.

### E: Testing CIViC hypotheses on MSK-CHORD outcomes

33. Run `src/cox_analysis.R` to test each CHORD-matched CIViC evidence item as a hypothesis, fitting Cox regressions of overall survival (OS) on the genomic event's presence and risk as main covariate. Summary tables and the full fit objects are written to `results/misc/cox/`. Est. runtime: ~5 minutes.
34. Run `src/cox_downstream.R` to summarise the Cox analysis results on OS, plot hazard ratios for the covariates of interest as tables, and print supplementary results (e.g., adjustment covariates, Schoenfeld test results) to the console. Est. runtime: few seconds. 
35. Run `src/cox_example_panels.R` to draw two example panels for one prognostic CIViC item (EID 1412, SMAD4 in pancreatic cancer, set in the script): an oncoprint of the item's genomic event and MHN-related events, and Kaplan-Meier curves of OS by the event's discrete risk label (event present, high risk, normal risk). PDFs are written to `results/misc/cox/`. Est. runtime: few seconds.
36. Run `src/eid_1535_refits.R` to look closer at one predictive CIViC item (EID 1535, RB1 loss and palbociclib in breast cancer) by first reproducing its result from the main fits and then changing some analysis choices for refits. Results are printed to the console. Est. runtime: <1 minute.

### F: Assembling the main figures

37. Run `src/assemble_plos_figures.R` to assemble main figures 1-3 from their panel PDFs and write them to `docs/` as TIFFs to PLOS's specifications. Est. runtime: <1 minute.


## Randomness and exact reproduction

Random numbers enter at five steps: steps 13 (cross-validation folds), 15 (bootstrap draws) and 16, 19 and 28 (forward simulations). All are seeded in the scripts and every other step is deterministic, so running the scripts unmodified on the same input data should reproduce results exactly. Two conditions apply: steps 16 and 28 draw from one random stream that continues across cancer types, so they must be run for all five types at once; and the MHN fits of steps 13 and 15 need to be run on a GPU with [CUDA](https://en.wikipedia.org/wiki/CUDA) installed for bit-identical reproduction (not a CPU). Steps 15 and 19 record the seed of each bootstrap replicate in their manifest files, so single replicates can be rerun in isolation. Apart from randomness, step 7 retrieves gene annotations online (Ensembl GRCh37, HGNC), so later database updates could change its gene mapping.


## Requirements

- Python 3.10.12
    - [mhn](https://pypi.org/project/mhn/) 1.2.3
    - numpy 1.26.4
    - pandas 2.3.3
    - tqdm 4.70.0
    - pyarrow 25.0.1
- R 4.5.3
    - [labelSeg](https://github.com/baudisgroup/labelSeg) 0.9.0
    - arrow 22.0.0.1
    - biomaRt 2.61.3
    - circlize 0.4.16
    - ComplexHeatmap 2.21.1
    - data.table 1.15.4
    - forestploter 1.1.3
    - GenomicRanges 1.57.2
    - ggplot2 4.0.3
    - ggrepel 0.9.6
    - ggsurvfit 1.2.1
    - gridExtra 2.3
    - httr 1.4.7
    - jsonlite 1.8.9
    - lme4 1.1-37
    - magick 2.9.1
    - matrixStats 1.4.1
    - patchwork 1.3.1
    - pdftools 3.9.1
    - ragg 1.5.0
    - RColorBrewer 1.1-3
    - R.utils 2.13.0
    - scales 1.4.0
    - stringr 1.5.1
    - survival 3.7-0
    - systemfonts 1.1.0


## License
This project is licensed under the GNU General Public License v3.0 (GPL-3.0). See the LICENSE file.