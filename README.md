# Snakemake workflow: Variant-EFFECTS (formerly known as Variant-FlowFISH)

[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A55.5.0-brightgreen.svg)](https://snakemake.readthedocs.io)

This snakemake workflow is for analysis of Variant-EFFECTS screens.


## Authors

* Ben Doughty (@bdoughty)
* Jesse Engreitz (@engreitz)
* Hank Jones
* Katherine Guo
* Michael Montgomery (@MichaelMont94)


## Description


[Variant-EFFECTS](https://doi.org/10.1016/j.cell.2025.03.034) (Variant Effects From Flow-sorting Experiments with CRISPR Targeting Screens) is a combined experimental and computational workflow for measuring the quantitative effects of hundreds of designed edits on gene expression in their endogenous genomic context. Edits are introduced in parallel by pooled prime editing, cells are sorted by FACS (using RNA FlowFISH or fluorescent antibodies), and the edits in each bin are quantified by targeted sequencing.

This snakemake workflow performs the computational analysis. It quantifies editing with [CRISPResso2](https://github.com/pinellolab/CRISPResso2), estimates effect sizes by maximum likelihood, corrects them for prime editing efficiency and for heterozygous versus homozygous edits in diploid cells, and tests significance with 1-sample t-tests. It can also be set to assess genome editing rates only.


## Usage


### Step 1: Clone this github repository

[Clone](https://help.github.com/en/articles/cloning-a-repository) this to the local system or server where the data analysis will be performed.

    git clone https://github.com/EngreitzLab/Variant-EFFECTS.git

### Step 2: Install conda environment

Install the "VariantEFFECTS" conda environment using [conda](https://conda.io/projects/conda/en/latest/user-guide/install/index.html) or [mamba](https://mamba.readthedocs.io/en/latest/installation/mamba-installation.html). Two environment files are provided in `envs/`:

- VariantEFFECTS_release_261122.yml = Release version. All dependencies are frozen to exact versions and builds, for a reproducible environment. The frozen builds are Linux-specific (linux-64), so this file may only run on Linux.
- VariantEFFECTS_dev_261122.yml = Developer version. Only direct dependencies are pinned and the rest default to minimum versions, which allows the environment to be solved on both Linux and macOS (including Apple silicon).

The release file is recommended on Linux (e.g. a cluster); the developer file is recommended on macOS or if the release file cannot be solved.

    mamba env create -f envs/VariantEFFECTS_release_261122.yml
    #or
    mamba env create -f envs/VariantEFFECTS_dev_261122.yml

For installation details, see the [instructions in the Snakemake documentation](https://snakemake.readthedocs.io/en/stable/getting_started/installation.html).

### Step 3: Configure workflow

Create a `config/` folder in the analysis directory, place the input tables in it, and write a `config.json`. See [Inputs](#inputs) below for specific details on configuring the pipeline inputs. A complete, working example of all input files is provided in `test/config/`.

### Step 4: Execute workflow

Activate the conda environment:

    conda activate VariantEFFECTS

Test the configuration by performing a dry-run via

    snakemake -s Variant-EFFECTS/workflow/Snakefile --configfile config/config.json --cores 8 -n

If one or more of the configuration files is not formatted correctly, the dry run will throw errors pointing them out.

Execute the workflow locally via

    snakemake -s Variant-EFFECTS/workflow/Snakefile --configfile config/config.json --cores 8

using `$N` cores (`--cores` is required by snakemake 7 and above) or run it in a cluster environment (Stanford Sherlock SLURM) via

    mkdir -p log
    snakemake \
      -s Variant-EFFECTS/workflow/Snakefile \
      --configfile config/config.json \
      --cores 1 \
      --jobs 200 \
      --cluster "sbatch -n 1 -c 1 --mem 8G -t 4:00:00 -p owners -J VariantEFFECTS_{rule} -o log/{rule}_{wildcards} -e log/{rule}_{wildcards}"

For more about cluster configuration using snakemake, see [here](https://www.sichong.site/2020/02/25/snakemake-and-slurm-how-to-manage-workflow-with-resource-constraint-on-hpc/)

### Step 5: Test the workflow on the provided dataset

The functionality of the workflow can also be tested on real data by running the following commands in the `test/` subfolder. The config file in `test/config/` uses paths relative to `test/`, with `codedir` set to `"../"`.

    cd test
    conda activate VariantEFFECTS
    snakemake -s ../workflow/Snakefile --configfile config/config.json --cores 8 -n
    snakemake -s ../workflow/Snakefile --configfile config/config.json --cores 8

This runs a trimmed version of the published PPIF promoter tiling dataset: 42 sequencing libraries (2 biological replicates x 2 FlowFISH replicates x bins A-D and input, plus unedited controls), each subsampled to 1x10^5 read pairs. The complete workflow takes roughly 6 minutes on 8 cores. Results are written to `test/results/`.

Note: because samples were dropped and reads subsampled, these effect sizes are not directly comparable to the published values.


## Inputs

There are several required inputs for executing this pipeline. For ease of use, generate a subdirectory 'config/' in the directory where the data analysis is performed. Generate and place the following documents inside it.

Example files for every input described below are provided in `test/`. This subfolder contains a minimal set of fastq files (subsampled to 1x10^5 read pairs each), sortParams files (sorted cell numbers and fluorescence metrics per sample), and a complete set of config files for the PPIF promoter tiling experiment we [previously published](https://doi.org/10.1016/j.cell.2025.03.034). The same subfolder can be used to test the functionality of the workflow on real data (see [Step 5](#step-5-test-the-workflow-on-the-provided-dataset)).


### Input 1: Sample Sheet (SampleList.tsv)

The Sample Sheet lists all of the sequencing libraries that will be included in the analysis, and describes their relationships and groupings. Note that for Variant-EFFECTS analyses, non-sorted "Neg" samples (FACS input controls) must be assigned pseudo experimental key values (AmpliconID, BioRep, Guides...required cols).

Required fields:

- SampleID = Unique name for each amplicon library. (e.g., BATCH-CellLine-Sample-FFRep-PCRRep-Bin).
- AmpliconID = Name of genomic amplicon contained in the library. This must match the corresponding AmpliconID column in the Amplicon Table (see below). Currently, this parameter (together with the Amplicon Table) controls which variants the pipeline quantifies for each sample.
- Batch = Batch ID used to identify the appropriate FACS sort params file (config['sortparamsdir']/{Batch}_{SampleNumber}.csv).
- SampleNumber = FlowFISH sample number - used to identify the appropriate FACS sort params file (config['sortparamsdir']/{Batch}_{SampleNumber}.csv).
- Bin = Name of a FACS-sorted bin (e.g.: A B C D E F). 'All' for FlowFISH-input edited samples. 'Neg' or blank if not applicable.
- PCRRep = PCR replicate number or name.
- ControlForAmplicon = TRUE or FALSE. Set to TRUE for unedited samples that will be used to evaluate background sequencing/PCR error rate.
- [Experiment Keys] = Provide any number of additional columns (e.g., CellLine, Guides, TestProbe) that distinguish different samples. Key columns are defined as such by the 'experiment_keycols' parameter in the config file. These columns will be combined to form a unique experiment key (Replicates for a given unique experiment key will be combined).
- [Replicate Keys] = Provide any number of additional columns (e.g., FlowFISHRep) that distinguish different experimental replicates (not including PCR replicates). Replicate columns are defined as such by the 'replicate_keycols' parameter in the config file. These columns will be combined to form a unique replicate id. PCR replicate counts for each unique replicate key will be summed at the level of this replicate ID. MLE estimates will also be performed at the level of this replicate ID, then compared according to grouping of the experiment key.

Optional fields:

- fastqR1 = If provided in the Sample Sheet, overwrites the default value (config['fastqdir']/{SampleID}_*_R1_*fastq.gz).
- fastqR2 = If provided in the Sample Sheet, overwrites the default value (config['fastqdir']/{SampleID}_*_R2_*fastq.gz).
- sortParamsFile = If provided in the Sample Sheet, overwrites the default value (config['sortparamsdir']/{Batch}_{SampleNumber}.csv).
- AmpliconSeq = Sequence of the genomic amplicon to align to. If provided in the Sample Sheet, overwrites the value in the Amplicon Table for this sample.
- GuideSpacer = Spacer of the gRNA used. If provided in the Sample Sheet, overwrites the value in the Amplicon Table for this sample.
- VariantID = Unique readable name of the variant / allele. If provided in the Sample Sheet, overwrites the value in the Variant Table for this sample.
- MappingSequence = Genomic sequence of this variant / allele + genomic context; must match the output of CRISPResso2. If provided in the Sample Sheet, overwrites the value in the Variant Table for this sample.
- RefAllele = TRUE/FALSE if this is (one of) the reference alleles. Used for some output plots.

Other columns can be present for storing meta information but are ignored.


### Input 2: Amplicon Table (AmpliconInfo.tsv)

The Amplicon Table lists details for the genomic PCR amplicons used in the experiment. Information from this file is pulled into the Sample Sheet by the 'AmpliconID' column. Note that the reads in the experiment should completely cover the sequence provided in column AmpliconSeq — otherwise CRISPResso2 will fail. If the sequencing reads do not entirely cover the amplicon, adjust AmpliconSeq to match the reads.

Required fields:

- AmpliconID = Arbitrary name of the amplicon.
- AmpliconSeq = Full genomic sequence to align to (generally ~300 bp for 2x150 Illumina sequencing).
- QuantificationWindowStart = Zero-based coordinate with respect to the start of the amplicon for quantifying reference allele.
- QuantificationWindowEnd = Zero-based coordinate with respect to the end of the amplicon for quantifying reference allele.
- ReferenceErrorThreshold = Integer indicating how many errors (mismatch/indel) are tolerable when inferring the reference allele.

Note: The quantification window should span the length of the amplicon to be assayed and over which background PCR/sequencing error is interpreted, ie. the region targeted for editing.


### Input 3: Variant Table (VariantList.tsv)

The Variant Table lists details for specific target variants/alleles in a given experiment.

Required fields:

- AmpliconID = Arbitrary name of the amplicon that matches AmpliconID in the provided amplicon table.
- VariantID = Unique readable name of the variant / allele.
- MappingSequence = Genomic sequence of this variant / allele + genomic context. We recommend padding the MappingSequence with ~5 bp of reference on either side of the variant introduced. For example, a 5-bp substitution should be padded with 5-bp of reference on either side (15 bp total length) to ensure that reads containing a match have the exact target edit without errors. The pipeline will search for matches to MappingSequence in the sequencing reads and count them for each specified variant.
- RefAllele = TRUE/FALSE if this is (one of) the reference alleles (FALSE for all target variants). Used for some output plots.


### Input 4: Sorting parameters files ({Batch}_{SampleNumber}.csv)

This file lists statistics and values derived from the FACS sort for each sample. The file names need to be named {Batch}_{SampleNumber}.csv and located in the config['sortparamsdir'] directory, or alternatively the filename listed explicitly in the Sample Sheet in a column called 'sortParamsFile'.

Required fields:

- Name = Gate name on the cytometer (may differ than the 'Barcode' chosen as a label).
- Barcode = Name of the sorted bin, needs to match "Bin" column in the Sample Sheet.
- Count = Number of cells sorted into this bin.
- Mean = Mean fluorescence values of cells sorted into this bin.
- Min = Minimum fluorescence value sorted into this bin (e.g., edge of the gate).
- Max = Maximum fluorescence value sorted into this bin (e.g., edge of the gate).

Required data:

- Total Sorted Population = The sorted bins should be subpopulations of the same larger population that encompasses all the sorted bins. For estimation purposes, we need information on the total number of cells in this population (ie. the number of cells captured in the sort plus the cells that were not sorted, if applicable). Label the 'Barcode' column for this population 'Total.'


### Input 5: Pipeline configuration file (config.json)

This file provides file paths for the required inputs and specifies specific parameters to use in the snakemake run. All paths are interpreted relative to the directory snakemake is launched from, or can be given as absolute paths.

Required fields:

- sample_sheet = Path to Sample Sheet.
- amplicon_info = Path to Amplicon Info table.
- variant_info = Path to Variant Info table.
- fastqdir = Path to directory containing FASTQ files.
- sortparamsdir = Path to directory containing FACS sort parameters files [not required for genotyping_only="True"].
- codedir = Path to the Variant-EFFECTS code (e.g. "Variant-EFFECTS/").
- genotyping_only = Set "True" to mark the workflow to process up to the point of aligning and quantifying variants, without attempting to calculate effect sizes via the maximum likelihood estimator. Must be given as a quoted string ("True"/"False"), not a JSON boolean.
- single_end = Set "True" if the data is single-end as opposed to paired-end reads.
- replicate_keycols = Comma-separated list of columns in the sample sheet used mark replicates (see Replicate Keys above).
- experiment_keycols = Comma-separated list of columns in the sample sheet used to mark different experiments (see Experiment Keys above).
- pooled = Set "True" when analyzing a pool of variants, "False" when analyzing a single variant.
- ff_tss_guide_kd = This value is used in conjunction with the parameter below to generate a scaling factor by which to scale the data by. We assume FlowFISH probesets have non-specific binding, creating a background level of fluorescence in a given cell. Perform a total KD experiment of the gene of interest and measure the effects in both qPCR and FF assays. The proportional difference between the two is the scaling factor we apply to the estimated effects. Set to 1 if unknown or if negligible background.
- qpcr_tss_guide_kd = See above. Set to 1 if unknown or if negligible background.
- crispresso_min_average_read_quality = Minimum average read quality passed to CRISPResso2 (e.g. 20).
- crispresso_min_single_bp_quality = Minimum single-bp quality passed to CRISPResso2 (e.g. 0).
- run_bowtie2 = Set false to omit the bowtie mapping step from the pipeline, which is included as an optional QC step. Must be given as a JSON boolean (false/true), lowercase and unquoted.

Optional fields:

- guide_counts_file = Path to the Guide Counts Table (see below).


### Input 6 (optional): Guide Counts Table (guide_counts.txt)

This file contains counts per pegRNAs from plasmid library sequencing. The first row of this file will be dropped by the pipeline, as the column index is used instead of the column name. In our guide counts table, the first row represents unmapped reads, which are not used by the pipeline (and so are dropped).

- Column 1 = Counts per pegRNA in the plasmid library pool.
- Column 2 = ID of the pegRNA or variant it introduces. This column should be consistent with the VariantID column in the Variant Table file.


## Outputs


### Structure

The snakemake workflow will produce a `results` directory containing several subfolders partitioned to describe individual contribution to the overall workflow. The main results are in `summary/`; the other folders can mostly be ignored.

- summary/ = Contains summary analyses for every experiment performed. This will be the most useful folder, and contains the subdirectories stats/ and correlation_plots/.
- crispresso/ = CRISPResso2 output files, including the per-sample allele frequency tables used to quantify editing.

The remaining folders (byPCRRep/, byExperimentRep/, variantCounts/, and aligned/ when run_bowtie2 is true) hold per-replicate intermediates and are not needed for interpreting the results.

### Key output files

The `results/summary` folder includes a metadata-integrated masterfile that integrates most of the meaningful metadata that went into calculating the effect size for each variant in each experimental replicate (`AllelicEffects.byExperimentRep.ExperimentIDReplicates.flat.tsv.gz`).

The `results/summary/stats` directory includes a summary file listing the mean effect of all filtered variants (col = Mean_Effect), as well as the statistical significance of the variant's effect (col = BH.p.value; `AllelicEffectsStats.tsv`). Mean_Effect is expressed as a fold change in gene expression relative to the reference allele, where 1 means no change (e.g., 0.9 means the effect allele leads to a 10% decrease in gene expression, and 1.1 a 10% increase).


| File | Contents |
| --- | --- |
| `stats/AllelicEffectsStats.tsv` | mean effect and significance per variant |
| `AllelicEffects.byExperimentRep.ExperimentIDReplicates.flat.tsv.gz` | MLE effects per variant per experimental replicate |
| `AllelicEffects.byPCRRep.ExperimentIDPCRRep.flat.tsv.gz` | MLE effects per PCR replicate |
| `DesiredVariants.editingRate.txt` | editing rate per sample for the target variants |
| `PCRReplicateCorrelations.tsv`, `PCRReplicateCorrelations.LowQualSamples.tsv`, `VariationVsAlleleFrequency.tsv` | PCR-replicate correlations and variance vs allele frequency |
| `alignment.counts.tsv` | bowtie2 alignment counts (only when `run_bowtie2` is true) |
| `VariantCounts.flat.tsv.gz`, `VariantCounts.matrix.tsv.gz` | variant counts per sample |
