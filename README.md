# IWGC 2.0 lncRNA Prediction
## Expanding annotations for non-model plants
### John Lemas
### 5-6-2025
---
## Citation
 Much of this pipeline was originally developed by Xue-Chan Tian *et al*: \
 Original publication: [DOI](https://doi.org/10.1093/hr/uhae041) \
 Author GitHub:
- [Plant-LncPipe-v2](https://github.com/xuechantian/Plant-LncRNA-pipeline-v2)
- [LncRNA-retraining](https://github.com/xuechantian/LncRNA-retraining)
 
---
### Table of contents
- [General overview](#general-overview)
- [Working Directory](#working-directory)
- [Gathering inputs](#gathering-inputs)
- [Set up](#set-up)
- [Running the pipeline](#running-the-pipeline)

---
## General overview
0. Gather input read libraries, a reference genome and assembly, and a metadata file
  - If using SRA, see [lncRNA_MetDev](https://github.com/JohnLemas/lncRNA_MetDev)
1. Raw data to alignment
  - Trim raw input reads for alignment
  - Prep the reference genome assembly and pull mRNA annotations
  - Filter out potential rRNA reads
  - Align using STAR
2. Stringtie
  - Assemble sample-specific gtf files from input BAM files
  - Quantify expression per sample
  - Merge assemblies into a master reference-guided *de novo* transcriptome
  - Track sample tissue type for downstream annotation
3. Model prediction
  - Filter raw candidate set from StringTie using FEELnc filter
  - Run filtered candidate set through CPAT, lncBooost, and DIAMOND
  - Finalize candidate set with lncFinder
4. Finalize
  - Pulls sequences and locations of final predictions using IDs that survived filters and models
  - Incorporates quantification information for each prediction
  - Add tissue-type annotations 
  - Uses FEELnc classify to assign potentially relavent genomic annotations to predictions
  - Adds note about support for any monoexonic transcripts
 ---
## Working Directory
- def_files
  - definition files to create necessary images for each tool
  - R scripts that were incorporated into the `iwgc_lnc` image
  - README outlining sources for each of the public tools used in the pipeline
- scripts
  - `config.sh` source script that defines the project root directory as well as input and output files
  - one submit shell script for each of the four pipeline phases
  - `submit_lib.sh` support shell commands for the individual submit scripts
  - the main sbatch script templates called by the submit shell scripts
- model
  - `.rds` and `RData` model files for `lncFinder` and `CPAT`
  - These model were reconfigured from [LncRNA-retraining](https://github.com/xuechantian/LncRNA-retraining) and [Plant-LncPipe-v2](https://github.com/xuechantian/Plant-LncRNA-pipeline-v2) for use in this pipeline
- databases
  - uniprot_db
  - sortmerna_db
- species
  - 01_inputs
    - Sample metadata
    - reference genome and annotation
    - TE annotations
    - `raw_fastq` directory with input libraries
  - 02_scripts
    - edited `config.sh` file
    - `*sb` and `*sh` scripts copied from parent script directory
  - 03_outputs
    - all pipeline output directories
 ---
## Gathering inputs
- IWGC reference genome assembly and annotation file
- strand-specific rRNA depleted input fastq libraries
- Necessary custom or public images
  - Build custom containers using def files
  - pull public images using `def_files/README.sh`
- Create the working directory for the species
  - `mkdir species && cd species` 
  - `mkdir 01_inputs 02_scripts 03_outputs logs`
  - Copy `*sh` and `*sb` scripts into `species/02_scripts` and fill in `config.sh`
---
## Set up
### Curate the metadata file
**This may be the most important step to the entire prediction pipeline.** \
lncRNAs are highly context specific, so the more metadata that is obtainable the better. Spend adequate time on this step to ensure that downstream predictions are accurate and consistent.
 
 This file needs to be organized as follows:
- Column 1:
  - Raw library sample name (base name only; no paired end designation or file extension)
- Column 2:
  - Unique library ID that is more biologically informative
  - Example (join using an underscore)
    - Tissue abbreviation (lf for leaf, sd for seed, flw for flower, etcetera)
    - Any treatment condition (ctl for control, nacl for salt, hot for high temperature, etcetera)
    - replicate number
    - lf_nacl_24hat_2
  - These names are incorporated into the final outputs allowing for quick reference to prediction biological context, so inlcude as much information as possible
- Column 3:
  - Expanded tissue type, used to track original tissue specificity for each prediction
  - 'Leaf', 'Flower', 'Seedling', etcetera
- Column 4:
  - Expanded treatment information or sample biological context (if applicable)
- Column 5:
  - Input library strandedness
  - R-stranded, F-stranded, or unstranded
  - Used to evaluate support for any monoexonic prediction
  - If the status of the input library is unknown, leave this feild blank until after phase 1, then use the output BAM files to measure strandedness (see below)
---
### Prepare the reference genome assembly
This step ensures that the reference genome and annotation are consistent and that specific features of interest to this pipeline are pulled from the genome consistently and correctly.

1. Gather the weed genome of interest from the IWGC 2.0 project
2. Edit and run `prep_reference.sb` to reflect your species
  - This script was originally designed to polish genomes downloaded through NCBI datasets-cli
  - It has been adapted to most genome assemblies
  - It is intended to ensure that
    - The genome and annotation files agree on chromosome designation
    - Extra non-nuclear or draft scaffolds are optionally removed
    - AGAT double checks parent-child feature relationships and fills in gaps
    - AGAT correctly pulls the mRNA and any existing lncRNA annotations from the annotation file
  - Mainly, it outputs the genome and mRNA files read in by the pipeline \
*Everything else is handled by the four submit shell scripts*


### Create the UniProt database for DIAMOND:
```bash
# Download the latest UniProt database release
# Start from the project base
source 02_scripts/config.sh
cd databases
mkdir uniprot_db && cd uniprot_db
wget https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz

# Expand the file
gunzip uniprot_sprot.fasta.gz

# Use DIAMOND to make the reference database
singularity exec -B ${BIND_DIR} ${DIAMOND_SIF} diamond makedb --in uniprot_sprot.fasta -d ${DIAMOND_DB}
```
---
### Create the SortMeRNA database
```bash
# Grab the default SMR database
mkdir databases/sortmerna_db && cd databases/sortmerna_db
wget https://github.com/biocore/sortmerna/releases/download/v6.0.2/smr_v6.0.2_default_db.fasta.gz
gunzip smr_v6.0.2_default_db.fasta.gz
```
## Running the pipeline
**Detailed notes on each step can be found in `scripts/README.md`**

Once all the inputs have been gathered and the species working directory is created, the order of operations is as follows:

### Phase 1: Raw to alignment
```bash
cd species/02_scripts

# Ensure all inputs are present
bash submit_1_raw_to_alignment.sh --dry-run

# Run the first set of phase 1 then rerun to continue through as outputs are generated
bash submit_1_raw_to_alignment.sh
```
1. First submit
  - `QC.sb` (raw read libraries)
  - `fastp.sb`
  - `barrnap.sb`
2. Second submit
  - `QC.sb` (trimmed read libraries)
  - `sortmerna.sb` (**long step**)
3. Third submit
  - `QC.sb` (clean read libraries)
  - `alignment_array.sb`

### Optional step to include supported antisense monoexonic transcripts
**If the strand-specificity of the input libraries is known this step can be skipped.** \
 FEELnc filter uses stranded library metadata to include NAT transcripts that overlap annotated mRNAs. **Without stranded libraries these predictions are not based in evidence.** The default run filters out all unstranded monoexonic alignments. If the library prep method (R-stranded, F-stranded, unstranded) is unknown it should be measured using the output BAM files from the final step of phase 1. If there is any doubt about the status of the input libraries they should be measured here, and associated metadata should be incorporated into the `species/01_inputs/species_metadata.txt` file. 

Dependencies:
- RSeQC
- ucsc-gtftogenepred 
- ucsc-genepredtobed
- ucsc-gff3togenepred

```bash
# Source the config file from the project root
source species/02_scripts/config.sh

# 1. Install via conda
conda install -c bioconda ucsc-gtftogenepred ucsc-genepredtobed ucsc-gff3togenepred rseqc
# Create a working directory
mkdir species/01_inputs/measure_strand && cd species/01_inputs/measure_strand

# 2. Prepare the reference annotation (Use the original BRAKER4 annotation, not species_mRNA.gtf)
# For gff3:
gff3ToGenePred ../annotation.gff3 annotation.genePred
genePredToBed annotation.genePred annotation.bed12
# For gtf:
gtfToGenePred -genePredExt annotation.gtf annotation.genePred
genePredToBed annotation.genePred annotation.bed12

# 3. Measure stranded library orientation
infer_experiment.py -r annotation.bed12 -i ${STAR_DIR}/sample_Aligned.sortedByCoord.out.bam -s 200000
```

Results:
- Single-end libraries:
  - ~50/50 → unstranded
  - Mostly ++,-- → forward stranded (reads match the gene's strand; featureCounts -s 1, HTSeq yes)
  - Mostly +-,-+ → reverse stranded (dUTP/Illumina TruSeq stranded; featureCounts -s 2, HTSeq reverse)
- Paired-end libraries
  - ~50/50 → unstranded
  - Mostly 1++,1--,2+-,2-+ → forward stranded
  - Mostly 1+-,1-+,2++,2-- → reverse stranded

After measuring, place the respective label into the fourth column of the metadata file (R-stranded, F-stranded, unstranded). You will only need to measure a few samples from each sequencing run. If you are using public data it is *strongly encouraged* to measure library strandedness as reported public metadata is often uneven, missing, or wrong. Three replicates per bioproject accession should suffice to determine the chosen library prep method for the input sequences.

### Phase 2: StringTie
```bash
cd species/02_scripts

# Check that previous outputs are present
bash submit_2_stringtie.sh --dry-run

# Run through each step
bash submit_2_stringtie.sh
```
1. First submit
  - `stringtie_assemble.sb`
2. Second submit
  - `stringtie_merge.sb`
3. Thrid submit
  - `stringtie_quantify.sb`
  - `build_tpm_matrix.sb`
4. Fourth submit
  - `track_preds.sb`


Once the merge step is complete, the output `gtf` file contains all of the aligned sequence locations and any information about an overlapping mRNA in that region. `stringtie_merge.sb` combines all of the individual assembled transcriptomes into one master transcriptome, renames all of the StringTie IDs in order, and uses SeqKit to pull the full unfiltered reference candidate sequences out of the master set. `species_candidates.gtf` and `species_candidates.fasta` contain location and sequence information for all of the novel isoforms that did not overlap a feature in the mRNA annotation file.

### Phase 3: Filter and Model Predictions
**The two final phases can be run in two separate modes, default and all** \
**Default mode:** \
Stringtie candidates are filtered through FEELnc, run through Diamond, CPAT, and lncBoost, then run through lncFinder last. lncFinder folds each input candidate sequence, so the default mode significantly cuts compute time. \
**MODEL_MODE=all** \
In default mode, each model does not see every stringtie candidate sequence. If the user is interested in comparing each of the three models against each other, against the BRAKER4 lncRNA predictions (from FEELnc codpot), or any other benchmarking set, phases 3 and 4 should be run through `MODEL_MODE=all`. This setting runs the raw stringtie candidates concurrently through all filtering and prediction tools, then intersects the results and keeps only those candidates that pass all five (the filter, three ML models, and homology search). This run mode also outputs lists of stringtie IDs that pass each of the individual filters for the users reference. \
**If the user is interested in comparing results from both modes, the last two phases of the pipeline can be submitted in both modes concurrently as the outputs are saved in separate directories so that files do not get overwritten.** \
*Note that the final predictions from both modes are conserved, but the default mode significantly reduces compute time*
```bash
# DEFAULT MODE
cd species/02_scripts

# Check that previous outputs are present
bash submit_3_model_predictions.sh --dry-run

# Run through each step
bash submit_3_model_predictions.sh

# MODEL_MODE=all
cd species/02_scripts

# Check that previous outputs are present
MODEL_MODE=all bash submit_3_model_predictions.sh --dry-run

# Run through each step
MODEL_MODE=all bash submit_3_model_predictions.sh
```
1. First submit 
  - `FEELnc_filter.sb`
2. Second submit
  - `cpat.sb`
  - `lncBoost.sb`
  - `DIAMOND.sb`
3. Third submit
  - `lncFinder.sb`

**NOTE**:`FEELnc_filter.sb` trims the raw StringTie candidates based on exon status and transcript length. This step requires stranded metadata in column four of the `species_metadata.txt` file. *If that step was skipped all input read libraries will be assumed to be unstranded* and `FEELnc_filter.sb` will remove all monoexonic transcripts.  

### Phase 4: Finalized lncRNA predictions
```bash
# DEFAULT MODE
cd species/02_scripts

# Check that previous outputs are present
bash submit_4_final_outputs.sh --dry-run

# Run through each step
bash submit_4_final_outputs.sh

# MODEL_MODE=all
cd species/02_scripts

# Check that previous outputs are present
MODEL_MODE=all bash submit_4_final_outputs.sh --dry-run

# Run through each step
MODEL_MODE=all bash submit_4_final_outputs.sh
```
1. First submit
  - `intersect_classify.sb`
2. Second submit
  - `finalize.sb`

The first submit outputs `fasta` and `gtf` files for all predicted isoforms and for collapsed isoform predictions (longest transcript). The second submit finalizes the classifications and builds tsv files with relavent annotation and expression information using the tissue type and unique IDs present in `species/01_inputs/species_metadata.txt`.

**Final predictions should be considered as such, and relationships between predicted features and other genomic features should be investigated accordingly. These predictions should primarily be used to design low-throughout validation experiemnts before drawing any biological conclusions.**
---