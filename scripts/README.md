# Template script directory
### John Lemas
### 5-8-2026
---
This directory contains all scripts used to predict and verify lncRNAs in a given species. Each script pulls file paths from `config.sh` and runs commands through each of the 17 scripts with support from submit_lib.sh. Individual commands are run through each of the four pipeline stages dictated by the four submit shell scripts. Information about each of the individual scripts is listed in alphabetical order below.
---
### Contents
- [Alignment array](#alignment-array)
  - Array `SLURM` job that uses an sra list to align trimmed `fastq` files
- [BARRNAP](#barrnap)
  - Builds a custom rRNA database from the input genome
- [Build TPM matrix](#build-tpm-matrix)
  - Creates a tsv file with expression quantification information from stringtie quantify
- [CPAT plant](#cpat-plant)
  - Logistic regression Ml tool for lncRNA prediction
- [DIAMOND](#diamond)
  - protein database homology search to eliminate candidates
- [fastp](#fastp)
  - template `sbatch` script called by `fastp_wrapper.sh`
  - wrapper script to submit all raw `fastq` files for trimming
- [FEELnc](#feelnc)
  - Filter: Compares candidate sequences from StringTie to annotated mRNAs, and filters based on exon status and transcript length
  - Classifier: assigns genomic context to predictions based on proximety to annotated features
- [Finalize](#finalize)
  - Builds the final bed-style tsv with classification, tissue type, and expression information for each prediction
- [Genome generate](#genome-generate)
  - Indexes the reference genome for STAR read alignment
  - Designates intron limits for downstream read alignment
- [Intersect-classify](#intersect-classify)
  - Intersects IDs that pass each ML tool and pulls sequences and locations of supported lncRNA predictions.
- [lncBoost](#lncboost)
  -  XGBoost model - iterative ML 'gradient boosting' model
- [lncFinder](#lncfinder)
  - support vector machine (SVM) geometric Ml tool - good for finding patterns in nonlinear data
  - custom image, re-trained model, r script, and sbatch script for this step
- [QC](#qc)
  - Runs `FastQC` and `MultiQC` on raw input files, `Fastp` trimmed files, and `SortMeRNA` cleaned files
- [SortMeRNA](#sortmerna)
  - Filters out rRNA contamination in input raw reads
- [Stringtie](#stringtie)
  - Creates gtf for each fastq file and merges individual gtf files into one *de novo* transcriptome for the species
- [Track Predictions](#track-predictions)
  - Uses metadata to assign tissue type specificity to each predicted lncRNA
  - Can be run directly after StringTie on the entire candidate set
- [TE annotations](#te-annotations)
  - Run EDTA separately
  - Needed: *TEanno.gff3 and *TEanno.split.gff3
---
### Alignment array
INPUTS
- STAR indexed genome
- trimmed reads
- SRA accession list

COMMAND
```bash
STAR \
    --runThreadN $SLURM_CPUS_PER_TASK \
    --genomeDir $INDEX_DIR \
    --readFilesIn $READS \
    --readFilesCommand zcat \
    --outFileNamePrefix ${OUT_DIR}/${ID}_ \
    --outSAMtype BAM SortedByCoordinate \
    --outSAMattrIHstart 0 \
    --outSAMattributes NH HI AS nM NM \
    --outSAMstrandField intronMotif
```
FLAGS
 Flags
- outSAMattrIHstart 0
  - required for compatibility with certain older tools or specific pipelines that expect 0-based indexing for multi-mappers
- outSAMattributes
  - NH: Number of reported alignments for the query
  - HI: Query hit index (distinguishes multiple alignments of the same read)
  - AS: Alignment score
  - nM: Number of mismatches
  - NM: Edit distance to the reference (including insertions and deletions).
- outSAMstrandField
  - intronMotif is used for strand-specific RNA-seq data, which is common in eukaryotic transcriptomics
  - It helps STAR to correctly assign reads to the appropriate strand based on the presence of canonical splice motifs (GT/AG, GC/AG, AT/AC) at intron-exon boundaries
  - This is crucial for accurate gene expression quantification and downstream analyses.

SLURM NOTES
- cpus-per-task=8
- mem=64G
- time=07:00:00
  - based on 160 sra accessions
---
### BARRNAP
This tool is built into the SortMeRNA image and is used to create a species-specific rRNA filter that SortMeRNA uses alongside the default rRNA database. IWGC assemblies do not have plastid or mitochondrial genomes, so these rRNA sequences are more difficult to filter out. \
*It is typical for these custom databases to capture very little rRNA sequences after filtering with SortMeRNA* \
INPUTS
- reference genome assembly

COMMAND
```bash
barrnap \
    --kingdom "${kingdom}" \
    --threads "${THREADS}" \
    --outseq "${out_fasta}" \
    "${GENOME}" \
    > "${OUTDIR}/${name}_${kingdom}_rrna.gff"
```
FLAGS
- --kingdom
  - barrnap database selection (euk, bac, mito)
- --threads
  - barrnap runs pretty efficiantly. 8 is enough for most genomes
- --outseq
  - rRNA fasta file with matches to the kingdom database

NOTES
- very fast
  - 8 cpu, 16 G and 30 min for G. max
---
### Build TPM matrix
*This script uses `def_files/parse_tpm_matrix.R` through the `iwgc_lnc.sif` image* \

INPUTS
- StringTie quantify results for all input libraries

```bash
singularity run $IMAGE tpm \
    -q "$QUANT_DIR" \
    -c "$CANDIDATES_GTF" \
    -m "$METADATA" \
    -o "$OUT_PREFIX"
```

FLAGS
- -q
  -Stringtie quantify directory for sample
- -c
  - full lncRNA candidates file from StringTie 
- -m
  - metadata file (with tissue type column if applicable)
---
### CPAT plant
Model: Logistic regression
- maps features to a sigmoid curve to output a probability between 0 and 1
- simplest model while still considered ML

INPUTS:
1. Image
2. fasta file of candidate sequences
3. hexamer table from Plant-LncPipe github: 
  - `/base/dir/Plant-LncRNA-pipeline-v2/Model/Plant_Hexamer.tsv`
4. logistic regression R data from Plant-LncPipe github
  - `/base/dir/Plant-LncRNA-pipeline-v2/Model/Plant.logit.RData`
5. output file

COMMAND:
```bash
singularity exec $IMAGE cpat.py -x $HEX -d $LOGIT -g $SEQS -o $OUT_ALL
```
SLURM NOTES:
- 32 G
- 16 cpus-per-task
- 2 hours for soy
---
### DIAMOND
Double checks that any candidate transcripts do not match any known protein coding transcripts. See main `README.md` for database set-up.

INPUTS
1. FEELnc filter outputs (default mode)
2. output file path
3. database path

COMMAND
```bash
singularity exec -B "$BIND_DIR" "$IMG" \
  diamond blastx --threads $SLURM_CPUS_PER_TASK -d $DB \
	-q $INPUT -o $OUTPUT --outfmt 6 --sensitive \
	--max-target-seqs 1 --evalue 1e-5
```
FLAGS
- outfmt 6
  - creates a tsv file instead of a long human readable text file
- sensitive
  - diamond uses a 'seed' method to find matches
  - it is fast but might miss distant homologs
  - this flags tells it to use a more complex seeding strategy to find matches that are more divergent
  - if a transcript is acutally a degraded protein coding gene or other type of artefact this will hopefully catch it
- match-target-seqs 1
  - only reports the single best hit from matched in the db
	reduces output file size
- evalue 1e-5
  - e value: expectation value- is this hit just a random alignment or an actual hit? Lower expectation, lower value
  - currently set to a moderately strict threshold 

SLURM NOTES
- 32 cpus-per-task
- 64 G
- 2 hours for soy (works surprisingly fast- like, minutes)

*Additional databases may improve homology searches.*
---
### fastp
Cleans up raw `fastq` files. Trimmed reads are placed in the `species/03_outputs/01_fastp` directory. Double check that the array field in the SLURM parameters correctly reflects the number of accessions, and that the file paths for the species in question are correct. Also, make sure that the original file name is column one of the metadata file, and that the new descriptive names are in column two. Descriptive names will be carried from here through the pipeline.

INPUTS
- Raw `fastq` files from `prefetch_array.sb`
- SRA accession list
- Output directory for trimmed reads

COMMAND
```bash
singularity exec -B "$BIND_DIR" "$IMG" fastp \
      -i "${IN_DIR}/${OLD_ID}_1.fastq.gz" \
      -I "${IN_DIR}/${OLD_ID}_2.fastq.gz" \
      -o "${OUT_DIR}/${NEW_ID}_1_trim.fastq.gz" \
      -O "${OUT_DIR}/${NEW_ID}_2_trim.fastq.gz" \
      --detect_adapter_for_pe \
      --thread 8 -x -g \
      --html "${OUT_DIR}/${NEW_ID}_fastp.html" \
      --json "${OUT_DIR}/${NEW_ID}_fastp.json"
```
FLAGS

NOTES
This script was heavily adapted to handle messy SRA data in five separate species. A simpler version of the script will come with knowledge of the input library method. However, in its current orientation it should handle most standard `fastq` file names.

---
### FEELnc
`codpot.py` model: Decision tree ensemble
- builds hundreds of decision trees. each tree looks at a random subset of data and votes on whether a transcript is coding or noncoding
- the final result is the majority vote of all trees
- does so by either using a known set of lncRNAs or through `shuffle` mode where CDS sequences are shuffled to create a mock noncoding training set that reflects the species in question. 

*This pipeline only uses FEELnc filter and classify and does not employ this model for lncRNA prediction.*

INPUTS:
1. Image
2. Input gtf file of full set of lncRNA candidates
3. reference mRNA-only annotation file
4. output file designation
5. gitcloned FEELnc directory

COMMAND:
```bash
singularity exec -B "$BIND_DIR" "$IMAGE" \
        env LC_ALL=C PERL5LIB="${FEELNC_DIR}/lib" \
        perl ${FEELNC_DIR}/scripts/FEELnc_filter.pl \
        -i "$in" \
        -a "$REF_ANN" \
        --monoex="$monoex" -s 200 -p 20 > "${out}.partial"
```
FLAGS:
- env
  - makes sure to call the correct perl library; essential for hpcc
- monoex="$monoex"
  - this setting is operated through the fourth column of the metadata file. If libraries are stranded FEELnc filter keeps antisense monoexonic transcripts. Intergenic monoexonic transcripts are filtered out.
- s 200
  - sets a transcripts size threashold to 200; a common value in lncRNA papers
- p 20
  - parallel threads to use

SLURM NOTES
- 64 G memory
- 20 cpus-per-task
- 4 hours for the 98,984 soy candidates

NOTES \
This step serves to cut the initial set of candidate sequences, and uses updated logic to detect strand-orientation from the metadata file (if recorded- see main RERADME). FEELnc sequences are fed into CPAT and lncBoost before final filtering with lncFinder and the retrained model that supports secondary structure mode.

---
### Finalize
This script takes in the final list of stringtie IDs that passed all filters and models, selects the longest isoform, and integrates metadata and TE annotations.

Inputs:
- final list of stringtie IDs

COMMANDS:
```bash
# gtf_subset IDLIST GTF -> GTF lines whose transcript_id is in IDLIST (exact, case-insensitive like 16)
gtf_subset() {
    awk -F'\t' "$AWK_FUNCS"' NR==FNR{keep[tolower($1)]=1; next} /^#/{next} (tolower(attr("transcript_id")) in keep)' "$1" "$2"
}
# Pull all isoforms
gtf_subset "${FINAL_WORK}/${SPEC}_final_ids.txt" "$CANDIDATES_GTF" > "$FINAL_ALL_GTF"
singularity exec -B "$BIND_DIR" "$SEQKIT_IMG" \
  seqkit grep -i -f "${FINAL_WORK}/${SPEC}_final_ids.txt" "$CANDIDATES_FASTA" \
  > "$FINAL_ALL_FASTA"

# shell scripting to collapses isoforms to longest candidate per loci
# Build the table
{
    printf 'Transcript_ID\tLocus\tLength\tN_passing_isoforms\tRepresentative\n'
    awk -F'\t' -v OFS='\t' "$AWK_FUNCS"'
        $3=="transcript" || $3=="exon" {
            tid = attr("transcript_id"); if (tid == "") next
            if ($3 == "transcript") {
                gid = attr("gene_id"); if (gid == "") { gid = tid; sub(/\.[0-9]+$/, "", gid) }
                gene[tid] = gid
            } else {
                len[tid] += $5 - $4 + 1
            }
        }
        END {
            for (t in gene) {
                g = gene[t]; n[g]++
                if (!(g in best) || len[t] > len[best[g]] || (len[t] == len[best[g]] && t < best[g])) best[g] = t
            }
            for (t in gene) { g = gene[t]; print t, g, len[t] + 0, n[g], (best[g] == t ? 1 : 0) }
        }' "$FINAL_ALL_GTF" | sort -t $'\t' -k2,2V -k1,1V
} > "$FINAL_ISOFORM_TABLE"

# Pull collapsed isoform using IDs
awk -F'\t' 'NR>1 && $5==1 {print $1}' "$FINAL_ISOFORM_TABLE" > "${FINAL_WORK}/${SPEC}_collapsed_ids.txt"
N_LOCI=$(wc -l < "${FINAL_WORK}/${SPEC}_collapsed_ids.txt")

gtf_subset "${FINAL_WORK}/${SPEC}_collapsed_ids.txt" "$FINAL_ALL_GTF" > "$FINAL_COL_GTF"
singularity exec -B "$BIND_DIR" "$SEQKIT_IMG" \
  seqkit grep -i -f "${FINAL_WORK}/${SPEC}_collapsed_ids.txt" "$FINAL_ALL_FASTA" \
  > "$FINAL_COL_FASTA"

# Run FEELnc classify on final outputs
singularity exec \
  --env PERL5LIB="${FEELNC_HOME}/lib" \
  "$FEELNC_SIF" \
  perl "${FEELNC_HOME}/scripts/FEELnc_classifier.pl" \
    -i "$LNC_GTF" \
    -a "$REF_ANN" \
    -w 10000 \
    -m 100000 \
    -v 1 > "${FINAL_WORK}/${SPEC}_lncRNA_classes.txt"

# Intersect TE annotations via iwgc_lnc container
singularity run "$IWGC_IMG" intersect_te -g "$TE_GFF3" -t "$LNC_GTF" -o "$FINAL_WORK"

# Build the final annotation file using the iwgc_lnc container
singularity run "$IWGC_IMG" finalize -d "$FINAL_WORK" -o "$TEMP_TSV" --expr_out "$TEMP_EXPR" -p "$SPEC" \
    -t "$TRACKING_SUMMARY" -m "$METADATA" --tpm_matrix "$TPM_MATRIX" --tpm_summary "$TPM_SUMMARY" \
    --min_stranded_samples "$MIN_STRANDED_SAMPLES"
```
FLAGS (FEELnc classify)
- -i
  - final lncRNA output gtf file
- -a
  - reference mRNA annotation file
- -w
  - the size, in nucleotides, of the window around each lncRNA that is searched for partner transcripts.
- -m
  - the maximal window size during the "expansion process" (the window grows from -w up to this cap when no partner is found).
- -v
  - increase verbosity
NOTES \
Several of these steps employ various R scripts that are built into the iwgc_lnc container. This was done to increase protability and repeatability of this pipeline. The original R scripts are included in `def_files` for the users reference. 
---
### Genome generate
INPUTS
- Reference genome
  - `species/01_inputs/species.chromosomes.fa`
- Reference annotation 
  - `species/01_inputs/species_mRNA.gtf
- Index directory path

COMMAND
```bash
STAR \
     --runMode genomeGenerate \
     --runThreadN $SLURM_CPUS_PER_TASK \
     --genomeDir $INDEX \
     --genomeFastaFiles $GENOME \
     --sjdbGTFfile $ANNO \
     --sjdbGTFtagExonParentTranscript Parent \
     --sjdbOverhang 99 \
     --genomeSAindexNbases 13
```
FLAGS
- -runMode genomeGenerate
- -sjdbGTFtagExonParentTranscript Parent
- -sjdbOverhang 99
- -genomeSAindexNbases 13
NOTES

---
### Intersect-classify
Multiple steps for this script:
1. Intersect IDs
  - Intersects predicted lncRNA IDs from the four tools
  - Calls `intersect_ids.r` in the `iwgc_lnc` image
2. Pull seqs and gtf
  - Outputs final predicted lncRNAs in `fasta` and `gtf` format
3. Classify lncRNA predictions
  - runs `FEELnc_classifier.pl` through the `FEELnc` image
  - Calls `classifications.r` in the `rbio_tools` image
4. Intersect TEs
  - Intersects predictions with annotated TEs
  - Calls `intersect_lncRNA_TE.r` in the `rbio_tools` image

INPUTS \
Designed to accept at least two outputs from any of the four tools. Fewer pipeline tools from the entire ensemble can be run if desired, or if a tool/model is not working. 

- FEELnc output
  - accepts either the raw `gtf` file or an indexed list of IDs
- `CPAT` output in `tsv` format
- `lncBoost` output in `tsv` format
- `lncFinder` output in `csv` format
- `DIAMOND` output in `tsv` format
- TE annotations
- Tissue tracking summary from `track_preds.sb`


COMMAND
```bash
singularity run $IMAGE \
-f $FEELnc \
-c $CPAT \
-l $lncFinder \
-b $lncBoost \
-d $DIAMOND \
-o $OUTPFX
```
FLAGS

NOTES
4 G mem, 1 hour, 4 threads
---
### lncBoost
Model: XGBoost
- the iterative ML
- 'Gradient boosting' model
  - like random forest, but instead of making them all at once it makes them one by one
  - each new tree is designed to fix the 'errors' of the previous trees
  - currently one of the most powerful 'tabular' Ml tools in existence

INPUTS:
1. Image
2. path to script directory from Plant-LncPipe github
  - `/base/dir/Plant-LncRNA-pipeline-v2/Script`
3. path to model from Plant-LncPipe github
  - `/base/dir/Plant-LncRNA-pipeline-v2/Model/PlantLncBoost_model.cb`
4. fasta file of candidate sequences
5. output directory
  - makes two files. where do you want them
6. output features.csv file
7. output predictions.txt file
  - uses features to make predictions

COMMANDS:
1. feature extraction
```bash
singularity exec -B /mnt/scratch/lemasjoh $IMAGE \
    python3 ${SCRIPT_DIR}/Feature_extraction.py -i $INPUT_FASTA -o $FEATURE_CSV
```

FLAGS:
`${SCRIPT_DIR}` is the path to script directory from Plant-LncPipe github

2. prediction
```bash
singularity exec -B /mnt/scratch/lemasjoh $IMAGE \
    python3 ${SCRIPT_DIR}/PlantLncBoost_prediction.py \
    -i $FEATURE_CSV \
    -m $MODEL \
    -o $FINAL_RESULTS \
    -t 0.5
```
FLAGS:
`${SCRIPT_DIR}`
	path to script directory from Plant-LncPipe github
- i
  - input fasta
- m 
  - path to model from Plant-LncPipe github
- o
  - path to predictions.txt
- t 0.5
  - sets the threshold
  - lncBoost doesnt just 1 or 0 predictions, it assigns probability score between 0 and 1
	  - 0.5 means if 50% probability or higher, call it a lncRNA
  - standard, neutral decision for binary classification
	ok in this case because of the ensemble of Ml tools used in this pipeline
  - dont want one tool to filter out possibilities that other tools thought were lncRNAs

SLURM NOTES
- 20 cpus-per-task
- 64 G
- 4 hours for soy
---
### lncFinder
Model: support vector machine (SVM)
- the geometric ML
- plots transcripts as dots in high-dimensional space
- attempts to find the hyperplane (perfect boundary line) that creates the widest possible gap between the coding dots and noncoding dots
- good at finding patterns in nonlinear data

SIDE NOTE! different than other models. Run it with the rbio_tools image
- The authors of Plant-LncPipe have an R script in the Scripts directory that runs lncFinder
- I didn't like it so Gemini and I rewrote it to work with the custom rbio_tools image I wanted to use
- also, as I eventually discovered through much agony, the model that the Plant-LncPipe authors provide for lncFinder is broken/disfunctional
- luckily, lncFinder has a built in model that was trained on wheat data. use this model instead
- This script call viennaRNA to fold each candidate. All of the dependancies are built into rbio_tools
	
INPUTS:
1. candidate fasta sequences
2. path to output csv file

COMMAND (in the R script):
```bash
singularity run \
    --bind /mnt/scratch/lemasjoh \
    "$IMAGE" lnc_predict \
    --fasta "$INPUT_FASTA" \
    --out "$OUTPUT_CSV" \
    --cores "$SLURM_CPUS_PER_TASK" \
    --model "$MODEL_TYPE"

```

FLAGS:
- --bind
  - bind the path to the project root
- --fasta
  - candidate sequences in fasta format
- --out
  - output directory path with file name
- --cores
  - resource allocation
- --model
  - Passes the selected model type to `lncFinder()`
  - use 'wheat' for all plant species- the only others are human and mouse

NOTES
- Baking the R scripts into rbio_tools makes these runs much easier. Singularity passes these variables directly to the R script eliminating the need to change file paths within the R script itself.
- 32 cpus-per-task
- 64 G
- 12 hours
  - HUGE NOTE: folding cnadidate sequences takes a lot of time
  - tried separating these tasks but `lncFinder()` is really picky about folded input format

---
### QC
INPUTS
- Raw fastq samples from sequencing facility
- Trimmed fastq samples from `fastp.sb`
- Clean fastq output from `sortmerna.sb`

COMMAND
```bash
# General fasp command (not needed for trimmed reads)
ml load FastQC
fastqc -t 8 -o "${OUT_RAW}" "${IN_RAW}"/*.gz

# General multiqc command
ml load MultiQC
multiqc "${OUT_RAW}" -n "raw_report" -o "${OUT_RAW}" --no-data-dir
```
FLAGS
- -n
  - prefix for the report file
- -o
  - output directory
- --no-data-dir
  - skips the default data directory output
NOTES
This step is used to track not only sequence quality but also library prep via ribosomal depletion. SortMeRNA has strict matching thresholds, so read libraries in the `clean_reads` directory will generall drop significantly if ribosomal depletion was not effective.
### SortMeRNA
INPUTS
- `barrnap` custom rDNA library and default SortMeRNA database
- trimmed reads from pastp

COMMAND
```bash
sortmerna \
     --ref ${DEFAULT} \
     --ref ${CUSTOM} \
     --reads "${IN_DIR}/${NEW_ID}_1_trim.fastq.gz" \
     --reads "${IN_DIR}/${NEW_ID}_2_trim.fastq.gz" \
     --workdir "$WORKDIR" \
     --aligned "${RRNA_DIR}/${NEW_ID}_pe_rRNA" \
     --other "${CLEAN_DIR}/${NEW_ID}_pe_non_rRNA" \
     --paired_in \
     --out2 \
     --fastx \
     --threads "$THREADS"
```

FLAGS
- --ref
  - Path to the database for the run. Can use multiple databases via duplicate calls
- --reads
  - Path to trimmed fastq files
- --workdir
  - Path for SortMeRNA temporary working directories. One directory is generated for each sample.
- --aligned
  - File prefix for reads that match the rRNA database(s)
- --other
  - File prefix for reads that did not match the database(s)
- --paired_in
  - Include for paired end reads
- --out2
  - maintain paired-end read format in output files instead of collapsing them
- --fastx
  - output the same file format as input (fasta or fastq) instead of alignment files
- --threads
  - parallel cores to use
NOTES
- This is the longest step in the pipeline next to `lncFinder`
- rRNA contamination is the biggest hurdle we have to navigate with lncRNA prediction
- The combination of barrnap and sortmeRNA should handle most of the rRNA filtering, but downstream predictions should be scrutinized accordingly
---

### Stringtie
1. Stringtie transcriptome assembly
2. raw candidate discovery
3. transcript quantification

1. `stringtie_assemble.sb` \
INPUTS
- metadata file
- STAR bam files
- reference `GTF` 

COMMAND
```bash
stringtie \
    ${BAM_DIR}/${ID}_Aligned.sortedByCoord.out.bam \
    -G $REF_GTF \
    -p $SLURM_CPUS_PER_TASK \
    -m 200 \
    -j 2 \
    -o ${OUT_DIR}/${ID}_assembled.gtf"
```
FLAGS
- -G
  - reference GTF file
- -p
  - threads
- -m
  - minimum length threshold
- -j
  - Minimum junction coverage (higher = fewer false positives)
- -o
  - output file

2. `stringtie_merge.sb` \
INPUTS
- species metadata file
- assembled gtf files
- reference `GTF` and `FASTA` files
- output file paths
COMMAND
```bash
# Run the merge command
stringtie --merge -G $REF_GTF -m 200 -o $OUT_GTF ${gtf_filePath[*]}

# Extract the transcript sequences from the master GTF file
grep 'transcript_id "MSTRG' $OUT_GTF > $CAN_GTF
gffread -w $SEQ_OUT -g $GENOME $CAN_GTF
```

3. `stringtie_quantify.sb` \
INPUTS
- BAM file
- merged gtf file
- strand specific flag from metadata file
```bash
singularity exec -B "$BIND_DIR" "$IMG" \
  stringtie \
    ${BAM_DIR}/${ID}_Aligned.sortedByCoord.out.bam \
    -e -B \
    -G $MERGED_GTF \
    ${STRAND_FLAG} \
    -p $SLURM_CPUS_PER_TASK \
    -o ${OUT_DIR}/${ID}_quant.gtf"
```
NOTES
- assembly runs as an array job using the metadata to build the array
- merge combines *de novo* transcriptome assembly and candidate feature extraction
- quantify counts TPM for all raw stringtie candidates which is used to create an expression atlas alongside the tissue-type metadata. *TPM is also an effective method for filtering out potential false positives*
---
### TE annotations
Transposable element annotations from Extensive Denovo TE Annotator (EDTA 1.9.6) are used in this pipeline. The two files used are:
- *TEanno.gff3
  - The full homology-based and structural annotations for the species
  - Contains additional child features that will increase lncRNA/TE overlap. See below.
-  *TEanno.split.gff3
  - EDTA splits elements into non-overlapping features (Better for visualization or plotting density)

Move these two files into species/01_inputs and clean the *TEanno.gff3 file for downstream intersection:
```bash
# Deduplicate by removing child features for more robust intersection results
# species_TE.gff3 is used by intersect_classify.sb
awk -F'\t' '/^#/ || $3 !~ /^(repeat_region|long_terminal_repeat|target_site_duplication)$/' species/01_inputs/*TEanno.gff3 > species/01_inputs/species_TE.gff3
```
---