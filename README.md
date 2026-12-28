# Annotation-Toolkit

Annotate a nuclear assembly with RNA and protein evidence, combine it with a mitochondrial annotation, and export gene, transcript, CDS and protein FASTAs. The toolkit has been used with beltfish, two tilapia strains, Asian hard clam and Japanese eel.

- [Run the Snakemake pipeline](#run-the-snakemake-pipeline) for repeat masking through structural and functional annotation.
- [Run individual scripts](#run-individual-scripts) to start from reads, an existing annotation, or completed search results.

### Where to find a script

| Directory | Use it for |
| --- | --- |
| [00_db_preparation](00_db_preparation/) | Build the NR, RepeatMasker and MitoZ databases and prepare protein evidence. |
| [01_assembly_preparation](01_assembly_preparation/) | Check an assembly, select or rename scaffolds, and adjust the mitochondrial sequence origin. |
| [02_genome_masking](02_genome_masking/) | Mask interspersed and tandem repeats and summarize repeat coverage. |
| [03_rna_evidence](03_rna_evidence/) | Clean and map reads, quantify expression, and call or filter lncRNAs. |
| [04_structural_annotation](04_structural_annotation/) | Classify tRNAs, add introns, and merge gene models into GFF. |
| [05_functional_annotation](05_functional_annotation/) | Retrieve KAAS results, extract InterProScan annotations, and run DeepTMHMM. |
| [06_annotation_qc](06_annotation_qc/) | Evaluate structural and functional annotations and assess proteomes with OMArk. |
| [07_annotation_export](07_annotation_export/) | Export FASTA, GenBank and MOLAS browser files and format protein sequences. |
| [08_visualization](08_visualization/) | Plot Circos tracks, telomeres, centromeres and overlap between annotation sources. |

For existing project scripts that call `$TOOLKIT/<filename>`, add the directory from this table, for example `$TOOLKIT/02_genome_masking/repeatmask.sh`. The [Snakefile](Snakefile) and [configuration](annotation_config.yaml) are at the repository root.

## Run the Snakemake pipeline

### 1. Prepare the project and software

Use a Linux host with Bash, Snakemake, Conda, Docker for TETools, and Singularity/Apptainer with Singularity-compatible commands for BRAKER4. The Snakefile mounts `common.working_dir` at `/output` and calls `/output/Annotation-Toolkit/02_genome_masking/repeatmask.sh` inside Docker. Put the checkout at `<working_dir>/Annotation-Toolkit` and keep the nuclear FASTA and logs under that same working directory. Use paths without spaces for the workflow.

For example, with the checkout already in place, start in its root and create a project-specific copy of the [configuration](annotation_config.yaml).

```bash
TOOLKIT="$PWD"
WORK="$(dirname "$TOOLKIT")"
PROJECT="$WORK/my_genome"
CONFIG="$PROJECT/annotation_config.yaml"
mkdir -p "$PROJECT/00_start_annotation"
cp "$TOOLKIT/annotation_config.yaml" "$CONFIG"
```

Place the nuclear assembly in `$PROJECT/00_start_annotation/` and set `common.input_genome` to its full path.

The YAML names existing environments. Prepare the tools for the stages you plan to run. The short-read mapping helper calls the Conda environment named `assembly_annotation` directly, and the standalone Iso-Seq mapper also calls `minimap2`. Make Snakemake, Conda and, if trimming raw reads, Cutadapt available in the launching shell.

| Stage | Software or data to supply |
| --- | --- |
| Repeat masking | TETools Docker image, RepeatMasker library root containing `famdb/` and `RMRBSeqs.embl`, TRF, GNU Parallel, BEDTools and SeqKit |
| Coding and noncoding annotation | External BRAKER4 checkout with its environments, containers and evidence files, STAR, SAMtools, tRNAscan-SE with EukHighConfidenceFilter, Infernal with a pressed Rfam CM database and `Rfam.clanin`, AGAT, FEELnc, StringTie and minimap2 |
| Merge, QC and FASTA export | Python with pandas, matplotlib and Biopython, the `bio gff` command, `gff3_QC`, BEDTools and gffread |
| Functional annotation | DIAMOND with a taxonomy-enabled NR database, and InterProScan with its data and Java runtime |

Place the executable TRF helpers `splitMfasta.pl` and `parseTrfOutput.py` in `02_genome_masking/`. For count estimation, install StringTie's Python 3 prepDE script as `03_rna_evidence/prepDE.py`. When upgrading an older checkout, move your local copies into these directories. The standalone `04_structural_annotation/rename_gtf.py` also expects the BRAKER helper `genome_anno.py` in its directory. [splitMfasta.pl](https://github.com/Gaius-Augustus/Augustus/blob/487b12b40ec3b4940b6b07b72bbb443f011f1865/scripts/splitMfasta.pl) · [parseTrfOutput.py](https://github.com/gatech-genemark/BRAKER2-exp/blob/34e9d1dfd7228128968063f76b37d29c73a39efc/bin/trf-scripts/parseTrfOutput.py) · [prepDE.py3](https://github.com/gpertea/stringtie/blob/master/prepDE.py3)

### 2. Edit the configuration for your genome

Replace the Japanese eel paths, sample IDs, taxon and prefixes in `$CONFIG` before launching. Use absolute paths for data, databases, BRAKER4 directories and logs. The following settings determine which files each stage reads.

| Setting | What to enter |
| --- | --- |
| `common` and `logs.log_dir` | Set `working_dir` to the parent of the checkout, `output_dir` to the project directory name, `input_genome` to the nuclear FASTA, `out_prefix` for filenames, and `gene_name_prefix` for feature IDs. Give each project its own log directory. Set `threads` and the command-line core budget to suit the host. |
| `dfam` | Set the species or clade to query, library root and TETools image. |
| `structural_annotation` RNA inputs | For raw Illumina reads, set `raw_short_read_rnaseq` and replace the `trim` entries with your read basenames and trim lengths. To start with cleaned reads, leave the raw path empty. Set `processed_short_read_rnaseq`, `short_read_rnaseq_mapping` and `processed_long_read_rnaseq`. Use paired names such as `gill_1.cleaned.fastq.gz` and `gill_2.cleaned.fastq.gz` across the workflow. Prepare the Iso-Seq reads before starting. |
| lncRNA evidence | Point `lncrna_samples` at the tab-separated metadata below. IDs must match the sample names derived from the read files. For each read type, set the read-length option to `auto` or a TSV with columns `sample` and `mean_read_length` (or `avg_len`). Set the long- and short-read count thresholds for your data. |
| BRAKER4 and Rfam | Set `braker_dir` to the BRAKER4 checkout, `braker_wd` to its project work directory and `Rfam_db` to the Rfam directory. Prepare both `braker_config` and `braker_samples` there. In the INI, point `[paths] samples_file` to the same CSV. Set up the masked genome, RNA and protein evidence for your sample, and make their paths visible inside the container. Set `common.organism_name` to the BRAKER4 sample name used in `output/<sample>/results/`. |
| `mitochondrial_annotation` | Supply an existing MitoZ result. Under `mitoz_outdir` the merge expects `<mitoz_prefix>.fa` and `mitoz.<mitoz_prefix>.fa.result/mitoz_<mitoz_prefix>.fa_mitoscaf.fa.gbf`. The merge labels the mitochondrial sequence `MT`. Use that FASTA ID and distinct nuclear IDs. |
| `functional_annotation` | Set the DIAMOND `.dmnd` database, InterProScan executable and Java heap for this host. The remaining settings apply to the optional targets below. |

Example `lncRNA_samples.tsv` (the columns are separated by tabs). FEELnc generates a different sample sheet of FASTQ paths under `00_inputs/`.

```tsv
sample	read_type
gill	shortread
isoseq1	longread
```

### 3. Preview, run and resume

From the toolkit root, request a target by name. **`functional_annotation1` runs the main chain** through DIAMOND and InterProScan. A plain `snakemake` selects only the first rule, `dfam_lookup`.

```bash
cd "$TOOLKIT"
snakemake functional_annotation1 --snakefile Snakefile --configfile "$CONFIG" --cores 16 --dry-run
snakemake functional_annotation1 --snakefile Snakefile --configfile "$CONFIG" --cores 16 --rerun-incomplete
```

Use the same command with a different target to stop earlier. After an interruption, check the stage log, correct the cause and repeat the run command. Snakemake tracks stage markers in `<log_dir>/.snakemake_stages/`. A dry run shows planned stages. Many data files are read inside those stages, so a successful dry run cannot verify every input or detect every changed file. Use a fresh project and log directory for a different assembly.

| Target | What it produces |
| --- | --- |
| `dfam_lookup` | Taxon lookup in `dfam_lookup.log` |
| `dfam_softmasking` | Repeat libraries, RepeatMasker results and `04_TRF_mask/<out_prefix>_TRF.combined.masked.fa` |
| `RNA_processing` | Optional trimming and STAR two-pass BAMs in the configured mapping directory |
| `structural_annotation` | Runs both masking and RNA processing first, then BRAKER4 coding models and the `06_ncRNA/` tRNA, Infernal and FEELnc results |
| `fix_merge_evaluate_gff` | Merged annotation and structural QC in `07_merge_gff/`, combined nuclear and mitochondrial reference in `00_start_annotation/`, and sequence exports in `08_FASTA/` |
| `functional_annotation1` | DIAMOND and InterProScan results in `11_diamond_blastp_mito_nuclear/` and `12_interproscan_mito_nulcear/` (the directory spelling used by the workflow) |

**Optional targets** run independently. Invoke each by substituting its name in the command above once its inputs exist.

| Target | Required inputs or settings |
| --- | --- |
| `draw_circos` | Combined reference, merged GFF, RepeatMasker `.out` and `circos.seqids` set to a one-ID-per-line file or a range such as `chr1-19` |
| `kaas_annotation` | KAAS result URL or an existing `10_kaas_nuclear_mito/query.ko` |
| `fantasia_initialize`, then `fantasia_run` | GPU host with `common.gpu: 1`, Poetry, FANTASIA checkout, matching model YAML, model/layer settings, embeddings and exported peptides. Run these targets in order. |
| `fantasia_evaluate` | Selected result CSV in `fantasia_filtered_csv`, exported peptides and merged GFF. Evaluation runs on CPU. |
| `DeepTMHMM` | Exported peptides, the DeepTMHMM environment and `common.gpu: 1`. Enable Snakemake's Conda integration for this target or run it in that environment. |
| `venn_diagram` | FANTASIA, InterProScan, DIAMOND and KAAS annotation tables and the matching peptide FASTA. Run in the environment with the R packages used by `vennplot.r`. |

## Run individual scripts

Each example starts from the inputs named in that section. Run it in a project directory with the relevant tools on your path. Set these variables once, substituting your own paths. Individual scripts take command-line arguments and can use files produced outside Snakemake.

```bash
TOOLKIT=/path/to/Annotation-Toolkit
PROJECT=/path/to/my_genome
cd "$PROJECT"
GENOME="$PROJECT/00_start_annotation/nuclear.fa"
READS="$PROJECT/05_cleaned_RNA"
PREFIX=my_genome
THREADS=16
```

### Check the assembly and prepare evidence

```bash
python "$TOOLKIT/01_assembly_preparation/assembly_quality_check_v5.py" "$GENOME"
```

For contamination screening, run FCS-adaptor and FCS-GX on the assembly, review their action reports, and recheck the assembly statistics after cleaning. For mitochondrial annotation, supply the appropriate genetic code to MitoZ. If a gene crosses the chosen origin, use `check_adjust_mito.py` to adjust the FASTA and repeat annotation on the adjusted sequence. [NCBI FCS](https://github.com/ncbi/fcs) · [MitoZ](https://github.com/linzhi2013/MitoZ)

To prepare BRAKER protein evidence from an OrthoDB release, supply matching levels, species mapping and protein files. Change the example clade to match the organism.

```bash
python "$TOOLKIT/00_db_preparation/extract_clade_proteins.py" --clade Mollusca \
  --levels odb12v0_levels.tab.gz --level2species odb12v0_level2species.tab.gz \
  --fasta odb12v0_aa_fasta.gz --speciesmap odb12v0_species.tab.gz \
  --report-species --output Mollusca.fa
```

### Mask repeats

Run RepeatModeler and RepeatMasker inside TETools. Supply the database root on the host and choose a taxon present in your Dfam database. Then run TRF in the host environment. Both genome paths below refer to the same project FASTA.

```bash
RM_DB=/path/to/RepeatMasker_DB
TAXON="Anguilla japonica"
docker run --rm -u "$(id -u):$(id -g)" \
  -v "$TOOLKIT:/toolkit:ro" -v "$PROJECT:/project" \
  -v "$RM_DB:/opt/RepeatMasker/Libraries:ro" -w /project dfam/tetools:1.99 \
  bash /toolkit/02_genome_masking/repeatmask.sh -i /project/00_start_annotation/nuclear.fa \
  -o /project -l /opt/RepeatMasker/Libraries -s "$TAXON" -f "$PREFIX" -t "$THREADS"
bash "$TOOLKIT/02_genome_masking/trf_mask.sh" -i "03_SoftMask/$PREFIX.fa.masked" -o 04_TRF_mask -t "$THREADS"
```

### Trim and map RNA reads

For paired Illumina reads named `gill_1.fastq.gz` and `gill_2.fastq.gz`, set the optional front-trim amounts in a two-column file using the read basenames (see [sample_trim.txt](03_rna_evidence/sample_trim.txt)). To map already-cleaned reads, start at the Python command.

```bash
mkdir -p "$READS"
bash "$TOOLKIT/03_rna_evidence/run_cutadapt.sh" -d "$PROJECT/05_raw_RNA" -o "$READS" \
  -t "$THREADS" -f "$PROJECT/sample_trim.txt" -l 5 -q 20 -Q 20
python "$TOOLKIT/03_rna_evidence/run_rna_mapping.py" --mode short-read --genomepath "$GENOME" \
  --genomedir "$PROJECT/genome_star" --wd "$READS" \
  --out_dir "$PROJECT/05_short_RNA_mapping" --threads "$THREADS"
```

Use the resulting `*_2pass_flag2.bam` files as paired-read evidence for BRAKER4. For an alternative Illumina trimmer, see [fastp_preprocessing.py](03_rna_evidence/fastp_preprocessing.py).

For Iso-Seq FASTQs, prepare a headerless TSV such as `isoseq1<TAB>gill<TAB>illumina1,illumina2`. Put the PacBio FASTQ and the matching `illumina1_1`/`illumina1_2` FASTQs (and other listed pairs) in the raw directory. Set `PRIMER5` and `PRIMER3` to the primers used for the library. The helper trims reads with Cutadapt. With `--run-lordec` it also writes `02_lordec_corrected_RNA_PacBio/*.lordec.corrected.fasta`.

```bash
python "$TOOLKIT/03_rna_evidence/isoseq_preprocess_polish.py" -s isoseq.tsv -r "$PROJECT/raw_isoseq" \
  -o "$PROJECT/05_polish_IsoSeq" -t "$THREADS" --primer5 "$PRIMER5" \
  --primer3 "$PRIMER3" --poly-a --min-len 50 --run-lordec
```

### Annotate and filter noncoding RNA

With a BRAKER GTF and cleaned paired FASTQs, run the FEELnc helper. It creates a `FEELnc/` directory under the output parent, with candidate GFF3 in `05_final/`.

```bash
BRAKER="$PROJECT/06_braker4/output/my_genome/results"
python "$TOOLKIT/03_rna_evidence/run_feelnc.py" --genome "$GENOME" --braker_gtf "$BRAKER/braker_utr.gtf" \
  --fastq_dir "$READS" --out_dir "$PROJECT/06_ncRNA" \
  --prefix "${PREFIX}_FEELnc" --threads "$THREADS" --make_gff3
```

To filter those candidates using existing transcript count matrices, supply the sample metadata described above and a Conda environment containing AGAT. The resulting `*.and_support.gff3` selects candidates supported by both read types. `*.or_support.gff3` accepts either type. The main workflow merges the AND selection.

```bash
FEELNC="$PROJECT/06_ncRNA/FEELnc"
python "$TOOLKIT/03_rna_evidence/lncRNA_filter_evaluate.py" \
  --gff3 "$FEELNC/05_final/${PREFIX}_FEELnc.lncRNA.gff3" \
  --samples lncRNA_samples.tsv --count-matrices longread_counts.csv shortread_counts.csv \
  --min-longread 2 --min-shortread 5 --agat-env assembly_annotation \
  --out-prefix "$FEELNC/06_clean/$PREFIX"
```

With a tRNAscan-SE GFF and the EukHighConfidenceFilter `.out` file, classify matched high-confidence loci as tRNAs and other matched loci as pseudogenes. Then add introns from exon gaps before merging.

```bash
python "$TOOLKIT/04_structural_annotation/trna_confidence_filter.py" -i trnascan.gff -c high_confidence.out \
  -o trna_filtered -d .
python "$TOOLKIT/04_structural_annotation/add_introns_to_gff.py" -i trna_filtered.gff -o trna_introns.gff
```

### Merge annotations, check them and export FASTAs

The following example combines BRAKER4 coding genes and filtered tRNAs on a nuclear assembly. Supply only the sources you have. For the complete nuclear and mitochondrial merge command, including Infernal, FEELnc and MitoZ inputs, see the `fix_merge_evaluate_gff` rule in the [Snakefile](Snakefile).

```bash
python "$TOOLKIT/04_structural_annotation/fix_merge_sort_gff.py" -I braker4 "$BRAKER/braker_utr.gff3" \
  -I trnascan-se trna_introns.gff --csv "$TOOLKIT/04_structural_annotation/Rfam_15_0.csv" \
  --basename MySp --outdir 07_merge_gff
python "$TOOLKIT/06_annotation_qc/eva_annotation.py" structural -g 07_merge_gff/merged_fix.gff \
  -f "$GENOME" -b "$PREFIX" -o 07_merge_gff
python "$TOOLKIT/07_annotation_export/molas_fasta-intron-lowercase.py" -g "$GENOME" \
  -r 07_merge_gff/merged_fix.gff -p "$PREFIX" -a combined --nameprefix MySp \
  --pep_braker "$BRAKER/braker.aa" -d 08_FASTA
```

For a merged annotation containing mitochondrial features, use a reference FASTA with both nuclear and mitochondrial sequence IDs and pass the matching mitochondrial `--genbank` file for protein export. Exported transcripts span the full genomic interval in transcript orientation, with annotated introns and UTRs in lowercase. The lncRNA merge adds missing exon-gap introns before export.

### Quantify expression or evaluate search results

To obtain gene and transcript count matrices from cleaned paired reads and a **GTF** guide, run the RNA analysis wrapper. `--prepde-read-lengths auto` measures each whole library and passes the rounded mean to prepDE. Counts are estimates derived from StringTie coverage. Use `--mode isoseq` for long reads. To recount existing `stringtie/<sample>/stringtie.gtf` files, point to the same output directory and add `--counts-only` with only count outputs selected.

```bash
python "$TOOLKIT/03_rna_evidence/run_rna_analysis.py" --mode short-read-RNA --reads-dir "$READS" \
  --genome-fasta "$GENOME" --annotation "$BRAKER/braker_utr.gtf" \
  --out-dir "$PROJECT/quant" --threads "$THREADS" --prepde-read-lengths auto \
  --gene-counts --transcript-counts
```

To summarize existing searches, pass the peptide FASTA used for the search and the corresponding GFF3 for protein-to-gene mapping. For DIAMOND, use the column order in the `functional_annotation1` rule. For InterProScan, use its TSV output with GO terms.

```bash
PEP="08_FASTA/${PREFIX}_combined_pep.fa"
GFF=07_merge_gff/merged_fix.gff
mkdir -p functional
python "$TOOLKIT/06_annotation_qc/eva_annotation.py" diamond-nr -p "$PEP" -d hits.tsv -g "$GFF" -o functional/nr
python "$TOOLKIT/06_annotation_qc/eva_annotation.py" interpro -p "$PEP" -i interproscan.tsv -g "$GFF" -o functional/ipr
python "$TOOLKIT/06_annotation_qc/eva_annotation.py" kaas query.ko functional -g "$GFF"
```

Other standalone entry points include [assembly Circos plots](08_visualization/circos_from_multi_haps.py), [multi-mapped read overlap](03_rna_evidence/lncRNA_braker_multimap_overlap.py), [MOLAS browser export](07_annotation_export/molas_genome_browser.py), and [GFF-to-GenBank conversion](07_annotation_export/gff2gbk.py). Run `python "$TOOLKIT/<stage>/<script>.py" --help` for each one's inputs and options. For database maintenance, review the site-specific paths in the [RepeatMasker database example](00_db_preparation/update_repeatmasker_db_example.sh) and the [NR database build script](00_db_preparation/update_nr.sh) before use.
