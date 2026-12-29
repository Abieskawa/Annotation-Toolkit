# Annotation-Toolkit

Annotation-Toolkit uses RNA and protein evidence to annotate a nuclear genome. The Snakemake workflow merges those models with a MitoZ mitochondrial annotation and exports gene, transcript, CDS and protein FASTAs. Past projects include beltfish, two tilapia strains, Asian hard clam and Japanese eel.

[Conda setup](#install-the-conda-environments) · [Run the pipeline](#run-the-snakemake-pipeline) · [Standalone examples](#run-individual-scripts) · [Script directories](#where-to-find-a-script)

## Install the Conda environments

From the repository root on **Linux x86-64**, run this in a Conda-enabled Bash shell. Keep the environment names as written. The RNA scripts call `assembly_annotation`, `minimap2` and `feelnc` by name.

```bash
(
  set -e
  export CONDA_CHANNEL_PRIORITY=strict
  conda env create -f environment.yml
  for stage in braker4 minimap2 functional_annotation; do
    conda env create -f "envs/$stage.yml"
  done
  CONDA_CHANNEL_PRIORITY=flexible conda env create -f envs/feelnc.yml
) && conda activate assembly_annotation
```

Check that the main workflow, BRAKER4 and the mapper each find their executable.

```bash
snakemake --version
conda run -n braker4 snakemake --version
conda run -n minimap2 minimap2 --version
```

<details>
<summary>Environment files, updates and optional GPU setup</summary>

| File | Tools or stage |
| --- | --- |
| [environment.yml](environment.yml) | Main Snakemake workflow, masking, read processing, structural annotation, QC, FASTA export, InterProScan and plotting. Includes `gff3_QC` via pip. |
| [braker4.yml](envs/braker4.yml) | Snakemake version required by the BRAKER4 v0.6.0 checkout |
| [minimap2.yml](envs/minimap2.yml) | minimap2, STAR, SAMtools and StringTie for mapping and lncRNA counts |
| [functional_annotation.yml](envs/functional_annotation.yml) | DIAMOND, BLAST and hit summaries |
| [feelnc.yml](envs/feelnc.yml) | FEELnc 0.2 and its Perl 5.26 dependencies |
| [deeptmhmm.yml](envs/deeptmhmm.yml) | BioLib for the optional DeepTMHMM target |

For standalone work, install the environments your script uses. To add DeepTMHMM, run `conda env create -f envs/deeptmhmm.yml`.

If an installation stops, pick up at the file that failed. For a partially installed environment or a revised file, use `conda env update` with the matching name and file. FEELnc needs flexible channel priority.

```bash
conda env update -n assembly_annotation -f environment.yml
CONDA_CHANNEL_PRIORITY=flexible conda env update -n feelnc -f envs/feelnc.yml
```

</details>

## Run the Snakemake pipeline

### 1. Create a project

Keep `Annotation-Toolkit/` and the project directory under the same parent. Docker mounts that parent at `/output` for repeat masking, so the checkout name matters. Keep the nuclear FASTA and logs under the same parent and use paths without spaces.

Create the project and copy the example configuration from the repository root.

```bash
TOOLKIT="$PWD"
WORK="$(dirname "$TOOLKIT")"
PROJECT="$WORK/my_genome"
CONFIG="$PROJECT/annotation_config.yaml"
mkdir -p "$PROJECT/00_start_annotation"
cp "$TOOLKIT/annotation_config.yaml" "$CONFIG"
```

### 2. Configure your genome

Put the nuclear FASTA in `$PROJECT/00_start_annotation/`. Edit `$CONFIG` to replace the Japanese eel settings. Use absolute paths for input files, databases, BRAKER4 directories and logs.

| Setting | Value for your project |
| --- | --- |
| `common.working_dir` | Parent of the checkout and the project. Use the full path to `$WORK`. |
| `common.output_dir` | Project directory name, e.g. `my_genome`. |
| `common.input_genome` | Full path to the nuclear FASTA. |
| `common.out_prefix` | Prefix for output filenames. |
| `common.gene_name_prefix` | Prefix for feature IDs. |
| `common.organism_name` | BRAKER4 sample name as it appears in `output/<sample>/results/`. |
| `logs.log_dir` | Log directory for this assembly. Use a fresh project and log directory for each assembly. |
| `common.threads` | Threads per multithreaded stage. Set Snakemake’s `--cores` limit for your host. |

Fill in the [inputs for each stage](#inputs-by-stage) you intend to run. The [example configuration](annotation_config.yaml) shows the YAML keys and their nesting.

### 3. Preview and run

Use **`functional_annotation1`** for the full workflow through DIAMOND and InterProScan. Running `snakemake` without a target stops after `dfam_lookup`.

```bash
cd "$TOOLKIT"
snakemake functional_annotation1 --snakefile Snakefile --configfile "$CONFIG" --cores 16 --dry-run
snakemake functional_annotation1 --snakefile Snakefile --configfile "$CONFIG" --cores 16 --rerun-incomplete
```

To stop earlier, substitute a target from the table. After a failure, check the stage log, fix the cause and repeat the second command. Snakemake tracks stage markers in `<log_dir>/.snakemake_stages/`. Inputs opened inside a script can change without triggering a rerun, so check those files separately.

| Target | Main output |
| --- | --- |
| `dfam_lookup` | Dfam taxon matches in `dfam_lookup.log` |
| `dfam_softmasking` | Repeat libraries, RepeatMasker results and `04_TRF_mask/<out_prefix>_TRF.combined.masked.fa` |
| `RNA_processing` | Cleaned reads if trimming was requested, and STAR two-pass BAMs in the configured mapping directory |
| `structural_annotation` | BRAKER4 coding models and tRNAscan-SE, Infernal and FEELnc results in `06_ncRNA/`. Requires both masking and RNA processing. |
| `fix_merge_evaluate_gff` | Merged GFF and QC in `07_merge_gff/`, combined reference in `00_start_annotation/`, sequence exports in `08_FASTA/` |
| `functional_annotation1` | DIAMOND hits in `11_diamond_blastp_mito_nuclear/` and InterProScan results in `12_interproscan_mito_nulcear/` (spelled this way on disk) |

### Inputs by stage

**Repeat masking.** Set the species or clade, TETools Docker image and library directory under `dfam`. The library must contain `famdb/` and `RMRBSeqs.embl`. Put the two executable TRF helpers in `02_genome_masking/`. [splitMfasta.pl](https://github.com/Gaius-Augustus/Augustus/blob/487b12b40ec3b4940b6b07b72bbb443f011f1865/scripts/splitMfasta.pl) · [parseTrfOutput.py](https://github.com/gatech-genemark/BRAKER2-exp/blob/34e9d1dfd7228128968063f76b37d29c73a39efc/bin/trf-scripts/parseTrfOutput.py)

**RNA evidence.** Under `structural_annotation`, set `processed_short_read_rnaseq`, `short_read_rnaseq_mapping` and `processed_long_read_rnaseq`. Prepare the Iso-Seq reads before starting.

- Raw Illumina reads go in `raw_short_read_rnaseq`. List read basenames and trim lengths under `trim`.
- For cleaned reads, leave the raw path empty. Use matching mate names such as `gill_1.cleaned.fastq.gz` and `gill_2.cleaned.fastq.gz`.

**lncRNA counts.** Point `lncrna_samples` to a tab-separated file. The sample IDs must match the read filenames.

```tsv
sample	read_type
gill	shortread
isoseq1	longread
```

FEELnc writes a separate list of FASTQ paths under `00_inputs/`. For counts, save StringTie’s Python 3 helper as `03_rna_evidence/prepDE.py`. Set each read-length option to `auto` or a TSV with `sample` and `mean_read_length` (or `avg_len`) columns. Set the count threshold for each read type. [prepDE.py3](https://github.com/gpertea/stringtie/blob/master/prepDE.py3)

**BRAKER4.** Use Singularity or Apptainer with Singularity-compatible commands. Set `braker_dir` to the checkout and `braker_wd` to its project work directory. Keep `braker_config` and `braker_samples` there. In the INI, point `[paths] samples_file` to the same CSV. The container needs access to the masked genome, RNA and protein evidence.

**Rfam.** Point `Rfam_db` to the directory containing the pressed Rfam CM database and `Rfam.clanin`.

**Mitochondrial merge.** Use `MT` for the mitochondrial FASTA ID and distinct IDs for the nuclear scaffolds. The merge expects these two files under `mitochondrial_annotation.mitoz_outdir`.

```text
<mitoz_prefix>.fa
mitoz.<mitoz_prefix>.fa.result/mitoz_<mitoz_prefix>.fa_mitoscaf.fa.gbf
```

**Functional annotation.** Under `functional_annotation`, set `diamond_db` to a taxonomy-enabled NR `.dmnd` file and size the InterProScan Java heap for your host. For the packaged InterProScan 5.59-91.0, activate `assembly_annotation` and install matching data in `$CONDA_PREFIX/share/InterProScan/data`. To use an existing installation, set `interproscan_executable` to its launcher. [Bioconda data setup](https://github.com/bioconda/bioconda-recipes/blob/master/recipes/interproscan/post-link.sh)

### Optional targets

Run these by name once their inputs exist.

| Target | What you need |
| --- | --- |
| `draw_circos` | Combined reference, merged GFF, RepeatMasker `.out` and `circos.seqids` (one ID per line in a file, or a range such as `chr1-19`) |
| `kaas_annotation` | KAAS result URL or an existing `10_kaas_nuclear_mito/query.ko` |
| `fantasia_initialize`, then `fantasia_run` | GPU host with `common.gpu: 1`, Poetry, FANTASIA checkout, model YAML, matching model and layer, embeddings and exported peptides |
| `fantasia_evaluate` | Selected CSV in `fantasia_filtered_csv`, exported peptides and merged GFF. Runs on CPU. |
| `DeepTMHMM` | Exported peptides, `deeptmhmm` environment, NVIDIA-enabled Docker and `common.gpu: 1`. Add `--software-deployment-method conda`. Put `DeepTMHMM_parser.py` on `PATH` for TSV output. |
| `venn_diagram` | FANTASIA, InterProScan, DIAMOND and KAAS tables and their peptide FASTA. Run in `assembly_annotation` for the R packages. |

## Run individual scripts

You can start with reads, existing gene models or completed searches. Set your paths once, then jump to the example you need.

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

For contamination screening, review the FCS-adaptor and FCS-GX action reports, clean the assembly and rerun the statistics. For mitochondrial annotation, choose the genetic code in MitoZ. If a gene crosses the sequence origin, rotate the FASTA with `check_adjust_mito.py` and rerun MitoZ. [NCBI FCS](https://github.com/ncbi/fcs) · [MitoZ](https://github.com/linzhi2013/MitoZ)

To prepare BRAKER protein evidence, change `Mollusca` to your clade and use files from one OrthoDB release.

```bash
python "$TOOLKIT/00_db_preparation/extract_clade_proteins.py" --clade Mollusca \
  --levels odb12v0_levels.tab.gz --level2species odb12v0_level2species.tab.gz \
  --fasta odb12v0_aa_fasta.gz --speciesmap odb12v0_species.tab.gz \
  --report-species --output Mollusca.fa
```

### Mask repeats

Run RepeatModeler and RepeatMasker in TETools, then TRF on the host. Set `RM_DB` to the host library directory and choose a taxon present in that database. Docker sees `$PROJECT` as `/project`.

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

**Illumina.** For mates such as `gill_1.fastq.gz` and `gill_2.fastq.gz`, the optional trim file gives the read basename and number of bases to remove from the front. If the reads are already clean, start at the Python command. [Example trim file](03_rna_evidence/sample_trim.txt)

```bash
mkdir -p "$READS"
bash "$TOOLKIT/03_rna_evidence/run_cutadapt.sh" -d "$PROJECT/05_raw_RNA" -o "$READS" \
  -t "$THREADS" -f "$PROJECT/sample_trim.txt" -l 5 -q 20 -Q 20
python "$TOOLKIT/03_rna_evidence/run_rna_mapping.py" --mode short-read --genomepath "$GENOME" \
  --genomedir "$PROJECT/genome_star" --wd "$READS" \
  --out_dir "$PROJECT/05_short_RNA_mapping" --threads "$THREADS"
```

Use the `*_2pass_flag2.bam` files as paired-read evidence for BRAKER4. For trimming with fastp, use [fastp_preprocessing.py](03_rna_evidence/fastp_preprocessing.py).

**Iso-Seq.** Put the PacBio FASTQ and its Illumina mates (e.g. `illumina1_1.fastq.gz` and `illumina1_2.fastq.gz`) in the raw directory. Each row of `isoseq.tsv` gives the PacBio ID, sample label and comma-separated Illumina IDs. Use tabs and omit the header.

```tsv
isoseq1	gill	illumina1,illumina2
```

Set `PRIMER5` and `PRIMER3` to your library primers. Cutadapt trims the reads. Adding `--run-lordec` writes `02_lordec_corrected_RNA_PacBio/*.lordec.corrected.fasta`.

```bash
python "$TOOLKIT/03_rna_evidence/isoseq_preprocess_polish.py" -s isoseq.tsv -r "$PROJECT/raw_isoseq" \
  -o "$PROJECT/05_polish_IsoSeq" -t "$THREADS" --primer5 "$PRIMER5" \
  --primer3 "$PRIMER3" --poly-a --min-len 50 --run-lordec
```

### Annotate and filter noncoding RNA

Run FEELnc on a BRAKER GTF and cleaned paired FASTQs. The candidate GFF3 goes in `$PROJECT/06_ncRNA/FEELnc/05_final/`.

```bash
BRAKER="$PROJECT/06_braker4/output/my_genome/results"
python "$TOOLKIT/03_rna_evidence/run_feelnc.py" --genome "$GENOME" --braker_gtf "$BRAKER/braker_utr.gtf" \
  --fastq_dir "$READS" --out_dir "$PROJECT/06_ncRNA" \
  --prefix "${PREFIX}_FEELnc" --threads "$THREADS" --make_gff3
```

Filter the candidates with your sample sheet and existing count matrices. The main workflow merges `*.and_support.gff3`, which requires both long- and short-read support. Use `*.or_support.gff3` to keep candidates supported by either.

```bash
FEELNC="$PROJECT/06_ncRNA/FEELnc"
python "$TOOLKIT/03_rna_evidence/lncRNA_filter_evaluate.py" \
  --gff3 "$FEELNC/05_final/${PREFIX}_FEELnc.lncRNA.gff3" \
  --samples lncRNA_samples.tsv --count-matrices longread_counts.csv shortread_counts.csv \
  --min-longread 2 --min-shortread 5 --agat-env assembly_annotation \
  --out-prefix "$FEELNC/06_clean/$PREFIX"
```

For tRNAs, compare the tRNAscan-SE GFF with the EukHighConfidenceFilter `.out` file. The filter labels high-confidence matches as tRNAs and other matches as pseudogenes. Add introns from exon gaps before merging.

```bash
python "$TOOLKIT/04_structural_annotation/trna_confidence_filter.py" -i trnascan.gff -c high_confidence.out \
  -o trna_filtered -d .
python "$TOOLKIT/04_structural_annotation/add_introns_to_gff.py" -i trna_filtered.gff -o trna_introns.gff
```

### Merge annotations, check them and export FASTAs

This example merges BRAKER4 coding genes and filtered tRNAs on a nuclear assembly. The full merge, including Infernal, FEELnc and MitoZ, is in the `fix_merge_evaluate_gff` rule. [Snakefile](Snakefile)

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

For mitochondrial features, use a reference FASTA containing both nuclear and mitochondrial IDs and pass the matching GenBank file with `--genbank` for protein export. Transcript FASTAs span the full genomic interval in transcript orientation, with introns and UTRs in lowercase. The lncRNA merge fills in missing introns between exons.

### Estimate expression from reads

StringTie and prepDE estimate counts from coverage. Supply a **GTF** guide. With `--prepde-read-lengths auto`, prepDE gets the rounded mean read length of each library.

```bash
python "$TOOLKIT/03_rna_evidence/run_rna_analysis.py" --mode short-read-RNA --reads-dir "$READS" \
  --genome-fasta "$GENOME" --annotation "$BRAKER/braker_utr.gtf" \
  --out-dir "$PROJECT/quant" --threads "$THREADS" --prepde-read-lengths auto \
  --gene-counts --transcript-counts
```

For long reads, use `--mode isoseq`. To recount existing `stringtie/<sample>/stringtie.gtf` files, reuse the output directory and request `--counts-only` with the count outputs you need.

### Summarize functional annotation

Use the peptide FASTA from the original search and its matching GFF3 for protein-to-gene mapping. DIAMOND hits must follow the column order in `functional_annotation1`. For InterProScan, use the TSV with GO terms.

```bash
PEP="08_FASTA/${PREFIX}_combined_pep.fa"
GFF=07_merge_gff/merged_fix.gff
mkdir -p functional
python "$TOOLKIT/06_annotation_qc/eva_annotation.py" diamond-nr -p "$PEP" -d hits.tsv -g "$GFF" -o functional/nr
python "$TOOLKIT/06_annotation_qc/eva_annotation.py" interpro -p "$PEP" -i interproscan.tsv -g "$GFF" -o functional/ipr
python "$TOOLKIT/06_annotation_qc/eva_annotation.py" kaas query.ko functional -g "$GFF"
```

## Where to find a script

| Directory | Contents |
| --- | --- |
| [00_db_preparation](00_db_preparation/) | NR, RepeatMasker and MitoZ database preparation, clade protein extraction |
| [01_assembly_preparation](01_assembly_preparation/) | Assembly statistics, scaffold selection and renaming, mitochondrial origin adjustment |
| [02_genome_masking](02_genome_masking/) | Repeat masking, tandem repeats and coverage summaries |
| [03_rna_evidence](03_rna_evidence/) | Read trimming, mapping, expression and lncRNA analysis |
| [04_structural_annotation](04_structural_annotation/) | tRNA filtering, intron annotation and GFF merging |
| [05_functional_annotation](05_functional_annotation/) | KAAS, InterProScan and DeepTMHMM |
| [06_annotation_qc](06_annotation_qc/) | Structural and functional annotation QC, OMArk proteome assessment |
| [07_annotation_export](07_annotation_export/) | FASTA, GenBank and MOLAS browser export |
| [08_visualization](08_visualization/) | Circos tracks, telomeres, centromeres and Venn diagrams |

For scripts written against the old layout, add the stage directory to the path (e.g. `$TOOLKIT/02_genome_masking/repeatmask.sh`). Move local copies of the TRF and prepDE helpers alongside their callers. If you use `rename_gtf.py`, put the BRAKER helper `genome_anno.py` in `04_structural_annotation/`.

See also [assembly Circos plots](08_visualization/circos_from_multi_haps.py), [multi-mapped read overlap](03_rna_evidence/lncRNA_braker_multimap_overlap.py), [MOLAS browser export](07_annotation_export/molas_genome_browser.py) and [GFF-to-GenBank conversion](07_annotation_export/gff2gbk.py). Each accepts `--help`.

Before rebuilding a database, edit the site-specific paths in the [RepeatMasker example](00_db_preparation/update_repeatmasker_db_example.sh) or the [NR build script](00_db_preparation/update_nr.sh).
