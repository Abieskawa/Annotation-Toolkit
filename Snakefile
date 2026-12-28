configfile: "annotation_config.yaml"

SNAKEFILE_DIR = workflow.basedir

import os


# -----------------------------------------------------------------------------
# Configuration and globals
# -----------------------------------------------------------------------------
WORKING_DIR = config["common"]["working_dir"]
OUTPUT_DIR = config["common"]["output_dir"]
THREADS = config["common"]["threads"]
GPU = config["common"]["gpu"]
GENOME = config["common"]["input_genome"]
OUT_PREFIX = config["common"]["out_prefix"]
ORGANISM_NAME = config["common"]["organism_name"]
GENE_NAME_PREFIX = config["common"]["gene_name_prefix"]
LOG_DIR = config["logs"]["log_dir"]


def resolve_path(path, base_dir):
    """Resolve a configured path while allowing portable paths relative to a base."""
    if not path:
        return ""
    return path if os.path.isabs(path) else os.path.join(base_dir, path)


PROJECT_DIR = os.path.join(WORKING_DIR, OUTPUT_DIR)
FUNCTIONAL_CONFIG = config["functional_annotation"]
FANTASIA_DIR = resolve_path(FUNCTIONAL_CONFIG["fantasia_dir"], WORKING_DIR)
FANTASIA_CONFIG = resolve_path(
    FUNCTIONAL_CONFIG["fantasia_config"], FANTASIA_DIR
)
FANTASIA_WORK_DIR = resolve_path(
    FUNCTIONAL_CONFIG["fantasia_work_dir"], PROJECT_DIR
)
FANTASIA_FILTERED_CSV = resolve_path(
    FUNCTIONAL_CONFIG["fantasia_filtered_csv"], PROJECT_DIR
)
FANTASIA_EVAL_OUTDIR = resolve_path(
    FUNCTIONAL_CONFIG["fantasia_evaluation_outdir"], PROJECT_DIR
)
STAGE_DIR = os.path.join(LOG_DIR, ".snakemake_stages")

# -----------------------------------------------------------------------------
# Workflow startup
# -----------------------------------------------------------------------------
onstart:
    os.makedirs(LOG_DIR, exist_ok=True)
    os.makedirs(STAGE_DIR, exist_ok=True)
    print(f"Log directory ready: {LOG_DIR}")


# -----------------------------------------------------------------------------
# Dfam lookup
# -----------------------------------------------------------------------------
rule dfam_lookup:
    output:
        done=os.path.join(STAGE_DIR, "dfam_lookup.done")
    params:
        query=config["dfam"]["query"],
        database=config["dfam"]["database"],
        image=config["dfam"]["docker_image"],
        working_dir=WORKING_DIR,
        log_dir=LOG_DIR
    shell:
        """
        docker run --rm \
            -u "$(id -u):$(id -g)" \
            -v "{params.working_dir}:/output" \
            -v "{params.database}:/opt/RepeatMasker/Libraries" \
            -w /output \
            {params.image} \
            famdb.py \
            -i /opt/RepeatMasker/Libraries/famdb \
            names "{params.query}" \
            2>&1 | tee "{params.log_dir}/dfam_lookup.log"
        touch "{output.done}"
        """


# -----------------------------------------------------------------------------
# Repeat masking
# -----------------------------------------------------------------------------
rule dfam_softmasking:
    input:
        lookup=rules.dfam_lookup.output.done
    output:
        done=os.path.join(STAGE_DIR, "dfam_softmasking.done")
    params:
        input_genome=GENOME,
        container_input_genome=os.path.join(
            "/output", os.path.relpath(GENOME, WORKING_DIR)
        ),
        container_log_dir=os.path.join(
            "/output", os.path.relpath(LOG_DIR, WORKING_DIR)
        ),
        working_dir=WORKING_DIR,
        output_dir=OUTPUT_DIR,
        query=config["dfam"]["query"],
        database=config["dfam"]["database"],
        out_prefix=OUT_PREFIX,
        image=config["dfam"]["docker_image"],
        log_dir=LOG_DIR,
        assembly_annotation=config["envs"]["assembly_annotation"]

    threads:
        THREADS

    conda:
        config["envs"]["assembly_annotation"]

    shell:
        """
        if [[ -s "{params.working_dir}/{params.output_dir}/03_SoftMask/{params.out_prefix}.fa.masked" ]]; then
            echo "Reusing completed RepeatMasker output: 03_SoftMask/{params.out_prefix}.fa.masked"
        else
        docker run --rm -u "$(id -u):$(id -g)" \
            -v "{params.working_dir}:/output" \
            -v "{params.database}:/opt/RepeatMasker/Libraries" \
            -w /output \
            {params.image} \
            /output/Annotation-Toolkit/02_genome_masking/repeatmask.sh \
            -i "{params.container_input_genome}" \
            -o "/output/{params.output_dir}" \
            -t "{threads}" \
            -l /opt/RepeatMasker/Libraries \
            -s '{params.query}' \
            -f '{params.out_prefix}' \
            --log "{params.container_log_dir}/repeatmask.log"
        fi

        cd "{params.working_dir}/{params.output_dir}"

        set +u
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "{params.assembly_annotation}"

        echo "Members of Repeat DB"

        RM_N=$(grep -c '^>' 01_RepeatLib/RepeatModeler/GDB-families.fa)
        DFAM_N=$(grep -c '^>' "01_RepeatLib/{params.out_prefix}_ad.fa")
        RB_N=$(grep -c '^>' 01_RepeatLib/RepBase.fa)
        DB_N=$(grep -c '^>' 02_RepeatMasker/repeat_db.fa)
        echo "RepeatModeler=$RM_N Dfam=$DFAM_N RepBase=$RB_N repeat_db=$DB_N expected=$((RM_N+DFAM_N+RB_N))"

        bash -c 'time "{SNAKEFILE_DIR}/02_genome_masking/trf_mask.sh" \
            -i "03_SoftMask/{params.out_prefix}.fa.masked" \
            -o 04_TRF_mask -t "{threads}" \
            > "{params.log_dir}/run_trf_mask.log" 2>&1' \
            2> "{params.log_dir}/run_trf_time.log" > /dev/null

        echo "Summary of masked regions"

        python {SNAKEFILE_DIR}/02_genome_masking/eva_genome_masked.py \
            -i "04_TRF_mask/{params.out_prefix}_TRF.combined.masked.fa" \
            -o 04_TRF_mask/

        echo "Reorganize the summary of masked regions"

        seqkit fx2tab -n -i -l "{params.input_genome}" \
            > 03_SoftMask/RepeatCount.total.tsv

        cd 03_SoftMask

        docker run --rm -u "$(id -u):$(id -g)" \
            -v "{params.working_dir}/{params.output_dir}:/data" \
            {params.image} \
            buildSummary.pl \
            -genome /data/03_SoftMask/RepeatCount.total.tsv \
            "/data/03_SoftMask/{params.out_prefix}.fa.out" \
            > {params.out_prefix}.buildSummary.totalLen.tbl

        python {SNAKEFILE_DIR}/02_genome_masking/summarize_buildSummary.py \
            "{params.out_prefix}.buildSummary.totalLen.tbl" \
            > "{params.out_prefix}_summarize_buildSummary.txt"
        touch "{output.done}"
        """


# -----------------------------------------------------------------------------
# RNA processing
# -----------------------------------------------------------------------------
rule RNA_processing:
    output:
        done=os.path.join(STAGE_DIR, "RNA_processing.done")
    params:
        raw_rna=config["structural_annotation"]["raw_short_read_rnaseq"],
        processed_rna=config["structural_annotation"]["processed_short_read_rnaseq"],
        mapping_dir=config["structural_annotation"]["short_read_rnaseq_mapping"],
        genome=GENOME,
        genome_dir=f"{WORKING_DIR}/{OUTPUT_DIR}/genome_star",
        trim_file=f'{config["structural_annotation"]["processed_short_read_rnaseq"]}/sample_trim.txt'

    threads:
        THREADS

    log:
        cutadapt=f"{LOG_DIR}/run_cutadapt.log",
        mapping=f"{LOG_DIR}/run_rna_mapping.log"

    run:
        import os

        os.makedirs(params.processed_rna, exist_ok=True)
        os.makedirs(params.mapping_dir, exist_ok=True)

        # --------------------------------------------------
        # 1. Optional RNA cleaning
        # --------------------------------------------------
        if params.raw_rna:
            trim_info = config["structural_annotation"]["trim"]

            with open(params.trim_file, "w") as f:
                for sample, trim_length in trim_info.items():
                    f.write(f"{sample} {trim_length}\n")

            shell(
                """
                bash {SNAKEFILE_DIR}/03_rna_evidence/run_cutadapt.sh \
                    -o {params.processed_rna:q} \
                    -d {params.raw_rna:q} \
                    -f {params.trim_file:q} \
                    -t {threads} \
                    -l 5 \
                    -q 20 \
                    -Q 20 \
                    >> {log.cutadapt:q} 2>&1
                """
            )

        # --------------------------------------------------
        # 2. RNA mapping
        # --------------------------------------------------
        shell(
            """
            python {SNAKEFILE_DIR}/03_rna_evidence/run_rna_mapping.py \
                --mode short-read \
                --genomepath {params.genome:q} \
                --genomedir {params.genome_dir:q} \
                --wd {params.processed_rna:q} \
                --out_dir {params.mapping_dir:q} \
                --threads {threads} \
                > {log.mapping:q} 2>&1
            echo "RNA processing and mapping completed successfully."
            """
        )
        shell("touch {output.done:q}")


# -----------------------------------------------------------------------------
# Structural annotation
# -----------------------------------------------------------------------------
rule structural_annotation:
    input:
        repeatmask=rules.dfam_softmasking.output.done,
        rna=rules.RNA_processing.output.done
    output:
        done=os.path.join(STAGE_DIR, "structural_annotation.done")
    params:
        log_dir=LOG_DIR,
        organism_name=ORGANISM_NAME,
        out_prefix=OUT_PREFIX,
        working_dir=WORKING_DIR,
        output_dir=OUTPUT_DIR,
        processed_short_read_rnaseq=config["structural_annotation"]["processed_short_read_rnaseq"],
        short_read_rnaseq_mapping=config["structural_annotation"]["short_read_rnaseq_mapping"],
        processed_long_read_rnaseq=config["structural_annotation"]["processed_long_read_rnaseq"],
        input_genome=GENOME,
        braker_dir=config["structural_annotation"]["braker_dir"],
        braker_wd=config["structural_annotation"]["braker_wd"],
        Rfam_db=config["structural_annotation"]["Rfam_db"],
        rna_analysis_env=config["envs"]["rna_analysis"],
        assembly_annotation=config["envs"]["assembly_annotation"],
        braker_env=config["envs"]["braker4"],
        feelnc_env=config["envs"]["feelnc"],
        braker_config=resolve_path(
            config["structural_annotation"]["braker_config"],
            config["structural_annotation"]["braker_wd"],
        ),
        braker_samples=resolve_path(
            config["structural_annotation"]["braker_samples"],
            config["structural_annotation"]["braker_wd"],
        ),
        braker_singularity_args=config["structural_annotation"]["braker_singularity_args"],
        lncrna_samples=config["structural_annotation"]["lncrna_samples"],
        longread_read_lengths=config["structural_annotation"]["longread_read_lengths"],
        shortread_read_lengths=config["structural_annotation"]["shortread_read_lengths"],
        lncRNA_eva_long_read_count_threshold=config["structural_annotation"]["lncRNA_eva_long_read_count_threshold"],
        lncRNA_eva_short_read_count_threshold=config["structural_annotation"]["lncRNA_eva_short_read_count_threshold"]

    threads:
        THREADS

    shell:
        """
        set +u
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "{params.assembly_annotation}"

        # Run BRAKER4 for annotation of protein-coding gene
        conda activate "{params.braker_env}"
        mkdir -p "{params.braker_wd}/short-read-RNAs"
        cd "{params.braker_wd}"

        echo "REMINDER: edit both BRAKER4 files for this genome before running:"
        echo "  {params.braker_config}"
        echo "  {params.braker_samples}"
        if [[ ! -f "{params.braker_config}" || ! -f "{params.braker_samples}" ]]; then
            echo "ERROR: BRAKER4 requires both edited config.ini and samples.csv files." >&2
            exit 1
        fi

        ln -sf "{params.short_read_rnaseq_mapping}"/*_2pass_flag2.bam short-read-RNAs/

        export BRAKER4_CONFIG="{params.braker_config}"
        snakemake \
            --cores "{threads}" \
            --snakefile "{params.braker_dir}/Snakefile" \
            --use-singularity \
            --singularity-prefix "{params.working_dir}/singularity_cache" \
            --singularity-args "{params.braker_singularity_args}" \
            --latency-wait 120 \
            --restart-times 3 \
            > "{params.log_dir}/braker4.nohup.log" 2>&1

        cd "{params.working_dir}/{params.output_dir}"
        conda activate "{params.assembly_annotation}"

        mkdir -p 06_ncRNA
        cd 06_ncRNA

        # Run tRNAscan-SE for tRNA annotation
        mkdir -p tRNAscan-SE
        cd tRNAscan-SE
        tRNAscan-SE -E -I -H --detail \
            --gff "{params.out_prefix}_tRNAscan.gff" \
            --stats "{params.out_prefix}.stats" \
            -d --thread {threads} "{params.input_genome}" \
            -o "{params.out_prefix}_tRNAscan.out" \
            -f "{params.out_prefix}_tRNAscan.struct" \
            > "{params.log_dir}/run_{params.out_prefix}_tRNA.log" 2>&1

        EukHighConfidenceFilter \
            --result "{params.out_prefix}_tRNAscan.out" \
            --ss "{params.out_prefix}_tRNAscan.struct" \
            --output . \
            --prefix "{params.out_prefix}_tRNA_filter"

        python {SNAKEFILE_DIR}/04_structural_annotation/trna_confidence_filter.py \
            -i "{params.out_prefix}_tRNAscan.gff" \
            -c "{params.out_prefix}_tRNA_filter.out" \
            -o "{params.out_prefix}_tRNAscan_filter" \
            -d . \
            -v > "{params.log_dir}/trna_confidence_filter.log"

        python {SNAKEFILE_DIR}/04_structural_annotation/add_introns_to_gff.py \
            -i "{params.out_prefix}_tRNAscan_filter.gff" \
            -o "{params.out_prefix}_filter_tRNAscan_add_intron.gff"

        cd ..

        # Other ncRNA annotation using Infernal and Rfam
        mkdir -p cmscan
        cd cmscan
        GENOME_SIZE_M=$(awk '!/^>/ {{ total += length($0) }} END {{ printf "%.6f", total * 2 / 1000000 }}' "{params.input_genome}")
        cmscan --cpu {threads} \
            -Z "$GENOME_SIZE_M" \
            --cut_ga --rfam --nohmmonly \
            --tblout "{params.out_prefix}.tblout" \
            --fmt 2 \
            --clanin "{params.Rfam_db}/Rfam.clanin" \
            --oskip \
            "{params.Rfam_db}/Rfam.cm" \
            "{params.input_genome}" \
            > "{params.out_prefix}.cmscan" \
            2> "{params.log_dir}/run_cmscan.log"

        cd ..

        # lncRNA
        mkdir -p FEELnc

        # BRAKER4 packages its results as gzip files; refresh plain exports.
        for braker_file in braker_utr.gtf braker.aa; do
            braker_export="{params.braker_wd}/output/{params.organism_name}/results/$braker_file"
            gzip -dc "$braker_export.gz" > "$braker_export"
        done

        agat_convert_sp_gxf2gxf.pl \
            -g "{params.braker_wd}/output/{params.organism_name}/results/braker_utr.gtf" \
            --gff_output_version 3 \
            -o "{params.braker_wd}/output/{params.organism_name}/results/braker_utr.gff3"

        conda activate "{params.feelnc_env}"
        python {SNAKEFILE_DIR}/03_rna_evidence/run_feelnc.py \
            --genome "{params.input_genome}" \
            --braker_gtf "{params.braker_wd}/output/{params.organism_name}/results/braker_utr.gtf" \
            --fastq_dir "{params.processed_short_read_rnaseq}" \
            --out_dir . \
            --prefix "{params.out_prefix}_FEELnc" \
            --threads {threads} \
            --make_gff3 \
            > "{params.log_dir}/run_feelnc.log" 2>&1

        cd FEELnc

        python {SNAKEFILE_DIR}/03_rna_evidence/lncRNA_filter_evaluate.py \
            --gff3 "05_final/{params.out_prefix}_FEELnc.lncRNA.gff3" \
            --braker-gff3 "{params.braker_wd}/output/{params.organism_name}/results/braker_utr.gff3" \
            --samples "{params.lncrna_samples}" \
            --longread-read-lengths "{params.longread_read_lengths}" \
            --shortread-read-lengths "{params.shortread_read_lengths}" \
            --out-prefix "06_clean/{params.out_prefix}" \
            --genome-fasta "{params.input_genome}" \
            --isoseq-reads-dir "{params.processed_long_read_rnaseq}" \
            --short-reads-dir "{params.processed_short_read_rnaseq}" \
            --rna-analysis-env "{params.rna_analysis_env}" \
            --braker-star-logs-dir 02_star_mapping_braker_utr \
            --agat-env "{params.assembly_annotation}" \
            --rna-threads {threads} \
            --min-longread {params.lncRNA_eva_long_read_count_threshold} \
            --min-shortread {params.lncRNA_eva_short_read_count_threshold} \
            > "{params.log_dir}/lncRNA_filter.log" 2>&1

        python {SNAKEFILE_DIR}/03_rna_evidence/lncRNA_braker_multimap_overlap.py \
            --compare-gtf "06_clean/{params.out_prefix}.compare_clean_lncRNA_or_support_braker.gtf" \
            --genome-fasta "{params.input_genome}" \
            --star-index-dir "06_clean/{params.out_prefix}_mapping_compare_clean_lncRNA_or_support_braker/STAR_index" \
            --short-reads-dir "{params.processed_short_read_rnaseq}" \
            --samples "{params.lncrna_samples}" \
            --lncrna-gff3 "06_clean/{params.out_prefix}.cleaned_lncRNA.or_support.gff3" \
            --braker-gff3 "{params.braker_wd}/output/{params.organism_name}/results/braker_utr.gff3" \
            --out-prefix "06_clean/{params.out_prefix}.multimap_overlap.or_support" \
            --rna-analysis-env "{params.rna_analysis_env}" \
            --bedtools-env "{params.assembly_annotation}" \
            --threads {threads} \
            > "{params.log_dir}/lncRNA_multimap_overlap.log" 2>&1
        touch "{output.done}"
        """


# -----------------------------------------------------------------------------
# Merge, fix, and evaluate annotation
# -----------------------------------------------------------------------------
rule fix_merge_evaluate_gff:
    input:
        structural=rules.structural_annotation.output.done
    output:
        done=os.path.join(STAGE_DIR, "fix_merge_evaluate_gff.done")
    params:
        working_dir=WORKING_DIR,
        output_dir=OUTPUT_DIR,
        braker_wd=config["structural_annotation"]["braker_wd"],
        mitoz_outdir=config["mitochondrial_annotation"]["mitoz_outdir"],
        mitoz_prefix=config["mitochondrial_annotation"]["mitoz_prefix"],
        mitoz_fasta=os.path.join(
            config["mitochondrial_annotation"]["mitoz_outdir"],
            f'{config["mitochondrial_annotation"]["mitoz_prefix"]}.fa',
        ),
        input_genome=GENOME,
        out_prefix=OUT_PREFIX,
        gene_name_prefix=GENE_NAME_PREFIX,
        organism_name=ORGANISM_NAME,
        log_dir=LOG_DIR,
        assembly_annotation=config["envs"]["assembly_annotation"]

    threads:
        THREADS

    conda:
        config["envs"]["assembly_annotation"]

    shell:
        """
        set +u
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "{params.assembly_annotation}"

        cd "{params.working_dir}/{params.output_dir}"
        mkdir -p 07_merge_gff/

        # merged_fix.gff contains nuclear and mitochondrial features, so its
        # reference FASTA must contain both sequence sets before extraction.
        mkdir -p 00_start_annotation
        cat "{params.input_genome}" > "00_start_annotation/{params.out_prefix}_mito.fa"
        echo >> "00_start_annotation/{params.out_prefix}_mito.fa"
        cat "{params.mitoz_fasta}" >> "00_start_annotation/{params.out_prefix}_mito.fa"

        bio gff \
            "{params.mitoz_outdir}/mitoz.{params.mitoz_prefix}.fa.result/mitoz_{params.mitoz_prefix}.fa_mitoscaf.fa.gbf" < /dev/null \
            > "{params.mitoz_outdir}/{params.out_prefix}_mito_adjusted.gff"

        python {SNAKEFILE_DIR}/04_structural_annotation/fix_merge_sort_gff.py \
            -I infernal "06_ncRNA/cmscan/{params.out_prefix}.tblout" \
            --source cmscan \
            -I trnascan-se "06_ncRNA/tRNAscan-SE/{params.out_prefix}_filter_tRNAscan_add_intron.gff" \
            -I braker4 "{params.braker_wd}/output/{params.organism_name}/results/braker_utr.gff3" \
            -I lncRNA "06_ncRNA/FEELnc/06_clean/{params.out_prefix}.cleaned_lncRNA.and_support.gff3" \
            --lncrna-source FEELnc \
            -I gb "{params.mitoz_outdir}/{params.out_prefix}_mito_adjusted.gff" \
            --fmt2 --ignore tRNA,lncRNA \
            --basename "{params.gene_name_prefix}" \
            --outdir 07_merge_gff/ \
            --gb-seq-name MT \
            --gb-source MitoZ \
            --gbf "{params.mitoz_outdir}/mitoz.{params.mitoz_prefix}.fa.result/mitoz_{params.mitoz_prefix}.fa_mitoscaf.fa.gbf"

        python {SNAKEFILE_DIR}/06_annotation_qc/eva_annotation.py structural \
            -g 07_merge_gff/merged_fix.gff \
            -f "00_start_annotation/{params.out_prefix}_mito.fa" \
            -b "{params.out_prefix}" \
            -o 07_merge_gff/ \
            --split_scaffolds MT \
            > "{params.log_dir}/run_eva_combined.log" 2>&1

        mkdir -p 08_FASTA
        python {SNAKEFILE_DIR}/07_annotation_export/molas_fasta-intron-lowercase.py \
            -g "00_start_annotation/{params.out_prefix}_mito.fa" \
            -r 07_merge_gff/merged_fix.gff \
            -p "{params.out_prefix}_mito_nuclear" \
            -a combined \
            -v \
            --genbank "{params.mitoz_outdir}/mitoz.{params.mitoz_prefix}.fa.result/mitoz_{params.mitoz_prefix}.fa_mitoscaf.fa.gbf" \
            --pep_braker "{params.braker_wd}/output/{params.organism_name}/results/braker.aa" \
            --nameprefix "{params.gene_name_prefix}" \
            -d 08_FASTA
        touch "{output.done}"
        """


# -----------------------------------------------------------------------------
# Circos
# -----------------------------------------------------------------------------
rule draw_circos:
    params:
        working_dir=WORKING_DIR,
        output_dir=OUTPUT_DIR,
        out_prefix=OUT_PREFIX,
        seq_ids=config["circos"]["seqids"] or ""

    shell:
        """
        circos_seqids={params.seq_ids:q}
        if [[ ! "$circos_seqids" =~ [^[:space:]] ]]; then
            echo "ERROR: Set circos.seqids to an explicit chromosome ID-list file or range before running draw_circos." >&2
            exit 1
        fi

        cd "{params.working_dir}/{params.output_dir}"

        python {SNAKEFILE_DIR}/08_visualization/circos_from_multi_haps.py \
            --A_seqids "$circos_seqids" \
            --A_fasta "{params.working_dir}/{params.output_dir}/00_start_annotation/{params.out_prefix}_mito.fa" \
            --A_gff "{params.working_dir}/{params.output_dir}/07_merge_gff/merged_fix.gff" \
            --A_repeatout "{params.working_dir}/{params.output_dir}/03_SoftMask/{params.out_prefix}.fa.out" \
            --tracks gc,repeat:DNA,repeat:SINE,repeat:LTR,repeat:LINE,genes \
            --track_thicknesses 5,7,7,7,7,10 \
            --window 100000 \
            --feature gene \
            --xtick_interval 10000000 \
            --sector_space 0.2 \
            --out_png "{params.out_prefix}_single_genome_circos.png"
        """


# -----------------------------------------------------------------------------
# Functional annotation 1
# -----------------------------------------------------------------------------
rule functional_annotation1:
    input:
        annotation=rules.fix_merge_evaluate_gff.output.done
    output:
        done=os.path.join(STAGE_DIR, "functional_annotation1.done")
    params:
        working_dir=WORKING_DIR,
        output_dir=OUTPUT_DIR,
        out_prefix=OUT_PREFIX,
        diamond_db=FUNCTIONAL_CONFIG["diamond_db"],
        interproscan_executable=FUNCTIONAL_CONFIG["interproscan_executable"],
        interproscan_java_memory=FUNCTIONAL_CONFIG["interproscan_java_memory"],
        log_dir=LOG_DIR,
        functional_annotation_env=config["envs"]["functional_annotation"],
        interproscan_env=config["envs"]["assembly_annotation"]

    threads:
        THREADS

    conda:
        config["envs"]["functional_annotation"]

    shell:
        """
        set +u
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "{params.functional_annotation_env}"

        cd "{params.working_dir}/{params.output_dir}"

        # Diamond BLASTP functional annotation
        mkdir -p 11_diamond_blastp_mito_nuclear
        diamond blastp \
            --header simple \
            --max-target-seqs 1 \
            --outfmt 6 qseqid stitle pident length mismatch gapopen qstart qend sstart send evalue bitscore staxids \
            -q "08_FASTA/{params.out_prefix}_mito_nuclear_combined_pep.fa" \
            -d "{params.diamond_db}" \
            -o "11_diamond_blastp_mito_nuclear/{params.out_prefix}_diamond.tsv" \
            --threads {threads} \
            > "{params.log_dir}/run_diamond_blastp.log" 2>&1

        python {SNAKEFILE_DIR}/06_annotation_qc/eva_annotation.py diamond-nr \
            -p "08_FASTA/{params.out_prefix}_mito_nuclear_combined_pep.fa" \
            -d "11_diamond_blastp_mito_nuclear/{params.out_prefix}_diamond.tsv" \
            -o "11_diamond_blastp_mito_nuclear/{params.out_prefix}"

        # InterProScan functional annotation
        conda activate "{params.interproscan_env}"
        mkdir -p 12_interproscan_mito_nulcear
        bash -c '_JAVA_OPTIONS="-Xmx{params.interproscan_java_memory}" "{params.interproscan_executable}" \
            -i "08_FASTA/{params.out_prefix}_mito_nuclear_combined_pep.fa" \
            -goterms \
            -f tsv \
            --output-file-base 12_interproscan_mito_nulcear/interproscan_result \
            -cpu {threads}' \
            > run_interproscan.log 2>&1

        python {SNAKEFILE_DIR}/06_annotation_qc/eva_annotation.py interpro \
            -p "08_FASTA/{params.out_prefix}_mito_nuclear_combined_pep.fa" \
            -i 12_interproscan_mito_nulcear/interproscan_result.tsv \
            -o "12_interproscan_mito_nulcear/{params.out_prefix}"
        touch "{output.done}"
        """

# -----------------------------------------------------------------------------
# Functional annotation 2a: KAAS (independent from FANTASIA)
# -----------------------------------------------------------------------------
rule kaas_annotation:
    params:
        outdir=os.path.join(PROJECT_DIR, "10_kaas_nuclear_mito"),
        result_url=FUNCTIONAL_CONFIG["kaas_result_url"],
        log_dir=LOG_DIR,
        assembly_annotation=config["envs"]["assembly_annotation"]

    shell:
        """
        set +u
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "{params.assembly_annotation}"
        mkdir -p "{params.outdir}"
        cd "{params.outdir}"

        if [[ -n "{params.result_url}" ]]; then
            python3 {SNAKEFILE_DIR}/05_functional_annotation/downloadkaas.py "{params.result_url}" > "{params.log_dir}/download_KAAS.log" 2>&1
        fi

        if [[ ! -s query.ko ]]; then
            echo "ERROR: Set functional_annotation.kaas_result_url or place query.ko in {params.outdir}." >&2
            exit 1
        fi

        python {SNAKEFILE_DIR}/06_annotation_qc/eva_annotation.py kaas query.ko .
        """


# -----------------------------------------------------------------------------
# Functional annotation 2b: initialize the FANTASIA reference database
# Run this explicitly on a GPU-capable machine after reviewing the model YAML.
# -----------------------------------------------------------------------------
rule fantasia_initialize:
    params:
        gpu=GPU,
        fantasia_dir=FANTASIA_DIR,
        fantasia_config=FANTASIA_CONFIG,
        work_dir=FANTASIA_WORK_DIR,
        embeddings_url=FUNCTIONAL_CONFIG["fantasia_embeddings_url"]

    shell:
        """
        if [[ "{params.gpu}" != "1" && "{params.gpu}" != "true" && "{params.gpu}" != "True" ]]; then
            echo "ERROR: FANTASIA initialization is disabled because common.gpu is false." >&2
            echo "Enable it only on the GPU machine after editing {params.fantasia_config}." >&2
            exit 1
        fi

        echo "REMINDER: review and edit the selected FANTASIA model YAML before initialization:"
        echo "  {params.fantasia_config}"
        echo "  Examples: config/ankh3_filter.yaml, config/prott5_full.yaml, or another model YAML."
        if [[ ! -s "{params.fantasia_config}" ]]; then
            echo "ERROR: FANTASIA model configuration not found: {params.fantasia_config}" >&2
            exit 1
        fi

        mkdir -p "{params.work_dir}/lookup/logs" "{params.work_dir}/lookup/experiments"
        poetry -C "{params.fantasia_dir}" run fantasia initialize --config "{params.fantasia_config}" --base_directory "{params.work_dir}/lookup" --log_path "{params.work_dir}/lookup/logs" --embeddings_url "{params.embeddings_url}"
        """


# -----------------------------------------------------------------------------
# Functional annotation 2c: run FANTASIA and merge the selected model/layer
# This rule is deliberately independent so it can be rerun after YAML tuning.
# -----------------------------------------------------------------------------
rule fantasia_run:
    params:
        gpu=GPU,
        out_prefix=OUT_PREFIX,
        fantasia_dir=FANTASIA_DIR,
        fantasia_config=FANTASIA_CONFIG,
        work_dir=FANTASIA_WORK_DIR,
        input_peptide=os.path.join(
            PROJECT_DIR, "08_FASTA", f"{OUT_PREFIX}_mito_nuclear_combined_pep.fa"
        ),
        device=FUNCTIONAL_CONFIG["fantasia_device"],
        limit_per_entry=FUNCTIONAL_CONFIG["fantasia_limit_per_entry"],
        result_model=FUNCTIONAL_CONFIG["fantasia_result_model"],
        result_layer=FUNCTIONAL_CONFIG["fantasia_result_layer"]

    shell:
        """
        if [[ "{params.gpu}" != "1" && "{params.gpu}" != "true" && "{params.gpu}" != "True" ]]; then
            echo "ERROR: FANTASIA inference is disabled because common.gpu is false." >&2
            echo "Run this target on the GPU machine after editing {params.fantasia_config}." >&2
            exit 1
        fi

        echo "REMINDER: review and edit the selected FANTASIA model YAML before inference:"
        echo "  {params.fantasia_config}"
        echo "  Examples: config/ankh3_filter.yaml, config/prott5_full.yaml, or another model YAML."
        if [[ ! -s "{params.fantasia_config}" ]]; then
            echo "ERROR: FANTASIA model configuration not found: {params.fantasia_config}" >&2
            exit 1
        fi

        mkdir -p "{params.work_dir}/lookup/logs" "{params.work_dir}/lookup/experiments"
        poetry -C "{params.fantasia_dir}" run fantasia run --config "{params.fantasia_config}" --input "{params.input_peptide}" --prefix "{params.out_prefix}_mito_nuclear" --base_directory "{params.work_dir}/lookup" --log_path "{params.work_dir}/lookup/logs" --device "{params.device}" --limit_per_entry "{params.limit_per_entry}" > "{params.work_dir}/run_fantasia.log" 2>&1

        experiment=$(find "{params.work_dir}/lookup/experiments" -mindepth 1 -maxdepth 1 -type d -name "{params.out_prefix}_mito_nuclear_*" | sort | tail -n 1)
        if [[ -z "$experiment" ]]; then
            echo "ERROR: No FANTASIA experiment directory found." >&2
            exit 1
        fi

        raw_dir="$experiment/raw_results/{params.result_model}/{params.result_layer}"
        if [[ ! -d "$raw_dir" ]]; then
            echo "ERROR: FANTASIA result directory not found: $raw_dir" >&2
            echo "Check fantasia_result_model and fantasia_result_layer in annotation_config.yaml." >&2
            exit 1
        fi

        python "{params.fantasia_dir}/scripts/merge_raw_results.py" "$raw_dir" --output "$raw_dir"_merged.csv --add-source-file
        echo "$experiment" > "{params.work_dir}/latest_experiment.txt"
        """


# -----------------------------------------------------------------------------
# Functional annotation 2d: evaluate a selected/filtered FANTASIA CSV (CPU)
# -----------------------------------------------------------------------------
rule fantasia_evaluate:
    params:
        out_prefix=OUT_PREFIX,
        outdir=FANTASIA_EVAL_OUTDIR,
        filtered_csv=FANTASIA_FILTERED_CSV,
        peptide=os.path.join(
            PROJECT_DIR, "08_FASTA", f"{OUT_PREFIX}_mito_nuclear_combined_pep.fa"
        ),
        gff=os.path.join(PROJECT_DIR, "07_merge_gff", "merged_fix.gff"),
        assembly_annotation=config["envs"]["assembly_annotation"]

    shell:
        """
        if [[ -z "{params.filtered_csv}" || ! -s "{params.filtered_csv}" ]]; then
            echo "ERROR: Set functional_annotation.fantasia_filtered_csv to the selected CSV." >&2
            exit 1
        fi

        set +u
        source "$(conda info --base)/etc/profile.d/conda.sh"
        conda activate "{params.assembly_annotation}"
        mkdir -p "{params.outdir}"
        python {SNAKEFILE_DIR}/06_annotation_qc/eva_annotation.py fantasia -p "{params.peptide}" -c "{params.filtered_csv}" -g "{params.gff}" --outdir "{params.outdir}" -o "{params.out_prefix}"
        """



# -----------------------------------------------------------------------------
# DeepTMHMM
# -----------------------------------------------------------------------------
rule DeepTMHMM:
    params:
        working_dir=WORKING_DIR,
        output_dir=OUTPUT_DIR,
        out_prefix=OUT_PREFIX,
        gpu=GPU

    conda:
        config["envs"]["deeptmhmm"]

    shell:
        """
        if [[ "{params.gpu}" == "1" || "{params.gpu}" == "true" || "{params.gpu}" == "True" ]]; then
            cd "{params.working_dir}/{params.output_dir}"
            mkdir -p 09_deeptmhmm_mito_nuclear
            python {SNAKEFILE_DIR}/05_functional_annotation/run_deeptmhmm.py \
                "08_FASTA/{params.out_prefix}_mito_nuclear_combined_pep.fa" \
                09_deeptmhmm_mito_nuclear \
                "{params.out_prefix}" \
                > run_deeptmhmm.log 2>&1
        else
            echo "DeepTMHMM skipped because common.gpu is disabled."
        fi
        """


# -----------------------------------------------------------------------------
# Venn diagram
# -----------------------------------------------------------------------------
rule venn_diagram:
    params:
        working_dir=WORKING_DIR,
        output_dir=OUTPUT_DIR,
        out_prefix=OUT_PREFIX,
        fantasia_gene_go=os.path.join(FANTASIA_EVAL_OUTDIR, f"{OUT_PREFIX}_annotated_gene_go.tsv")

    conda:
        config["envs"]["assembly_annotation"]

    shell:
        """
        cd "{params.working_dir}/{params.output_dir}"
        {SNAKEFILE_DIR}/08_visualization/vennplot.r \
            -i FANTASIA "{params.fantasia_gene_go}" \
            -i GO "12_interproscan_mito_nulcear/{params.out_prefix}_annotated_gene_go.tsv" \
            -i IPR "12_interproscan_mito_nulcear/{params.out_prefix}_annotated_protein_ipr.tsv" \
            -i diamond "11_diamond_blastp_mito_nuclear/{params.out_prefix}.informative_gene_list.tsv" \
            -i KAAS 10_kaas_nuclear_mito/kaas_annotated_genes.tsv \
            -a "08_FASTA/{params.out_prefix}_mito_nuclear_combined_pep.fa" \
            -o functional_venn.png
        """
