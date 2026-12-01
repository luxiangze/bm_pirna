nextflow.enable.dsl = 2

process BOWTIE_BUILD_STRUCTURAL_RNA {
    tag "${prefix}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/bowtie_index" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path fasta
    val prefix
    val pixi_bin

    output:
    tuple val(prefix), path("${prefix}.*.ebwt*"), emit: index

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    bowtie-build -f --quiet '${fasta}' '${prefix}'
    """
}

process BOWTIE2_BUILD_STRUCTURAL_RNA {
    tag "${prefix}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/bowtie2_index" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path fasta
    val prefix
    val pixi_bin

    output:
    tuple val(prefix), path("${prefix}.*.bt2*"), emit: index

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    bowtie2-build --threads '${task.cpus}' --quiet '${fasta}' '${prefix}'
    """
}

process BOWTIE_BUILD_TRANSPOSON {
    tag "${prefix}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/bowtie_index" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path fasta
    val prefix
    val pixi_bin

    output:
    tuple val(prefix), path("${prefix}.*.ebwt*"), emit: index

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    bowtie-build -f --quiet '${fasta}' '${prefix}'
    """
}

process BOWTIE_BUILD_GENOME {
    tag "${prefix}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/bowtie_index" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path fasta
    val prefix
    val pixi_bin

    output:
    tuple val(prefix), path("${prefix}.*.ebwt*"), emit: index

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    bowtie-build --threads '${task.cpus}' -f --quiet '${fasta}' '${prefix}'
    """
}

process SMRNA_QC {
    tag "${sample}"
    cpus params.qc_cpus
    maxForks params.qc_max_forks
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/qc" }, pattern: "qc/*.fq.gz", saveAs: { fn -> new File(fn).name }, mode: params.publish_dir_mode, overwrite: true, failOnError: true, enabled: params.save_qc_fastq
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/qc/${params.length_filter}_length_filtered" }, pattern: "length_filtered/*.fq.gz", saveAs: { fn -> new File(fn).name }, mode: params.publish_dir_mode, overwrite: true, failOnError: true, enabled: params.save_qc_fastq && !(params.length_filter in [null, true, false]) && !(params.length_filter.toString().trim().toLowerCase() in ['', 'false', 'null', 'none'])
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/qc_reports/fastqc" }, pattern: "fastqc/*_fastqc.*", saveAs: { fn -> new File(fn).name }, mode: params.publish_dir_mode, overwrite: true, failOnError: true, enabled: !params.skip_fastqc
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/qc_reports/cutadapt" }, pattern: "*.cutadapt.json", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), val(fastq_spec), val(is_remote), val(adapter), val(rm_adapter)
    val length_min_sec
    val length_max_sec
    val pixi_bin

    output:
    tuple val(sample), path("qc/${sample}.fq.gz"), emit: qc_fastq
    tuple val(sample), path("length_filtered/${sample}.fq.gz"), optional: true, emit: length_filtered_fastq
    path "${sample}.cutadapt.json", emit: cutadapt_json
    path "fastqc/${sample}_fastqc.*", optional: true, emit: fastqc_reports

    script:
    def remoteFlag = is_remote ? '1' : '0'
    def rmAdapterFlag = rm_adapter ? '1' : '0'
    def skipFastqcFlag = params.skip_fastqc ? '1' : '0'
    def secFilterFlag = (length_min_sec != null && length_max_sec != null) ? '1' : '0'
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi

    mkdir -p _raw_fastq qc
    # Always delete downloaded remote FASTQs or local symlinks on exit, failure, or cancellation.
    trap 'rm -rf _raw_fastq' EXIT

    if [[ '${remoteFlag}' == '1' ]]; then
        RC_BIN=""
        if command -v '${params.rc_bin}' >/dev/null 2>&1; then
            RC_BIN="\$(command -v '${params.rc_bin}')"
        elif [[ -x "\${HOME}/.local/bin/rc" ]]; then
            RC_BIN="\${HOME}/.local/bin/rc"
        else
            echo "ERROR: rc binary '${params.rc_bin}' not found in PATH or \${HOME}/.local/bin/rc" >&2
            exit 1
        fi

        max_attempts=${params.download_retries}
        attempt=1
        dest="_raw_fastq/${sample}.fq.gz"
        while [[ \$attempt -le \$max_attempts ]]; do
            rm -f "\$dest"
            if "\$RC_BIN" --no-progress -q get '${fastq_spec}' "\$dest" && [[ -s "\$dest" ]]; then
                break
            fi
            rm -f "\$dest"
            if [[ \$attempt -eq \$max_attempts ]]; then
                echo "ERROR: failed to download '${fastq_spec}' after \${max_attempts} attempts" >&2
                exit 1
            fi
            echo "WARN: rc download failed (attempt \${attempt}/\${max_attempts}) for '${fastq_spec}'; retrying..." >&2
            sleep \$((attempt * 5))
            attempt=\$((attempt + 1))
        done
    else
        ln -s '${fastq_spec}' "_raw_fastq/${sample}.fq.gz"
    fi

    if [[ '${skipFastqcFlag}' != '1' ]]; then
        mkdir -p fastqc
        # Pass sample-named file/copy or rename output if FastQC follows symlink target.
        fastqc "_raw_fastq/${sample}.fq.gz" -o fastqc -t '${task.cpus}' --quiet
        if [[ ! -f "fastqc/${sample}_fastqc.html" ]]; then
            html_hit=\$(find fastqc -maxdepth 1 -name '*_fastqc.html' | head -n 1 || true)
            zip_hit=\$(find fastqc -maxdepth 1 -name '*_fastqc.zip' | head -n 1 || true)
            if [[ -n "\$html_hit" ]]; then
                mv "\$html_hit" "fastqc/${sample}_fastqc.html"
            fi
            if [[ -n "\$zip_hit" ]]; then
                mv "\$zip_hit" "fastqc/${sample}_fastqc.zip"
            fi
        fi
    fi

    CUTADAPT_ARGS=(
        -q '${params.cutadapt_quality}'
        -m '${params.min_length}'
        -M '${params.max_length}'
        -j '${task.cpus}'
        --json '${sample}.cutadapt.json'
        -o 'qc/${sample}.fq.gz'
    )
    if [[ '${rmAdapterFlag}' == '1' ]]; then
        CUTADAPT_ARGS+=(-a '${adapter}' --discard-untrimmed)
    fi
    cutadapt "\${CUTADAPT_ARGS[@]}" "_raw_fastq/${sample}.fq.gz"

    if [[ '${secFilterFlag}' == '1' ]]; then
        mkdir -p length_filtered
        seqkit seq -m '${length_min_sec}' -M '${length_max_sec}' -j '${task.cpus}' \\
            -o "length_filtered/${sample}.fq.gz" 'qc/${sample}.fq.gz'
    fi

    rm -rf _raw_fastq
    """
}

process QC_SUMMARY {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/qc_reports/cutadapt" }, pattern: 'cutadapt_summary.tsv', mode: params.publish_dir_mode, overwrite: true, failOnError: true
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/qc_reports" }, pattern: 'multiqc', mode: params.publish_dir_mode, overwrite: true, failOnError: true, enabled: !params.skip_multiqc

    input:
    path 'reports_in/*'
    path 'summarize_qc.py'
    val pixi_bin
    val repo_root

    output:
    path 'cutadapt_summary.tsv', emit: cutadapt_summary
    path 'multiqc', optional: true, emit: multiqc_dir

    script:
    def skipMultiqcFlag = params.skip_multiqc ? '1' : '0'
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" summarize_qc.py \\
        --cutadapt-json reports_in/*.cutadapt.json \\
        --output cutadapt_summary.tsv

    if [[ '${skipMultiqcFlag}' != '1' ]]; then
        mkdir -p multiqc
        multiqc reports_in -o multiqc -n multiqc_report --title 'smRNA-seq QC Report' --force
    fi
    """
}

process FILTER_STRUCTURAL_RNA {
    tag "${sample}"
    cpus params.bowtie_cpus
    maxForks params.bowtie_max_forks
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/structure_rna_filtered" }, pattern: "*.fq.gz", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), path(reads, stageAs: 'input_reads/*')
    tuple val(index_prefix), path(index_files)
    path 'bowtie_filter_sample.py'
    val aligner
    val bowtie2_args
    val pixi_bin
    val repo_root

    output:
    tuple val(sample), path("${sample}.fq.gz"), emit: fastq
    tuple val(sample), path("${sample}.struct.filter_count.tsv"), emit: count

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    EXTRA_ARGS=()
    if [[ '${aligner}' == 'bowtie2' && -n '${bowtie2_args}' ]]; then
        EXTRA_ARGS+=(--bowtie2-args '${bowtie2_args}')
    fi

    "\$PYTHON_BIN" bowtie_filter_sample.py \\
        --sample '${sample}' \\
        --input '${reads}' \\
        --index '${index_prefix}' \\
        --aligner '${aligner}' \\
        --mode exclude \\
        --mismatches '${params.structure_rna_mismatches}' \\
        --threads '${task.cpus}' \\
        --output '${sample}.fq.gz' \\
        --count-output '${sample}.struct.filter_count.tsv' \\
        "\${EXTRA_ARGS[@]}"
    """
}

process MERGE_STRUCTURAL_RNA_COUNTS {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/structure_rna_filtered" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'counts/*'
    path 'merge_tsv.py'
    val pixi_bin
    val repo_root

    output:
    path 'filtered_read_counts.tsv', emit: tsv

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" merge_tsv.py \\
        --inputs counts/*.tsv \\
        --output filtered_read_counts.tsv \\
        --sort-cols 0
    """
}

process COUNT_GENOME_MAPPED {
    tag "${sample}"
    cpus params.genome_cpus
    maxForks params.genome_max_forks

    input:
    tuple val(sample), path(reads, stageAs: 'input_reads/*')
    tuple val(index_prefix), path(index_files)
    path 'count_genome_mapped.py'
    path 'bowtie_filter_sample.py'
    val pixi_bin
    val repo_root

    output:
    tuple val(sample), path("${sample}.genome.filter_count.tsv"), emit: count

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" count_genome_mapped.py \\
        --sample '${sample}' \\
        --input '${reads}' \\
        --index '${index_prefix}' \\
        --mismatches '${params.genome_mismatches}' \\
        --threads '${task.cpus}' \\
        --output '${sample}.genome.filter_count.tsv'
    """
}

process MERGE_GENOME_MAPPED_COUNTS {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/genome_mapped" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'counts/*'
    path 'merge_tsv.py'
    val pixi_bin
    val repo_root

    output:
    path 'filtered_read_counts.tsv', emit: tsv

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" merge_tsv.py \\
        --inputs counts/*.tsv \\
        --output filtered_read_counts.tsv \\
        --sort-cols 0
    """
}

process FILTER_TRANSPOSON {
    tag "${sample}"
    cpus params.bowtie_cpus
    maxForks params.bowtie_max_forks
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/transposon_filtered" }, pattern: "*.transposon.fq.gz", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), path(reads, stageAs: 'input_reads/*')
    tuple val(index_prefix), path(index_files)
    path 'bowtie_filter_sample.py'
    val pixi_bin
    val repo_root

    output:
    tuple val(sample), path("${sample}.transposon.fq.gz"), emit: fastq
    tuple val(sample), path("${sample}.te.filter_count.tsv"), emit: count

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" bowtie_filter_sample.py \\
        --sample '${sample}' \\
        --input '${reads}' \\
        --index '${index_prefix}' \\
        --aligner bowtie1 \\
        --mode include \\
        --mismatches '${params.transposon_filter_mismatches}' \\
        --threads '${task.cpus}' \\
        --output '${sample}.transposon.fq.gz' \\
        --count-output '${sample}.te.filter_count.tsv'
    """
}

process MERGE_TRANSPOSON_FILTER_COUNTS {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/transposon_filtered" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'counts/*'
    path 'merge_tsv.py'
    val pixi_bin
    val repo_root

    output:
    path 'filtered_read_counts.tsv', emit: tsv

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" merge_tsv.py \\
        --inputs counts/*.tsv \\
        --output filtered_read_counts.tsv \\
        --sort-cols 0
    """
}

process PIRNA_STATS_SAMPLE {
    tag "${sample}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/pirna_stats/collapsed" }, pattern: "*.fa", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), path(reads, stageAs: 'input_reads/*')
    path 'pirna_stats_sample.py'
    val pixi_bin
    val repo_root

    output:
    tuple val(sample), path("${sample}.fa"), emit: collapsed
    path "${sample}.summary_stats.tsv", emit: summary_stats
    path "${sample}.length_distribution.tsv", emit: length_dist
    path "${sample}.first_nt_distribution.tsv", emit: first_nt
    path "${sample}.tenth_nt_distribution.tsv", emit: tenth_nt
    path "${sample}.nt_composition.tsv", emit: nt_comp

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" pirna_stats_sample.py \\
        --sample '${sample}' \\
        --input '${reads}' \\
        --output-dir .
    """
}

process MERGE_PIRNA_STATS {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/pirna_stats" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'summary/*'
    path 'length/*'
    path 'first/*'
    path 'tenth/*'
    path 'ntcomp/*'
    path 'merge_tsv.py'
    val pixi_bin
    val repo_root

    output:
    path 'summary_stats.tsv', emit: summary_stats
    path 'length_distribution.tsv', emit: length_dist
    path 'first_nt_distribution.tsv', emit: first_nt
    path 'tenth_nt_distribution.tsv', emit: tenth_nt
    path 'nt_composition.tsv', emit: nt_comp

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" merge_tsv.py --inputs summary/*.tsv --output summary_stats.tsv --sort-cols 0
    "\$PYTHON_BIN" merge_tsv.py --inputs length/*.tsv --output length_distribution.tsv --sort-cols 0,1 --numeric-cols 1
    "\$PYTHON_BIN" merge_tsv.py --inputs first/*.tsv --output first_nt_distribution.tsv --sort-cols 0
    "\$PYTHON_BIN" merge_tsv.py --inputs tenth/*.tsv --output tenth_nt_distribution.tsv --sort-cols 0
    "\$PYTHON_BIN" merge_tsv.py --inputs ntcomp/*.tsv --output nt_composition.tsv --sort-cols 0
    """
}

process TRANSPOSON_RPM_SAMPLE {
    tag "${sample}"
    cpus params.rpm_cpus
    maxForks params.rpm_max_forks

    input:
    tuple val(sample), path(collapsed_fa), path(filtered_counts)
    tuple val(index_prefix), path(index_files)
    path 'transposon_rpm_sample.py'
    val pixi_bin
    val repo_root

    output:
    path "${sample}.te_rpm.tsv", emit: te_rpm

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    "\$PYTHON_BIN" transposon_rpm_sample.py \\
        --sample '${sample}' \\
        --fasta '${collapsed_fa}' \\
        --filtered-counts '${filtered_counts}' \\
        --index '${index_prefix}' \\
        --mismatches '${params.rpm_mismatches}' \\
        --threads '${task.cpus}' \\
        --output '${sample}.te_rpm.tsv'
    """
}

process AGGREGATE_TRANSPOSON_RPM {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/transposon_rpm" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'rpm_inputs/*'
    path 'aggregate_transposon_rpm.py'
    val te_class_path
    val sample_map_path
    val pixi_bin
    val repo_root

    output:
    path 'transposon_rpm_matrix.tsv', emit: rpm_matrix
    path 'transposon_count_matrix.tsv', emit: count_matrix
    path 'te_top_class_rpm_matrix.tsv', optional: true, emit: top_class_matrix
    path 'te_sub_class_rpm_matrix.tsv', optional: true, emit: sub_class_matrix
    path 'transposon_fold_change.tsv', optional: true, emit: fold_change
    path 'fc_*_vs_*.tsv', optional: true, emit: pair_fold_changes

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    if [[ -n '${repo_root}' ]]; then
        export PYTHONPATH="${repo_root}\${PYTHONPATH:+:\${PYTHONPATH}}"
    fi
    PYTHON_BIN="\$(command -v python3 || command -v python)"

    EXTRA_ARGS=()
    if [[ -n '${te_class_path}' ]]; then
        EXTRA_ARGS+=(--te-class '${te_class_path}')
    fi
    if [[ -n '${sample_map_path}' ]]; then
        EXTRA_ARGS+=(--sample-map '${sample_map_path}')
    fi

    "\$PYTHON_BIN" aggregate_transposon_rpm.py \\
        --inputs rpm_inputs/*.te_rpm.tsv \\
        --output-dir . \\
        --pseudocount '${params.pseudocount}' \\
        "\${EXTRA_ARGS[@]}"
    """
}

process PLOT_LENGTH_DISTRIBUTION {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/plots" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'length_distribution.tsv'
    path 'filtered_read_counts.tsv'
    path 'sample_map.csv'
    path 'piRNA_length_distribution.R'
    val r_bin
    val repo_root

    output:
    path '*.tsv', optional: true, emit: tsvs
    path '*.png', optional: true, emit: pngs
    path '*.pdf', optional: true, emit: pdfs

    script:
    """
    R_BIN='${r_bin}'
    if [[ -n '${repo_root}' && -f '${repo_root}/renv/activate.R' ]]; then
        RENV_LIB="\$("\$R_BIN" --vanilla -e 'if (requireNamespace("renv", quietly=TRUE)) { suppressMessages(renv::load(commandArgs(TRUE)[1])); cat(.libPaths(), sep=":") }' '${repo_root}')"
        if [[ -n "\$RENV_LIB" ]]; then
            export R_LIBS="\${RENV_LIB}\${R_LIBS:+:\${R_LIBS}}"
        fi
    fi

    "\$R_BIN" --vanilla piRNA_length_distribution.R \\
        --length-dist length_distribution.tsv \\
        --filter-summary filtered_read_counts.tsv \\
        --sample-map sample_map.csv \\
        --output-dir . \\
        --format '${params.plot_formats}' \\
        --length-min '${params.plot_length_min}' \\
        --length-max '${params.plot_length_max}'
    """
}

process PLOT_NT_DISTRIBUTION {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/plots" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'first_nt_distribution.tsv'
    path 'tenth_nt_distribution.tsv'
    path 'sample_map.csv'
    path 'piRNA_nt_distribution.R'
    val r_bin
    val repo_root

    output:
    path '*.png', optional: true, emit: pngs
    path '*.pdf', optional: true, emit: pdfs

    script:
    """
    R_BIN='${r_bin}'
    if [[ -n '${repo_root}' && -f '${repo_root}/renv/activate.R' ]]; then
        RENV_LIB="\$("\$R_BIN" --vanilla -e 'if (requireNamespace("renv", quietly=TRUE)) { suppressMessages(renv::load(commandArgs(TRUE)[1])); cat(.libPaths(), sep=":") }' '${repo_root}')"
        if [[ -n "\$RENV_LIB" ]]; then
            export R_LIBS="\${RENV_LIB}\${R_LIBS:+:\${R_LIBS}}"
        fi
    fi

    "\$R_BIN" --vanilla piRNA_nt_distribution.R \\
        --first-nt first_nt_distribution.tsv \\
        --tenth-nt tenth_nt_distribution.tsv \\
        --sample-map sample_map.csv \\
        --output-dir . \\
        --format '${params.plot_formats}'
    """
}

process PLOT_TE_RPM {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/plots" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path 'te_top_class_rpm_matrix.tsv'
    path 'te_sub_class_rpm_matrix.tsv'
    path 'sample_map.csv'
    path '05_te_rpm_visualization.R'
    val r_bin
    val repo_root

    output:
    path '*.png', optional: true, emit: pngs
    path '*.pdf', optional: true, emit: pdfs

    script:
    """
    R_BIN='${r_bin}'
    if [[ -n '${repo_root}' && -f '${repo_root}/renv/activate.R' ]]; then
        RENV_LIB="\$("\$R_BIN" --vanilla -e 'if (requireNamespace("renv", quietly=TRUE)) { suppressMessages(renv::load(commandArgs(TRUE)[1])); cat(.libPaths(), sep=":") }' '${repo_root}')"
        if [[ -n "\$RENV_LIB" ]]; then
            export R_LIBS="\${RENV_LIB}\${R_LIBS:+:\${R_LIBS}}"
        fi
    fi

    "\$R_BIN" --vanilla 05_te_rpm_visualization.R \\
        --top-class te_top_class_rpm_matrix.tsv \\
        --sub-class te_sub_class_rpm_matrix.tsv \\
        --sample-map sample_map.csv \\
        --output-dir . \\
        --format '${params.plot_formats}' \\
        --rpm-threshold '${params.plot_rpm_threshold}'
    """
}

workflow {
    def isRemotePath = { path ->
        path.fileSystem != java.nio.file.FileSystems.default
    }

    def displayPath = { path ->
        isRemotePath.call(path) ? path.toUriString() : path.toString()
    }

    def resolvePath = { base, value ->
        def raw = value.toString().trim()
        def path = (raw ==~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\/.+/ || raw.startsWith('/'))
            ? file(raw, glob: false)
            : base.resolve(raw)
        path.normalize()
    }

    def checkedPath = { base, value, label, directory = false, hint = '', allowRemote = true ->
        if (!value || !value.toString().trim()) {
            error "${label} is not specified.${hint}"
        }
        def path = resolvePath.call(base, value)
        def remote = isRemotePath.call(path)
        if (remote && !allowRemote) {
            error "${label} must be a local path: ${displayPath.call(path)}${hint}"
        }
        def ok = directory ? path.isDirectory() : path.isFile()
        if (ok && !remote) {
            ok = java.nio.file.Files.isReadable(path)
        }
        if (!ok) {
            error "${label} not found or unreadable: ${displayPath.call(path)}${hint}"
        }
        remote ? path : path.toRealPath()
    }

    def findExistingParent
    findExistingParent = { p ->
        if (p == null) {
            return null
        }
        java.nio.file.Files.exists(p) ? p : findExistingParent.call(p.parent)
    }

    def parseBoolStrict = { rawVal, label ->
        def text = rawVal.toString().trim().toLowerCase()
        if (text in ['true', '1', 'yes']) {
            return true
        }
        if (text in ['false', '0', 'no']) {
            return false
        }
        error "Invalid boolean value '${rawVal}' for ${label}; expected true or false."
    }

    def normalizeOptionalText = { value ->
        if (value == null || value instanceof Boolean) {
            return ''
        }
        def text = value.toString().trim()
        // Nextflow CLI turns `--param ""` into boolean/string `true`.
        if (!text || text.toLowerCase() in ['true', 'false', 'null', 'none']) {
            return ''
        }
        text
    }

    // Validate scalar parameters eagerly
    def allowedPublishModes = ['link', 'copy', 'symlink', 'rellink', 'move'] as Set
    def publishMode = params.publish_dir_mode ? params.publish_dir_mode.toString().trim() : ''
    if (!(publishMode in allowedPublishModes)) {
        error "Invalid --publish_dir_mode '${params.publish_dir_mode}'. Allowed values: ${allowedPublishModes.sort().join(', ')}."
    }
    if ((params.qc_max_forks as int) < 1 || (params.bowtie_max_forks as int) < 1 ||
            (params.genome_max_forks as int) < 1 || (params.rpm_max_forks as int) < 1) {
        error 'All *_max_forks parameters must be >= 1.'
    }
    if ((params.qc_cpus as int) < 1 || (params.bowtie_cpus as int) < 1 ||
            (params.genome_cpus as int) < 1 || (params.rpm_cpus as int) < 1) {
        error 'All *_cpus parameters must be >= 1.'
    }
    if ((params.download_retries as int) < 1) {
        error "Invalid --download_retries '${params.download_retries}': must be >= 1."
    }
    if ((params.cutadapt_quality as int) < 0) {
        error "Invalid --cutadapt_quality '${params.cutadapt_quality}': must be >= 0."
    }
    if ((params.min_length as int) < 1 || (params.max_length as int) < (params.min_length as int)) {
        error "Invalid cutadapt length bounds: min_length (${params.min_length}) must be >= 1 and <= max_length (${params.max_length})."
    }
    if ((params.structure_rna_mismatches as int) < 0 || (params.transposon_filter_mismatches as int) < 0 ||
            (params.genome_mismatches as int) < 0 || (params.rpm_mismatches as int) < 0) {
        error 'Mismatch counts (*_mismatches) must be >= 0.'
    }
    def structureAligner = params.structure_rna_aligner
        ? params.structure_rna_aligner.toString().trim().toLowerCase()
        : ''
    if (!(structureAligner in ['bowtie1', 'bowtie2'])) {
        error "Invalid --structure_rna_aligner '${params.structure_rna_aligner}': expected 'bowtie1' or 'bowtie2'."
    }
    def structureBowtie2Args = normalizeOptionalText.call(params.structure_rna_bowtie2_args)
    if (structureBowtie2Args.contains("'") || structureBowtie2Args.contains('"') ||
            structureBowtie2Args.contains('\n') || structureBowtie2Args.contains('\r')) {
        error "Invalid --structure_rna_bowtie2_args: contains unsupported quotes or newlines."
    }
    def rpmNormMode = params.rpm_norm_mode
        ? params.rpm_norm_mode.toString().trim().toLowerCase()
        : ''
    if (!(rpmNormMode in ['genome_mapped', 'structure_filtered'])) {
        error "Invalid --rpm_norm_mode '${params.rpm_norm_mode}': expected 'genome_mapped' or 'structure_filtered'."
    }
    if ((params.plot_length_min as int) < 1 || (params.plot_length_max as int) < (params.plot_length_min as int)) {
        error "Invalid plot length bounds: plot_length_min (${params.plot_length_min}) must be >= 1 and <= plot_length_max (${params.plot_length_max})."
    }

    def lengthMinSec = null
    def lengthMaxSec = null
    def lengthFilterStr = normalizeOptionalText.call(params.length_filter)
    if (lengthFilterStr) {
        def matcher = (lengthFilterStr =~ /^(\d+)-(\d+)$/)
        if (!matcher.matches()) {
            error "Invalid --length_filter '${params.length_filter}': expected '<min>-<max>' (e.g. '23-35') or empty to disable."
        }
        lengthMinSec = matcher[0][1] as int
        lengthMaxSec = matcher[0][2] as int
        if (lengthMinSec < 1 || lengthMinSec > lengthMaxSec) {
            error "Invalid --length_filter '${params.length_filter}': min must be >= 1 and <= max."
        }
    }

    def plotFormatList = params.plot_formats.toString().split(',').collect { it.trim().toLowerCase() }.findAll { it }
    if (!plotFormatList || plotFormatList.any { !(it in ['png', 'pdf']) }) {
        error "Invalid --plot_formats '${params.plot_formats}': expected comma-separated values from png, pdf."
    }

    if (!params.outdir || !params.outdir.toString().trim()) {
        error 'Specify a valid --outdir.'
    }
    def outdirRaw = params.outdir.toString().trim()
    if (publishMode == 'link') {
        if (outdirRaw ==~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\/.+/) {
            error "--publish_dir_mode link cannot be used with a remote --outdir (${outdirRaw}); pass --publish_dir_mode copy."
        }
        def outPath = resolvePath.call(launchDir, outdirRaw).toAbsolutePath().normalize()
        def outProbe = findExistingParent.call(outPath)
        def workProbe = findExistingParent.call(workflow.workDir.toAbsolutePath().normalize())
        if (outProbe != null && workProbe != null &&
                java.nio.file.Files.getFileStore(outProbe) != java.nio.file.Files.getFileStore(workProbe)) {
            error "--publish_dir_mode link requires workDir (${workflow.workDir}) and --outdir (${outPath}) to be on the same filesystem; pass --publish_dir_mode copy or place both on the same filesystem."
        }
    }

    // Validate rc config
    def defaultRcAlias = params.rc_alias ? params.rc_alias.toString().trim() : ''
    if (!defaultRcAlias || defaultRcAlias.contains("'") || defaultRcAlias.contains('/')) {
        error "Invalid --rc_alias: ${params.rc_alias}"
    }
    def rcAliasSet = params.rc_aliases.toString().split(',').collect { it.trim() }.findAll { it } as Set
    rcAliasSet.add(defaultRcAlias)

    def rcBin = params.rc_bin ? params.rc_bin.toString().trim() : ''
    if (!rcBin || rcBin.contains("'")) {
        error "Invalid --rc_bin: ${params.rc_bin}"
    }

    def resolvedCheckRcBin = null
    def checkRemoteObject = { spec, label ->
        if (!resolvedCheckRcBin) {
            def homeRc = "${System.getProperty('user.home')}/.local/bin/rc"
            def candidates = rcBin.contains('/') ? [rcBin] : [rcBin, homeRc]
            resolvedCheckRcBin = candidates.find { cand ->
                try {
                    def probe = new ProcessBuilder([cand, '--version']).redirectErrorStream(true).start()
                    probe.inputStream.getText('UTF-8')
                    probe.waitFor() == 0
                } catch (IOException ignored) {
                    false
                }
            }
            if (!resolvedCheckRcBin) {
                error "Cannot find working rc binary (${rcBin}) for --check_remote."
            }
        }
        def proc = new ProcessBuilder([resolvedCheckRcBin, 'stat', spec]).redirectErrorStream(true).start()
        def outText = proc.inputStream.getText('UTF-8').trim()
        def exitCode = proc.waitFor()
        if (exitCode != 0) {
            error "${label} remote object check failed for '${spec}': ${outText}"
        }
    }

    def resolveFastqSpec = { base, rawValue, label ->
        if (!rawValue || !rawValue.toString().trim()) {
            error "${label} is not specified."
        }
        def raw = rawValue.toString().trim()
        if (raw.contains("'") || raw.contains('\n') || raw.contains('\r')) {
            error "${label} contains unsupported characters: ${raw}"
        }

        if (raw.startsWith('s3://')) {
            def body = raw.substring(5).replaceFirst('^/+', '')
            def slashIdx = body.indexOf('/')
            if (slashIdx <= 0 || slashIdx == body.length() - 1) {
                error "${label}: invalid S3 URI '${raw}', expected s3://<bucket>/<key>."
            }
            def rcSpec = "${defaultRcAlias}/${body}"
            if (params.check_remote) {
                checkRemoteObject.call(rcSpec, label)
            }
            return [spec: rcSpec, isRemote: true]
        }

        if (raw ==~ /^[A-Za-z][A-Za-z0-9+.-]*:\/\/.+/) {
            error "${label}: unsupported remote URI '${raw}'. On-demand FASTQ download supports local files, s3://<bucket>/<key>, or rc alias paths (${rcAliasSet.sort().join(', ')})."
        }

        def firstSlash = raw.indexOf('/')
        if (!raw.startsWith('/') && firstSlash > 0) {
            def prefix = raw.substring(0, firstSlash)
            if (prefix in rcAliasSet) {
                def parts = raw.split('/', -1).findAll { it }
                if (parts.size() < 3) {
                    error "${label}: invalid rc object path '${raw}', expected <alias>/<bucket>/<key>."
                }
                if (params.check_remote) {
                    checkRemoteObject.call(raw, label)
                }
                return [spec: raw, isRemote: true]
            }
        }

        def localPath = checkedPath.call(base, raw, label, false, '', false)
        def localSpec = localPath.toString()
        if (localSpec.contains("'") || localSpec.contains('\n') || localSpec.contains('\r')) {
            error "${label} resolved path contains unsupported characters: ${localSpec}"
        }
        return [spec: localSpec, isRemote: false]
    }

    // Resolve tool environment paths
    def pixiBinRaw = normalizeOptionalText.call(params.pixi_bin)
    def pixiBin = pixiBinRaw
        ? checkedPath.call(launchDir, pixiBinRaw, 'Pixi bin directory', true, '', false).toString()
        : ''
    def repoRootRaw = normalizeOptionalText.call(params.repo_root)
    def repoRoot = repoRootRaw
        ? checkedPath.call(launchDir, repoRootRaw, 'Repository root', true, '', false).toString()
        : ''

    // Validate samplesheet and cohort metadata
    if (!params.samplesheet) {
        error 'Specify --samplesheet (see samplesheet.example.csv).'
    }
    def sheetPath = resolvePath.call(launchDir, params.samplesheet)
    def sheet = checkedPath.call(launchDir, params.samplesheet, 'Samplesheet')
    def sheetBase = sheetPath.parent

    def adapterMap = [:]
    def adapterFileRaw = normalizeOptionalText.call(params.adapter_file)
    if (adapterFileRaw) {
        def adapterCsv = checkedPath.call(launchDir, adapterFileRaw, 'Adapter CSV')
        adapterCsv.splitCsv(header: true, strip: true, quote: '"').each { row ->
            def sName = row.sample?.toString()?.trim()
            if (!sName) {
                error "Adapter CSV ${adapterFileRaw} contains a row with empty sample name."
            }
            def adp = row.adapter ? row.adapter.toString().trim() : ''
            def rm = row.rm_adapter != null && row.rm_adapter.toString().trim() != ''
                ? parseBoolStrict.call(row.rm_adapter, "adapter_file rm_adapter for ${sName}")
                : true
            if (rm && !adp) {
                error "Adapter CSV ${adapterFileRaw}: sample '${sName}' has rm_adapter=true but empty adapter."
            }
            adapterMap[sName] = [adapter: adp, rm: rm]
        }
    }

    def defaultAdapter = normalizeOptionalText.call(params.default_adapter)
    if (defaultAdapter.contains("'") || defaultAdapter.contains('\n') || defaultAdapter.contains('\r') || (defaultAdapter =~ /\s/)) {
        error "Invalid --default_adapter: '${params.default_adapter}'"
    }

    def teClassRaw = normalizeOptionalText.call(params.te_class)
    def teClassPath = teClassRaw
        ? checkedPath.call(launchDir, teClassRaw, 'TE class CSV', false, '', false).toString()
        : ''

    def sampleMapFile = null
    def sampleMapPath = ''
    def sampleMapRaw = normalizeOptionalText.call(params.sample_map)
    if (sampleMapRaw) {
        sampleMapFile = checkedPath.call(launchDir, sampleMapRaw, 'Sample map CSV', false, '', false)
        sampleMapPath = sampleMapFile.toString()
    }

    def rBin = ''
    if (sampleMapPath && !params.skip_plots) {
        def rRaw = params.r_bin ? params.r_bin.toString().trim() : ''
        if (!rRaw || rRaw.contains("'")) {
            error "Invalid --r_bin: '${params.r_bin}'"
        }
        rBin = (rRaw.contains('/') || rRaw.startsWith('.'))
            ? checkedPath.call(launchDir, rRaw, 'Rscript binary', false, '', false).toString()
            : rRaw
    }

    // Parse and validate samplesheet rows eagerly
    def rows = sheet.splitCsv(header: true, strip: true, quote: '"')
    if (!rows) {
        error 'Samplesheet has no samples.'
    }
    def seenSamples = [] as Set
    def parsedSamples = rows.collect { row ->
        def sample = row.sample?.toString()?.trim()
        if (!(sample ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !seenSamples.add(sample)) {
            error "Invalid or duplicate sample name: ${sample}"
        }

        def rawFq = row.fastq ? row.fastq.toString().trim() : ''
        def rawFq1 = row.fastq_1 ? row.fastq_1.toString().trim() : ''
        if (rawFq && rawFq1 && rawFq != rawFq1) {
            error "${sample}: conflicting 'fastq' and 'fastq_1' columns."
        }
        def fqVal = rawFq ?: rawFq1
        if (!fqVal) {
            error "${sample}: missing 'fastq' (or 'fastq_1') value."
        }
        def fqSpec = resolveFastqSpec.call(sheetBase, fqVal, "${sample} FASTQ")

        def rowAdp = row.containsKey('adapter') && row.adapter != null ? row.adapter.toString().trim() : ''
        def rowRmRaw = row.containsKey('rm_adapter') && row.rm_adapter != null ? row.rm_adapter.toString().trim() : ''

        def finalAdp = ''
        def finalRm = false
        if (rowAdp || rowRmRaw) {
            if (rowRmRaw) {
                finalRm = parseBoolStrict.call(rowRmRaw, "${sample} rm_adapter")
                if (finalRm) {
                    finalAdp = rowAdp ?: (adapterMap[sample]?.adapter ?: defaultAdapter)
                    if (!finalAdp) {
                        error "${sample}: rm_adapter is true but no adapter sequence is available."
                    }
                }
            } else {
                finalRm = true
                finalAdp = rowAdp
            }
        } else if (adapterMap.containsKey(sample)) {
            finalAdp = adapterMap[sample].adapter
            finalRm = adapterMap[sample].rm
        } else if (defaultAdapter) {
            finalAdp = defaultAdapter
            finalRm = true
        } else {
            log.warn "No adapter config found for sample '${sample}'; running length filtering only."
        }

        if (finalAdp.contains("'") || finalAdp.contains('\n') || finalAdp.contains('\r') || (finalAdp =~ /\s/)) {
            error "${sample}: invalid adapter sequence '${finalAdp}'."
        }

        tuple(sample, fqSpec.spec, fqSpec.isRemote, finalRm ? finalAdp : '', finalRm)
    }

    // Resolve prebuilt Bowtie1/Bowtie2 index or build from FASTA
    def resolveBowtieIndex = { indexParam, fastaParam, label, aligner = 'bowtie1' ->
        def isBt2 = aligner == 'bowtie2'
        def extSmall = isBt2 ? '.1.bt2' : '.1.ebwt'
        def extLarge = isBt2 ? '.1.bt2l' : '.1.ebwtl'
        def globExt = isBt2 ? '*.bt2*' : '*.ebwt*'
        def engineLabel = isBt2 ? 'Bowtie2' : 'Bowtie1'

        def cleanIndex = normalizeOptionalText.call(indexParam)
        if (cleanIndex) {
            def prefixPath = resolvePath.call(launchDir, cleanIndex).toAbsolutePath().normalize()
            if (isRemotePath.call(prefixPath)) {
                error "${label} index must be a local path: ${displayPath.call(prefixPath)}"
            }
            def parentDir = prefixPath.parent
            def prefixName = prefixPath.fileName.toString()
            if (!parentDir || !parentDir.isDirectory()) {
                error "${label} index directory not found: ${prefixPath}"
            }
            def hasSmall = java.nio.file.Files.isReadable(parentDir.resolve("${prefixName}${extSmall}"))
            def hasLarge = java.nio.file.Files.isReadable(parentDir.resolve("${prefixName}${extLarge}"))
            if (!hasSmall && !hasLarge) {
                error "${label} ${engineLabel} index not found at prefix: ${prefixPath}"
            }
            def idxFiles = files("${parentDir.toRealPath()}/${prefixName}.${globExt}")
            if (!idxFiles || idxFiles.isEmpty()) {
                error "No ${engineLabel} index files matched for ${prefixPath}"
            }
            return [prebuilt: true, channel: channel.value(tuple(prefixName, idxFiles))]
        }
        def cleanFasta = normalizeOptionalText.call(fastaParam)
        def fastaPath = checkedPath.call(launchDir, cleanFasta, "${label} FASTA", false, '', false)
        return [prebuilt: false, fasta: fastaPath]
    }

    def structIdxSpec = resolveBowtieIndex.call(
        params.structure_rna_index, params.structure_rna_fasta, 'Structural RNA', structureAligner
    )
    def teIdxSpec = resolveBowtieIndex.call(
        params.transposon_index, params.transposon_fasta, 'Transposon', 'bowtie1'
    )

    def structIndexCh = structIdxSpec.prebuilt
        ? structIdxSpec.channel
        : (structureAligner == 'bowtie2'
            ? BOWTIE2_BUILD_STRUCTURAL_RNA(structIdxSpec.fasta, 'bm_structure_rna_index', pixiBin).index
            : BOWTIE_BUILD_STRUCTURAL_RNA(structIdxSpec.fasta, 'bm_structure_rna_index', pixiBin).index)

    def teIndexCh = teIdxSpec.prebuilt
        ? teIdxSpec.channel
        : BOWTIE_BUILD_TRANSPOSON(teIdxSpec.fasta, 'bm_transposon_index', pixiBin).index

    def genomeIdxSpec = null
    if (rpmNormMode == 'genome_mapped') {
        genomeIdxSpec = resolveBowtieIndex.call(
            params.genome_index, params.genome_fasta, 'Genome', 'bowtie1'
        )
    }

    // Helper script paths
    def summarizeQcScript = checkedPath.call(projectDir, 'scripts/summarize_qc.py', 'summarize_qc.py', false, '', false)
    def filterScript = checkedPath.call(projectDir, 'scripts/bowtie_filter_sample.py', 'bowtie_filter_sample.py', false, '', false)
    def countGenomeScript = checkedPath.call(projectDir, 'scripts/count_genome_mapped.py', 'count_genome_mapped.py', false, '', false)
    def mergeTsvScript = checkedPath.call(projectDir, 'scripts/merge_tsv.py', 'merge_tsv.py', false, '', false)
    def statsScript = checkedPath.call(projectDir, 'scripts/pirna_stats_sample.py', 'pirna_stats_sample.py', false, '', false)
    def teRpmScript = checkedPath.call(projectDir, 'scripts/transposon_rpm_sample.py', 'transposon_rpm_sample.py', false, '', false)
    def aggRpmScript = checkedPath.call(projectDir, 'scripts/aggregate_transposon_rpm.py', 'aggregate_transposon_rpm.py', false, '', false)

    // Stage 1: QC & length filtering
    samplesCh = channel.fromList(parsedSamples)
    qcOut = SMRNA_QC(samplesCh, lengthMinSec, lengthMaxSec, pixiBin)

    QC_SUMMARY(
        qcOut.cutadapt_json.mix(qcOut.fastqc_reports).collect(),
        summarizeQcScript,
        pixiBin,
        repoRoot
    )

    downstreamQc = lengthMinSec != null ? qcOut.length_filtered_fastq : qcOut.qc_fastq

    // Stage 2: Structural RNA exclusion
    structFiltered = FILTER_STRUCTURAL_RNA(
        downstreamQc,
        structIndexCh,
        filterScript,
        structureAligner,
        structureBowtie2Args,
        pixiBin,
        repoRoot
    )
    structCountsMerged = MERGE_STRUCTURAL_RNA_COUNTS(
        structFiltered.count.map { _sample, countFile -> countFile }.collect(),
        mergeTsvScript,
        pixiBin,
        repoRoot
    )

    // Stage 2b: Optional genome mapping count for exogenous-contamination-free RPM denominator
    def normCountsPerSample
    def normCountsMerged
    if (rpmNormMode == 'genome_mapped') {
        def genomeIndexCh = genomeIdxSpec.prebuilt
            ? genomeIdxSpec.channel
            : BOWTIE_BUILD_GENOME(genomeIdxSpec.fasta, 'bm_genome_index', pixiBin).index
        genomeMapped = COUNT_GENOME_MAPPED(
            structFiltered.fastq,
            genomeIndexCh,
            countGenomeScript,
            filterScript,
            pixiBin,
            repoRoot
        )
        genomeCountsMerged = MERGE_GENOME_MAPPED_COUNTS(
            genomeMapped.count.map { _sample, countFile -> countFile }.collect(),
            mergeTsvScript,
            pixiBin,
            repoRoot
        )
        normCountsPerSample = genomeMapped.count
        normCountsMerged = genomeCountsMerged.tsv
    } else {
        normCountsPerSample = structFiltered.count
        normCountsMerged = structCountsMerged.tsv
    }

    // Stage 3: Transposon-derived piRNA selection
    teFiltered = FILTER_TRANSPOSON(structFiltered.fastq, teIndexCh, filterScript, pixiBin, repoRoot)
    MERGE_TRANSPOSON_FILTER_COUNTS(
        teFiltered.count.map { _sample, countFile -> countFile }.collect(),
        mergeTsvScript,
        pixiBin,
        repoRoot
    )

    // Stage 4: piRNA statistics & collapsed FASTA
    pirnaStats = PIRNA_STATS_SAMPLE(teFiltered.fastq, statsScript, pixiBin, repoRoot)
    mergedStats = MERGE_PIRNA_STATS(
        pirnaStats.summary_stats.collect(),
        pirnaStats.length_dist.collect(),
        pirnaStats.first_nt.collect(),
        pirnaStats.tenth_nt.collect(),
        pirnaStats.nt_comp.collect(),
        mergeTsvScript,
        pixiBin,
        repoRoot
    )

    // Stage 5: Transposon RPM quantification (per-sample then cohort aggregation)
    rpmInputs = pirnaStats.collapsed.join(normCountsPerSample)
    teRpmPerSample = TRANSPOSON_RPM_SAMPLE(rpmInputs, teIndexCh, teRpmScript, pixiBin, repoRoot)
    aggRpm = AGGREGATE_TRANSPOSON_RPM(
        teRpmPerSample.te_rpm.collect(),
        aggRpmScript,
        teClassPath,
        sampleMapPath,
        pixiBin,
        repoRoot
    )

    // Stage 6: Optional R visualizations when sample_map is provided
    if (sampleMapFile != null && !params.skip_plots) {
        plotLengthScript = checkedPath.call(projectDir, '../../scripts/smRNA-seq/piRNA_length_distribution.R', 'piRNA_length_distribution.R', false, '', false)
        plotNtScript = checkedPath.call(projectDir, '../../scripts/smRNA-seq/piRNA_nt_distribution.R', 'piRNA_nt_distribution.R', false, '', false)

        PLOT_LENGTH_DISTRIBUTION(
            mergedStats.length_dist,
            normCountsMerged,
            sampleMapFile,
            plotLengthScript,
            rBin,
            repoRoot
        )
        PLOT_NT_DISTRIBUTION(
            mergedStats.first_nt,
            mergedStats.tenth_nt,
            sampleMapFile,
            plotNtScript,
            rBin,
            repoRoot
        )

        if (teClassPath) {
            plotTeRpmScript = checkedPath.call(projectDir, '../../scripts/05_te_rpm_visualization.R', '05_te_rpm_visualization.R', false, '', false)
            PLOT_TE_RPM(
                aggRpm.top_class_matrix,
                aggRpm.sub_class_matrix,
                sampleMapFile,
                plotTeRpmScript,
                rBin,
                repoRoot
            )
        }
    }
}
