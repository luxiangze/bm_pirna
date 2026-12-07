nextflow.enable.dsl = 2

process BOWTIE_BUILD_SILKBASE_GENOME {
    tag "${prefix}"
    publishDir { "${params.bowtie_index_outdir.toString().replaceAll('/+$', '')}" }, mode: 'copy', overwrite: true, failOnError: true

    input:
    path genome_fasta
    val prefix
    val pixi_bin

    output:
    tuple val(prefix), path("${prefix}.*.ebwt*"), emit: index

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    bowtie-build --threads '${task.cpus}' -f --quiet '${genome_fasta}' '${prefix}'
    """
}

process ENRICH_REPEATMASKER_OUT {
    tag "SilkBase_RM"
    publishDir { "${params.classified_rm_outdir.toString().replaceAll('/+$', '')}" }, pattern: "*.classified.out", mode: 'copy', overwrite: true, failOnError: true
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/references" }, pattern: "*.stats.tsv", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    path rm_out
    path te_class_csv
    val out_filename
    val scripts_dir
    val pixi_bin

    output:
    path "${out_filename}", emit: classified_out
    path "${out_filename}.stats.tsv", emit: stats_tsv

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    python3 '${scripts_dir}/enrich_repeatmasker_out.py' \
        --rm-out '${rm_out}' \
        --te-class-csv '${te_class_csv}' \
        --output '${out_filename}' \
        --stats-tsv '${out_filename}.stats.tsv'
    """
}

process COLLAPSE_FASTQ {
    tag "${sample}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/collapse_stats" }, pattern: "*.collapse_stats.tsv", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), path(fastq)
    val scripts_dir
    val pixi_bin

    output:
    tuple val(sample), path("${sample}.collapsed.fa.gz"), emit: collapsed
    path "${sample}.collapse_stats.tsv", emit: stats_tsv

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    python3 '${scripts_dir}/collapse_fastq.py' \
        --fastq '${fastq}' \
        --sample '${sample}' \
        --output-fasta '${sample}.collapsed.fa.gz' \
        --stats-tsv '${sample}.collapse_stats.tsv'
    """
}

process POOL_COLLAPSED_FASTAS {
    tag "${pool_name}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/collapse_stats" }, pattern: "*.pool_stats.tsv", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(pool_name), path(fastas)
    val scripts_dir
    val pixi_bin

    output:
    tuple val(pool_name), path("${pool_name}.collapsed.fa.gz"), emit: collapsed
    path "${pool_name}.pool_stats.tsv", emit: stats_tsv

    script:
    def fastaArgs = fastas.collect { f -> "'${f}'" }.join(' ')
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    python3 '${scripts_dir}/pool_collapsed_fastas.py' \
        --pool-name '${pool_name}' \
        --fastas ${fastaArgs} \
        --output-fasta '${pool_name}.collapsed.fa.gz' \
        --stats-tsv '${pool_name}.pool_stats.tsv'
    """
}

process BOWTIE_MAP_AND_REALLOCATE {
    tag "${sample}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/mapping_stats" }, pattern: "*.{mapping,reallocate}_stats.tsv", mode: params.publish_dir_mode, overwrite: true, failOnError: true
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/maps" }, pattern: "*.weighted.eland3.map*", mode: params.publish_dir_mode, overwrite: true, failOnError: true, enabled: (params.save_weighted_maps.toString().trim().toLowerCase() in ['true', '1', 'yes'])
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/maps" }, pattern: "*.eland3.map", mode: params.publish_dir_mode, overwrite: true, failOnError: true, enabled: (params.save_raw_maps.toString().trim().toLowerCase() in ['true', '1', 'yes'])

    input:
    tuple val(sample), path(collapsed_fasta)
    tuple val(index_prefix), path(index_files)
    val scripts_dir
    val vendor_dir
    val pixi_bin

    output:
    tuple val(sample), path("${sample}.weighted.eland3.map*"), emit: weighted_map
    path "${sample}.mapping_stats.tsv", emit: mapping_stats
    path "${sample}.reallocate_stats.tsv", optional: true, emit: reallocate_stats
    path "${sample}.eland3.map", optional: true, emit: raw_map

    script:
    def keepRawFlag = (params.save_raw_maps.toString().trim().toLowerCase() in ['true', '1', 'yes']) ? '1' : '0'
    def compressWeightedFlag = (params.compress_weighted_maps.toString().trim().toLowerCase() in ['true', '1', 'yes']) ? '1' : '0'
    def compressThreads = Math.min(4, (task.cpus ?: 1) as int)
    def usePerlRealloc = (params.reallocator?.toString()?.toLowerCase() == 'perl') ? '1' : '0'
    def weightedRaw = "${sample}.eland3.map.weighted-${params.reallocate_perimeter}-${params.reallocate_resolution}-${params.reallocate_shape}-${params.reallocate_cutoff}"
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi

    mkdir -p _sort_tmp
    trap 'rm -rf _sort_tmp' EXIT

    python3 '${scripts_dir}/bowtie_to_eland3.py' \
        --collapsed-fasta '${collapsed_fasta}' \
        --bowtie-index '${index_prefix}' \
        --sample '${sample}' \
        --threads '${task.cpus}' \
        --mismatches '${params.bowtie_mismatches}' \
        --max-hits-per-seq '${params.bowtie_max_hits}' \
        --sort-mem '${params.sort_mem}' \
        --sort-parallel '${params.sort_parallel}' \
        --sort-tmp _sort_tmp \
        --output-map '${sample}.eland3.map' \
        --stats-tsv '${sample}.mapping_stats.tsv'

    if [[ '${usePerlRealloc}' == '1' ]]; then
        perl '${vendor_dir}/reallocate.pl' \
            '${sample}.eland3.map' \
            '${params.reallocate_perimeter}' \
            '${params.reallocate_resolution}' \
            '${params.reallocate_shape}' \
            '${params.reallocate_cutoff}'

        if [[ ! -s '${weightedRaw}' ]]; then
            echo "ERROR: Expected weighted map output '${weightedRaw}' is missing or empty." >&2
            exit 1
        fi
        mv '${weightedRaw}' '${sample}.weighted.eland3.map'
    else
        python3 '${scripts_dir}/reallocate_eland3.py' \
            --input-map '${sample}.eland3.map' \
            --output-map '${sample}.weighted.eland3.map' \
            --perimeter '${params.reallocate_perimeter}' \
            --resolution '${params.reallocate_resolution}' \
            --shape '${params.reallocate_shape}' \
            --cutoff '${params.reallocate_cutoff}' \
            --stats-tsv '${sample}.reallocate_stats.tsv'
    fi

    if [[ '${keepRawFlag}' == '0' ]]; then
        rm -f '${sample}.eland3.map'
    fi

    if [[ '${compressWeightedFlag}' == '1' ]]; then
        if command -v pigz >/dev/null 2>&1; then
            pigz -f -p '${compressThreads}' -6 '${sample}.weighted.eland3.map'
        else
            gzip -f -6 '${sample}.weighted.eland3.map'
        fi
    fi
    """
}

process RUN_PROTRAC {
    tag "${sample}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/protrac" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), path(weighted_map)
    path genome_fasta
    path classified_rm_out
    val vendor_dir
    val pixi_bin

    output:
    path "${sample}.results.table", emit: results_table
    path "${sample}.clusters.gtf", emit: clusters_gtf
    path "${sample}.clusters.fasta", optional: true, emit: clusters_fasta
    path "${sample}.protrac.log", emit: log_file

    script:
    def htmlFlag = (params.protrac_html.toString().trim().toLowerCase() in ['true', '1', 'yes']) ? '' : '-nohtml'
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi

    map_input='${weighted_map}'
    tmp_map=''
    cleanup() {
        if [[ -n "\${tmp_map}" && -f "\${tmp_map}" ]]; then
            rm -f "\${tmp_map}"
        fi
    }
    trap cleanup EXIT

    if [[ "\${map_input}" == *.gz ]]; then
        tmp_map="_protrac_in_${sample}.weighted.eland3.map"
        if command -v pigz >/dev/null 2>&1; then
            pigz -dc "\${map_input}" > "\${tmp_map}"
        else
            gzip -dc "\${map_input}" > "\${tmp_map}"
        fi
        map_input="\${tmp_map}"
    fi

    perl '${vendor_dir}/proTRAC_2.4.3.pl' \
        -map "\${map_input}" \
        -format ELAND3 \
        -genome '${genome_fasta}' \
        -repeatmasker '${classified_rm_out}' \
        -pimin '${params.protrac_pimin}' \
        -pimax '${params.protrac_pimax}' \
        -pisize '${params.protrac_pisize}' \
        -1Tor10A '${params.protrac_1tor10a}' \
        -1Tand10A '${params.protrac_1tand10a}' \
        -pdens '${params.protrac_pdens}' \
        -swsize '${params.protrac_swsize}' \
        -swincr '${params.protrac_swincr}' \
        -clsize '${params.protrac_clsize}' \
        -clstrand '${params.protrac_clstrand}' \
        -clsplit '${params.protrac_clsplit}' \
        -nomotif \
        -nofaspi \
        ${htmlFlag} \
        > '${sample}.protrac.log' 2>&1

    shopt -s nullglob
    out_dirs=( proTRAC_* )
    shopt -u nullglob
    if [[ \${#out_dirs[@]} -ne 1 ]]; then
        echo "ERROR: Expected exactly 1 proTRAC_* directory for ${sample}, found \${#out_dirs[@]}" >&2
        tail -n 50 '${sample}.protrac.log' >&2 || true
        exit 1
    fi

    protrac_dir="\${out_dirs[0]}"
    cp "\${protrac_dir}/results.table" '${sample}.results.table'
    cp "\${protrac_dir}/clusters.gtf" '${sample}.clusters.gtf'
    if [[ -f "\${protrac_dir}/clusters.fasta" ]]; then
        cp "\${protrac_dir}/clusters.fasta" '${sample}.clusters.fasta'
    fi
    """
}

process SUMMARIZE_WT_CLUSTERS {
    tag "WT_summary"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/wt_qc_report/data" }, pattern: "data/*", saveAs: { fn -> new File(fn).name }, mode: params.publish_dir_mode, overwrite: true, failOnError: true
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/wt_qc_report/figures" }, pattern: "figures/*", saveAs: { fn -> new File(fn).name }, mode: params.publish_dir_mode, overwrite: true, failOnError: true
    publishDir { "${params.ccds_data_outdir.toString().replaceAll('/+$', '')}" }, pattern: "data/*", saveAs: { fn -> new File(fn).name }, mode: 'copy', overwrite: true, failOnError: true, enabled: params.publish_ccds_wt
    publishDir { "${params.ccds_fig_outdir.toString().replaceAll('/+$', '')}" }, pattern: "figures/*", saveAs: { fn -> new File(fn).name }, mode: 'copy', overwrite: true, failOnError: true, enabled: params.publish_ccds_wt

    input:
    path samplesheet
    path results_tables
    path mapping_stats
    path gene_gtf
    path classified_rm_out
    val scripts_dir
    val pixi_bin

    output:
    path "data/*", emit: data_files
    path "figures/*", emit: figure_files

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi

    mkdir -p protrac_in stats_in data figures
    cp *.results.table protrac_in/
    cp *.mapping_stats.tsv stats_in/

    python3 '${scripts_dir}/summarize_wt_protrac.py' \
        --samplesheet '${samplesheet}' \
        --protrac-dir protrac_in \
        --mapping-stats-dir stats_in \
        --gene-gtf '${gene_gtf}' \
        --repeatmasker-out '${classified_rm_out}' \
        --out-data-dir data \
        --out-fig-dir figures
    """
}

def asBool(val) {
    if (val instanceof Boolean) {
        return val
    }
    return val?.toString()?.trim()?.toLowerCase() in ['true', '1', 'yes', 'y']
}

def resolvePath(String rawPath) {
    def p = rawPath?.trim()
    if (!p) {
        return null
    }
    return file(p.startsWith('/') ? p : "${launchDir}/${p}")
}

def parseSamplesheet(sheetPath) {
    if (!sheetPath.exists()) {
        error("Samplesheet not found: ${sheetPath}")
    }
    def rows = sheetPath.splitCsv(header: true, strip: true, quote: '"')
    if (!rows || rows.isEmpty()) {
        error("Samplesheet is empty: ${sheetPath}")
    }
    def seenSamples = [] as Set
    def records = []
    rows.each { row ->
        def sample = row.sample?.toString()?.trim()
        def fastq = row.fastq?.toString()?.trim()
        if (!sample || !fastq) {
            error("Each samplesheet row requires non-empty 'sample' and 'fastq': ${row}")
        }
        if (seenSamples.contains(sample)) {
            error("Duplicate sample name in samplesheet: ${sample}")
        }
        seenSamples.add(sample)
        def fqFile = file(fastq.startsWith('/') ? fastq : "${launchDir}/${fastq}", checkIfExists: true)
        def poolsRaw = row.containsKey('pools') && row.pools ? row.pools.toString().trim() : ''
        def poolsList = poolsRaw ? poolsRaw.split(';').collect { it.trim() }.findAll { it } : []
        records << tuple(sample, fqFile, poolsList)
    }
    return records
}

workflow {
    def sheetSpec = (params.input ?: params.samplesheet)?.toString()?.trim()
    if (!sheetSpec) {
        error("Please provide --input <samplesheet.csv> (or --samplesheet).")
    }
    def sheetPath = resolvePath(sheetSpec)
    def records = parseSamplesheet(sheetPath)
    def sampleCh = channel.fromList(records).map { s, fq, _pools -> tuple(s, fq) }
    def samplePoolCh = channel.fromList(records).map { s, _fq, pools -> tuple(s, pools) }

    def scriptsDir = "${projectDir}/scripts"
    def vendorDir = "${projectDir}/vendor"
    def pixiBin = params.pixi_bin ? params.pixi_bin.toString() : ''
    def genomeFasta = file(params.genome_fasta, checkIfExists: true)
    def geneGtf = file(params.gene_gtf, checkIfExists: true)

    // Reuse existing Bowtie1 SilkBase genome index when present; otherwise build via Slurm.
    def idxPrefixPath = resolvePath(params.bowtie_index_prefix.toString())
    def idxPrefixStr = idxPrefixPath.toString()
    def idxBasename = idxPrefixPath.name
    def hasPrebuiltIndex = (file("${idxPrefixStr}.1.ebwt").exists() || file("${idxPrefixStr}.1.ebwtl").exists())
    if (hasPrebuiltIndex) {
        def idxFiles = files("${idxPrefixStr}.*.ebwt*")
        if (!idxFiles || idxFiles.isEmpty()) {
            error("Bowtie1 index marker exists at ${idxPrefixStr}, but .ebwt files were not matched.")
        }
        genome_index_ch = channel.value(tuple(idxBasename, idxFiles))
    } else {
        BOWTIE_BUILD_SILKBASE_GENOME(genomeFasta, idxBasename, pixiBin)
        genome_index_ch = BOWTIE_BUILD_SILKBASE_GENOME.out.index
    }

    // Reuse classified RepeatMasker .out when present; otherwise enrich from raw .out + bm_te_class.csv.
    def classifiedRmPath = resolvePath(params.classified_repeatmasker_out.toString())
    if (classifiedRmPath.exists() && classifiedRmPath.size() > 0) {
        classified_rm_ch = channel.value(classifiedRmPath)
    } else {
        def rawRmOut = file(params.repeatmasker_raw_out, checkIfExists: true)
        def teClassCsv = file(params.te_class_csv, checkIfExists: true)
        ENRICH_REPEATMASKER_OUT(rawRmOut, teClassCsv, classifiedRmPath.name, scriptsDir, pixiBin)
        classified_rm_ch = ENRICH_REPEATMASKER_OUT.out.classified_out
    }

    COLLAPSE_FASTQ(sampleCh, scriptsDir, pixiBin)

    def poolInputsCh = COLLAPSE_FASTQ.out.collapsed
        .join(samplePoolCh)
        .flatMap { _sample, collapsed_fa, pools -> pools.collect { poolName -> tuple(poolName, collapsed_fa) } }
        .groupTuple()
        .map { poolName, fastas -> tuple(poolName, fastas.toSorted { a, b -> a.name <=> b.name }) }

    POOL_COLLAPSED_FASTAS(poolInputsCh, scriptsDir, pixiBin)

    def allCollapsedCh = COLLAPSE_FASTQ.out.collapsed.mix(POOL_COLLAPSED_FASTAS.out.collapsed)

    BOWTIE_MAP_AND_REALLOCATE(allCollapsedCh, genome_index_ch, scriptsDir, vendorDir, pixiBin)
    RUN_PROTRAC(BOWTIE_MAP_AND_REALLOCATE.out.weighted_map, genomeFasta, classified_rm_ch, vendorDir, pixiBin)

    if (asBool(params.run_wt_report)) {
        SUMMARIZE_WT_CLUSTERS(
            sheetPath,
            RUN_PROTRAC.out.results_table.collect(),
            BOWTIE_MAP_AND_REALLOCATE.out.mapping_stats.collect(),
            geneGtf,
            classified_rm_ch,
            scriptsDir,
            pixiBin
        )
    }
}
