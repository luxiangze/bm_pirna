nextflow.enable.dsl = 2

process QUANTIFY_SMRNA_CLUSTERS {
    tag "${sample_id}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/smrna_quant" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample_id), path(weighted_map), path(mapping_stats)
    path stranded_gtf
    val scripts_dir
    val pixi_bin

    output:
    path "${sample_id}.smrna_cluster_quant.tsv", emit: quant_tsv

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi
    python3 '${scripts_dir}/quantify_smrna_clusters.py' \
        --sample '${sample_id}' \
        --weighted-map '${weighted_map}' \
        --stranded-gtf '${stranded_gtf}' \
        --mapping-stats '${mapping_stats}' \
        --output-tsv '${sample_id}.smrna_cluster_quant.tsv' \
        --pimin '${params.protrac_pimin}' \
        --pimax '${params.protrac_pimax}'
    """
}

process QUANTIFY_RNA_CLUSTERS {
    tag "${sample_id}"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/rna_quant" }, pattern: "*.rna_cluster_quant.tsv", mode: params.publish_dir_mode, overwrite: true, failOnError: true
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/rna_fc_raw" }, pattern: "*.fc.txt*", mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample_id), val(rna_sample), path(bam_file), path(star_log)
    path unstranded_gtf
    val scripts_dir
    val pixi_bin

    output:
    path "${sample_id}.rna_cluster_quant.tsv", emit: quant_tsv
    path "${sample_id}.rna_unique.fc.txt.summary", emit: uniq_summary
    path "${sample_id}.rna_frac.fc.txt.summary", emit: frac_summary

    script:
    """
    if [[ -n '${pixi_bin}' ]]; then
        export PATH="${pixi_bin}:\${PATH}"
    fi

    featureCounts \
        -p --countReadPairs \
        -s 0 \
        -T '${task.cpus}' \
        -t exon -g gene_id \
        -a '${unstranded_gtf}' \
        -o '${sample_id}.rna_unique.fc.txt' \
        '${bam_file}'

    featureCounts \
        -p --countReadPairs \
        -s 0 \
        -M --fraction \
        -T '${task.cpus}' \
        -t exon -g gene_id \
        -a '${unstranded_gtf}' \
        -o '${sample_id}.rna_frac.fc.txt' \
        '${bam_file}'

    python3 '${scripts_dir}/parse_rna_cluster_quant.py' \
        --sample-id '${sample_id}' \
        --rna-sample '${rna_sample}' \
        --unique-fc '${sample_id}.rna_unique.fc.txt' \
        --frac-fc '${sample_id}.rna_frac.fc.txt' \
        --star-log '${star_log}' \
        --output-tsv '${sample_id}.rna_cluster_quant.tsv'
    """
}

process INTEGRATE_PRECURSOR_MATURE {
    tag "integrate_stage4"
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/integration/data" }, pattern: "data/*", saveAs: { fn -> new File(fn).name }, mode: params.publish_dir_mode, overwrite: true, failOnError: true
    publishDir { "${params.outdir.toString().replaceAll('/+$', '')}/integration/figures" }, pattern: "figures/*", saveAs: { fn -> new File(fn).name }, mode: params.publish_dir_mode, overwrite: true, failOnError: true
    publishDir { "${params.ccds_stage4_data_outdir.toString().replaceAll('/+$', '')}" }, pattern: "data/*", saveAs: { fn -> new File(fn).name }, mode: 'copy', overwrite: true, failOnError: true, enabled: (params.publish_ccds_stage4.toString().trim().toLowerCase() in ['true', '1', 'yes'])
    publishDir { "${params.ccds_stage4_fig_outdir.toString().replaceAll('/+$', '')}" }, pattern: "figures/*", saveAs: { fn -> new File(fn).name }, mode: 'copy', overwrite: true, failOnError: true, enabled: (params.publish_ccds_stage4.toString().trim().toLowerCase() in ['true', '1', 'yes'])

    input:
    path manifest_tsv
    path master_clusters_tsv
    path smrna_quant_files
    path rna_quant_files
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

    mkdir -p smrna_in rna_in data figures
    cp *.smrna_cluster_quant.tsv smrna_in/
    shopt -s nullglob
    rna_files=( *.rna_cluster_quant.tsv )
    shopt -u nullglob
    rna_flag=""
    if [[ \${#rna_files[@]} -gt 0 ]]; then
        cp "\${rna_files[@]}" rna_in/
        rna_flag="--rna-quant-dir rna_in"
    fi

    python3 '${scripts_dir}/integrate_precursor_mature.py' \
        --manifest '${manifest_tsv}' \
        --master-clusters-tsv '${master_clusters_tsv}' \
        --smrna-quant-dir smrna_in \
        \${rna_flag} \
        --out-data-dir data \
        --out-fig-dir figures \
        --precursor-lfc-thresh '${params.precursor_lfc_thresh}' \
        --mature-lfc-thresh '${params.mature_lfc_thresh}'
    """
}

def resolvePath(String rawPath) {
    def p = rawPath?.trim()
    if (!p) {
        return null
    }
    return file(p.startsWith('/') ? p : "${launchDir}/${p}")
}

def findFirstExisting(List<String> dirSpecs, String filename) {
    return dirSpecs.findResult { d ->
        def base = resolvePath(d)
        if (base != null) {
            def cand = file("${base}/${filename}")
            if (cand.exists()) {
                return cand
            }
        }
        return null
    }
}

workflow {
    def manifestPath = resolvePath(params.manifest.toString())
    if (!manifestPath || !manifestPath.exists()) {
        error("Manifest TSV not found: ${params.manifest}")
    }
    def masterTsv = resolvePath(params.master_clusters_tsv.toString())
    def strandedGtf = resolvePath(params.stranded_gtf.toString())
    def unstrandedGtf = resolvePath(params.unstranded_gtf.toString())
    if (!masterTsv.exists() || !strandedGtf.exists() || !unstrandedGtf.exists()) {
        error("Missing Stage 3 master reference files: ${masterTsv}, ${strandedGtf}, ${unstrandedGtf}")
    }

    def mapDirs = params.weighted_map_dirs.toString().split(',').collect { it.trim() }.findAll { it }
    def statsDirs = params.mapping_stats_dirs.toString().split(',').collect { it.trim() }.findAll { it }
    def rnaStarDir = resolvePath(params.rna_star_dir.toString())
    def allowPartial = (params.allow_partial.toString().trim().toLowerCase() in ['true', '1', 'yes'])

    def rows = manifestPath.splitCsv(header: true, sep: '\t', strip: true)
    def smrnaRecords = []
    def rnaRecords = []

    rows.each { row ->
        def sid = row.sample_id?.toString()?.trim()
        def rnaSample = row.rna_sample?.toString()?.trim()

        def wmap = findFirstExisting(mapDirs, "${sid}.weighted.eland3.map.gz")
            ?: findFirstExisting(mapDirs, "${sid}.weighted.eland3.map")
        def mstats = findFirstExisting(statsDirs, "${sid}.mapping_stats.tsv")

        if (wmap != null && mstats != null) {
            smrnaRecords << tuple(sid, wmap, mstats)
        } else if (!allowPartial) {
            error("Missing weighted map or mapping_stats for smRNA sample ${sid}")
        }

        if (rnaStarDir != null) {
            def bamFile = file("${rnaStarDir}/${rnaSample}/Aligned.out.bam")
            def starLog = file("${rnaStarDir}/${rnaSample}/Log.final.out")
            if (bamFile.exists() && starLog.exists()) {
                rnaRecords << tuple(sid, rnaSample, bamFile, starLog)
            } else if (!allowPartial) {
                error("Missing RNA STAR BAM or Log.final.out for ${sid} (${rnaSample})")
            }
        }
    }

    if (smrnaRecords.isEmpty()) {
        error("No smRNA samples matched across weighted_map_dirs=${mapDirs}")
    }
    log.info("Stage 4 quantification inputs: smRNA=${smrnaRecords.size()} samples, RNA=${rnaRecords.size()} samples (allow_partial=${allowPartial})")

    def scriptsDir = "${projectDir}/scripts"
    def pixiBin = params.pixi_bin ? params.pixi_bin.toString() : ''

    QUANTIFY_SMRNA_CLUSTERS(channel.fromList(smrnaRecords), strandedGtf, scriptsDir, pixiBin)

    if (!rnaRecords.isEmpty()) {
        QUANTIFY_RNA_CLUSTERS(channel.fromList(rnaRecords), unstrandedGtf, scriptsDir, pixiBin)
        rna_collected_ch = QUANTIFY_RNA_CLUSTERS.out.quant_tsv.collect()
    } else {
        rna_collected_ch = channel.value([])
    }

    INTEGRATE_PRECURSOR_MATURE(
        manifestPath,
        masterTsv,
        QUANTIFY_SMRNA_CLUSTERS.out.quant_tsv.collect(),
        rna_collected_ch,
        scriptsDir,
        pixiBin
    )
}
