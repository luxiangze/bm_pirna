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
    path ko_indel_files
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
    indel_files=( *.tsv )
    shopt -u nullglob

    rna_flag=""
    if [[ \${#rna_files[@]} -gt 0 ]]; then
        cp "\${rna_files[@]}" rna_in/
        rna_flag="--rna-quant-dir rna_in"
    fi

    indel_flag=""
    for f in "\${indel_files[@]}"; do
        if [[ "\${f}" == "rnaseq_grna_indel_by_sample.tsv" ]]; then
            indel_flag="--ko-indel-tsv \${f}"
            break
        fi
    done

    python3 '${scripts_dir}/integrate_precursor_mature.py' \
        --manifest '${manifest_tsv}' \
        --master-clusters-tsv '${master_clusters_tsv}' \
        --smrna-quant-dir smrna_in \
        \${rna_flag} \
        \${indel_flag} \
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
    def rnaBamManifest = params.rna_bam_manifest ? resolvePath(params.rna_bam_manifest.toString()) : null
    def precomputedDir = params.precomputed_rna_quant_dir ? resolvePath(params.precomputed_rna_quant_dir.toString()) : null
    def koIndelPath = params.ko_indel_tsv ? resolvePath(params.ko_indel_tsv.toString()) : null
    def allowPartial = (params.allow_partial.toString().trim().toLowerCase() in ['true', '1', 'yes'])

    // Index explicit BAM + STAR log pairs when rna_bam_manifest exists
    def bamManifestMap = [:]
    if (rnaBamManifest != null && rnaBamManifest.exists()) {
        rnaBamManifest.splitCsv(header: true, sep: '\t', strip: true).each { brow ->
            def bsid = brow.sample_id?.toString()?.trim()
            if (bsid) {
                bamManifestMap[bsid] = brow
            }
        }
        log.info("Loaded ${bamManifestMap.size()} pre-mapped BAM entries from ${rnaBamManifest}")
    }

    def rows = manifestPath.splitCsv(header: true, sep: '\t', strip: true)
    def smrnaRecords = []
    def rnaRecords = []
    def precomputedFiles = []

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

        // Check precomputed RNA quant TSV first (e.g., 6 RustFS-aligned samples)
        def preFile = precomputedDir != null ? file("${precomputedDir}/${sid}.rna_cluster_quant.tsv") : null
        if (preFile != null && preFile.exists() && preFile.size() > 0) {
            precomputedFiles << preFile
        } else if (bamManifestMap.containsKey(sid)) {
            def rec = bamManifestMap[sid]
            def bFile = file(rec.bam_path.toString().trim())
            def lFile = file(rec.star_log_path.toString().trim())
            if (bFile.exists() && lFile.exists()) {
                rnaRecords << tuple(sid, rec.rna_sample.toString().trim(), bFile, lFile)
            } else if (!allowPartial) {
                error("Missing BAM or STAR log listed in rna_bam_manifest for ${sid}: ${bFile}, ${lFile}")
            }
        } else if (rnaStarDir != null) {
            def bamFile = file("${rnaStarDir}/${rnaSample}/Aligned.out.bam")
            def starLog = file("${rnaStarDir}/${rnaSample}/Log.final.out")
            if (bamFile.exists() && starLog.exists()) {
                rnaRecords << tuple(sid, rnaSample, bamFile, starLog)
            } else if (!allowPartial) {
                error("Missing RNA STAR BAM/Log.final.out and no precomputed quant for ${sid} (${rnaSample})")
            }
        } else if (!allowPartial) {
            error("No RNA source configured for ${sid}")
        }
    }

    if (smrnaRecords.isEmpty()) {
        error("No smRNA samples matched across weighted_map_dirs=${mapDirs}")
    }
    def totalRnaMatched = rnaRecords.size() + precomputedFiles.size()
    if (!allowPartial && (smrnaRecords.size() != rows.size() || totalRnaMatched != rows.size())) {
        error("Strict cohort check failed: smRNA=${smrnaRecords.size()}/${rows.size()}, RNA=${totalRnaMatched}/${rows.size()}")
    }
    log.info("Stage 4 quantification inputs: smRNA=${smrnaRecords.size()}, RNA_BAMs=${rnaRecords.size()}, RNA_precomputed=${precomputedFiles.size()}, total_RNA=${totalRnaMatched} (allow_partial=${allowPartial})")

    def scriptsDir = "${projectDir}/scripts"
    def pixiBin = params.pixi_bin ? params.pixi_bin.toString() : ''

    QUANTIFY_SMRNA_CLUSTERS(channel.fromList(smrnaRecords), strandedGtf, scriptsDir, pixiBin)

    def rnaQuantCh
    if (!rnaRecords.isEmpty() && !precomputedFiles.isEmpty()) {
        QUANTIFY_RNA_CLUSTERS(channel.fromList(rnaRecords), unstrandedGtf, scriptsDir, pixiBin)
        rnaQuantCh = QUANTIFY_RNA_CLUSTERS.out.quant_tsv.mix(channel.fromList(precomputedFiles)).collect()
    } else if (!rnaRecords.isEmpty()) {
        QUANTIFY_RNA_CLUSTERS(channel.fromList(rnaRecords), unstrandedGtf, scriptsDir, pixiBin)
        rnaQuantCh = QUANTIFY_RNA_CLUSTERS.out.quant_tsv.collect()
    } else if (!precomputedFiles.isEmpty()) {
        rnaQuantCh = channel.fromList(precomputedFiles).collect()
    } else {
        rnaQuantCh = channel.value([])
    }

    def indelCh = (koIndelPath != null && koIndelPath.exists()) ? channel.value(koIndelPath) : channel.value([])

    INTEGRATE_PRECURSOR_MATURE(
        manifestPath,
        masterTsv,
        QUANTIFY_SMRNA_CLUSTERS.out.quant_tsv.collect(),
        rnaQuantCh,
        indelCh,
        scriptsDir,
        pixiBin
    )
}
