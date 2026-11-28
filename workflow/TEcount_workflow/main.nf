nextflow.enable.dsl = 2

process CONVERT_TE_GFF {
    input:
    path 'converter.py'
    path 'te.gff'

    output:
    path 'HiTE.full_length.tetranscripts.gtf'

    script:
    """
    python3 converter.py te.gff HiTE.full_length.tetranscripts.gtf
    """
}

process STAR_ALIGN {
    tag "${sample}"
    cpus params.star_cpus
    maxForks params.star_max_forks
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/STAR/${sample}" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), val(rowIndex), val(read1_spec), val(read1_remote), val(read2_spec), val(read2_remote), path('star_index')

    output:
    tuple val(sample), val(rowIndex), path('Aligned.out.bam'), emit: bam
    path 'Log*.out', emit: logs

    script:
    def r1RemoteFlag = read1_remote ? '1' : '0'
    def r2RemoteFlag = read2_remote ? '1' : '0'
    """
    mkdir -p _raw_fastq
    # Always delete downloaded remote FASTQs on exit, failure, or cancellation.
    trap 'rm -rf _raw_fastq' EXIT

    RC_BIN=""
    if [[ '${r1RemoteFlag}' == '1' || '${r2RemoteFlag}' == '1' ]]; then
        if command -v '${params.rc_bin}' >/dev/null 2>&1; then
            RC_BIN="\$(command -v '${params.rc_bin}')"
        elif [[ -x "\${HOME}/.local/bin/rc" ]]; then
            RC_BIN="\${HOME}/.local/bin/rc"
        else
            echo "ERROR: rc binary '${params.rc_bin}' not found in PATH or \${HOME}/.local/bin/rc" >&2
            exit 1
        fi
    fi

    fetch_rc() {
        local src="\$1"
        local dest="\$2"
        local max_attempts=${params.download_retries}
        local attempt=1
        while [[ \$attempt -le \$max_attempts ]]; do
            rm -f "\$dest"
            if "\$RC_BIN" --no-progress -q get "\$src" "\$dest" && [[ -s "\$dest" ]]; then
                return 0
            fi
            rm -f "\$dest"
            if [[ \$attempt -lt \$max_attempts ]]; then
                echo "WARN: rc download failed (attempt \${attempt}/\${max_attempts}) for \${src}; retrying..." >&2
                sleep \$((attempt * 5))
            fi
            attempt=\$((attempt + 1))
        done
        echo "ERROR: failed to download \${src} after \${max_attempts} attempts" >&2
        return 1
    }

    if [[ '${r1RemoteFlag}' == '1' ]]; then
        fetch_rc '${read1_spec}' _raw_fastq/R1.fastq.gz
        R1_PATH="_raw_fastq/R1.fastq.gz"
    else
        R1_PATH='${read1_spec}'
    fi

    if [[ '${r2RemoteFlag}' == '1' ]]; then
        fetch_rc '${read2_spec}' _raw_fastq/R2.fastq.gz
        R2_PATH="_raw_fastq/R2.fastq.gz"
    else
        R2_PATH='${read2_spec}'
    fi

    STAR --runThreadN ${task.cpus} --genomeDir star_index \\
        --readFilesIn "\$R1_PATH" "\$R2_PATH" --readFilesCommand zcat \\
        --outFilterMultimapNmax 100 --winAnchorMultimapNmax 100 \\
        --outSAMtype BAM Unsorted

    rm -rf _raw_fastq
    """
}

process TE_COUNT {
    tag "${sample}"
    maxForks params.tecount_max_forks
    container { image ?: null }
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/TEcount" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(sample), val(rowIndex), path('sample.bam')
    path 'genes.gtf'
    path 'transposons.gtf'
    val image

    output:
    tuple val(sample), val(rowIndex), path("${sample}.cntTable"), emit: table
    path "${sample}.log", emit: log

    script:
    """
    TEcount --format BAM --mode multi -b sample.bam \\
        --GTF genes.gtf --TE transposons.gtf \\
        --outdir . --project '${sample}' 2>&1 | tee '${sample}.log'
    """
}

process MERGE_COUNTS {
    publishDir { "${params.outdir.toString().replaceAll('/+$', '') ?: '/'}/TEcount" }, mode: params.publish_dir_mode, overwrite: true, failOnError: true

    input:
    tuple val(samples), path(tables)

    output:
    path 'merged_TEcount.tsv'

    script:
    def names = samples.join(',')
    def columns = (2..(samples.size() + 1)).join(',')
    def quotedTables = tables.collect { "'${it}'" }.join(' ')
    def rename = "csvtk rename -t -f '${columns}' -n '${names}'"
    def command = samples.size() == 1
        ? "${rename} ${quotedTables}"
        : "csvtk join -t -f 1 --na 0 ${quotedTables} | ${rename}"
    """
    ${command} > merged_TEcount.tsv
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
        // Skip Files.isReadable() on remote paths: S3-compatible stores (e.g. RustFS)
        // can throw NullPointerException on ACL checks when Grantee.id() is null,
        // and S3Path does not support toRealPath().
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

    def allowedPublishModes = ['link', 'copy', 'symlink', 'rellink', 'move'] as Set
    def publishMode = params.publish_dir_mode ? params.publish_dir_mode.toString().trim() : ''
    if (!(publishMode in allowedPublishModes)) {
        error "Invalid --publish_dir_mode '${params.publish_dir_mode}'. Allowed values: ${allowedPublishModes.sort().join(', ')}."
    }
    if ((params.star_max_forks as int) < 1) {
        error "Invalid --star_max_forks '${params.star_max_forks}': must be >= 1."
    }
    if ((params.tecount_max_forks as int) < 1) {
        error "Invalid --tecount_max_forks '${params.tecount_max_forks}': must be >= 1."
    }
    if ((params.download_retries as int) < 1) {
        error "Invalid --download_retries '${params.download_retries}': must be >= 1."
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

    if (!params.samplesheet) {
        error 'Specify --samplesheet (see samplesheet.example.csv).'
    }

    def sheetPath = resolvePath.call(launchDir, params.samplesheet)
    def sheet = checkedPath.call(launchDir, params.samplesheet, 'Samplesheet')
    def sheetBase = sheetPath.parent
    def geneGtf = checkedPath.call(launchDir, params.gene_gtf, 'Gene GTF')
    def image = workflow.containerEngine == 'apptainer'
        ? checkedPath.call(launchDir, params.tecount_image, 'TEcount container image', false, '', false).toString()
        : ''

    if (params.te_gff) {
        def gff = checkedPath.call(launchDir, params.te_gff, 'TE GFF')
        def converter = checkedPath.call(projectDir, '../../scripts/transposon_analysis/hite_to_tetranscripts_gtf.py', 'HiTE converter', false, '', false)
        // With only value inputs, conversion returns a reusable value channel.
        teGtf = CONVERT_TE_GFF(converter, gff)
    } else {
        teGtf = channel.value(checkedPath.call(launchDir, params.te_gtf, 'TE GTF'))
    }

    // Parse and validate rows eagerly so `-preview` checks samplesheet paths before execution.
    def rows = sheet.splitCsv(header: true, strip: true, quote: '"')
    if (!rows) {
        error 'Samplesheet has no samples.'
    }
    def seen = [] as Set
    def starIndex
    def parsedSamples = rows.withIndex().collect { row, rowIndex ->
        def sample = row.sample
        if (!(sample ==~ /[A-Za-z0-9][A-Za-z0-9_.-]*/) || !seen.add(sample)) {
            error "Invalid or duplicate sample name: ${sample}"
        }
        if (row.bam && !row.fastq_1 && !row.fastq_2) {
            return [sample, rowIndex, checkedPath.call(sheetBase, row.bam, "${sample} BAM")]
        }
        if (!row.bam && row.fastq_1 && row.fastq_2) {
            starIndex = starIndex ?: checkedPath.call(launchDir, params.star_index, 'STAR index', true,
                '. Use --star_index to specify a valid index directory.')
            def read1 = resolveFastqSpec.call(sheetBase, row.fastq_1, "${sample} FASTQ 1")
            def read2 = resolveFastqSpec.call(sheetBase, row.fastq_2, "${sample} FASTQ 2")
            if (read1.spec == read2.spec) {
                error "${sample}: fastq_1 and fastq_2 must reference different files."
            }
            return [
                sample,
                rowIndex,
                read1.spec,
                read1.isRemote,
                read2.spec,
                read2.isRemote,
                starIndex
            ]
        }
        error "${sample}: specify either bam or both fastq_1 and fastq_2."
    }

    samples = channel.fromList(parsedSamples)
        .branch { row ->
            bam: row.size() == 3
            fastq: row.size() == 7
        }

    aligned = STAR_ALIGN(samples.fastq)
    counted = TE_COUNT(samples.bam.mix(aligned.bam), geneGtf, teGtf, image)

    if (params.merge) {
        ordered = counted.table.toList().map { entries ->
            entries.sort { it[1] }
            tuple(entries.collect { it[0] }, entries.collect { it[2] })
        }
        MERGE_COUNTS(ordered)
    }
}
