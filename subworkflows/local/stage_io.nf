// Stage I/O helpers for Airflow staged invocation.
// Each workflow rebuilds the input channel for a stage from published 0N_ files on disk,
// so individual --stage <name> runs find upstream outputs without in-memory channel state.

// ── Samplesheet → [meta, fastq] ───────────────────────────────────────────────

// A relative fastq path is read from the samplesheet's own folder, so a sheet works
// from any launch dir. Older sheets written relative to the launch dir still work:
// that path is tried when the sheet-relative one does not exist.

workflow SAMPLESHEET_TO_CHANNEL {
    main:
    def sheet = file(params.input, checkIfExists: true)

    emit:
    channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (!row.sample) error "Samplesheet row missing 'sample' column: ${row}"
            if (!row.fastq)  error "Samplesheet row missing 'fastq' column: ${row}"
            def meta  = [id: row.sample]
            [meta, samplesheetFastq(row.fastq, sheet)]
        }
}

def samplesheetFastq(String path, sheet) {
    if (path.startsWith('/') || path.contains('://')) {
        def given = file(path)
        if (given.exists()) return given
        error "Samplesheet fastq not found: '${path}'"
    }
    def nearSheet = sheet.parent.resolve(path)
    if (nearSheet.exists()) return nearSheet
    def fromLaunchDir = file(path)
    if (fromLaunchDir.exists()) return fromLaunchDir
    error "Samplesheet fastq not found: '${path}' (looked in ${sheet.parent} and the launch dir)"
}

// ── Filtered reads from outdir → [meta, filtered_fq] ─────────────────────────
// Finds: <outdir>/<SID>/<SID>.filtered.fq.gz

workflow STAGE_IO_FILTERED_FQ {
    emit:
    channel
        .fromPath("${params.outdir}/*/*.filtered.fq.gz", checkIfExists: true)
        .map { fq ->
            def meta = [id: fq.parent.name]
            [meta, fq]
        }
}

// ── Flye assembly from outdir → [meta, assembly_fasta] ────────────────────────
// Finds: <outdir>/<SID>/01_flye/assembly.fasta

workflow STAGE_IO_ASSEMBLY {
    emit:
    channel
        .fromPath("${params.outdir}/*/01_flye/assembly.fasta", checkIfExists: true)
        .map { fa ->
            def meta = [id: fa.parent.parent.name]
            [meta, fa]
        }
}

// ── Medaka consensus (contig-renamed) from outdir → [meta, renamed_fasta] ────
// Finds: <outdir>/<SID>/03_medaka_consensus/consensus.contig_renamed.fa
// Use the contig-renamed file so BLAST/sierrapy hits carry the sample prefix.

workflow STAGE_IO_MEDAKA {
    emit:
    channel
        .fromPath("${params.outdir}/*/03_medaka_consensus/consensus.contig_renamed.fa", checkIfExists: true)
        .map { fa ->
            def meta = [id: fa.parent.parent.name]
            [meta, fa]
        }
}

// ── Medaka consensus (plain) from outdir → [meta, consensus_fasta] ───────────
// Finds: <outdir>/<SID>/03_medaka_consensus/consensus.fasta
// Used by QUAST; the plain fasta keeps the original medaka contig names.

workflow STAGE_IO_CONSENSUS {
    emit:
    channel
        .fromPath("${params.outdir}/*/03_medaka_consensus/consensus.fasta", checkIfExists: true)
        .map { fa ->
            def meta = [id: fa.parent.parent.name]
            [meta, fa]
        }
}
