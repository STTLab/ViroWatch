// Stage I/O helpers for Airflow staged invocation.
// Each workflow rebuilds the input channel for a stage from published 0N_ files on disk,
// so individual -entry <stage> runs find upstream outputs without in-memory channel state.

// ── Samplesheet → [meta, fastq] ───────────────────────────────────────────────

workflow SAMPLESHEET_TO_CHANNEL {
    main:
    Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, strip: true)
        .map { row ->
            if (!row.sample) error "Samplesheet row missing 'sample' column: ${row}"
            if (!row.fastq)  error "Samplesheet row missing 'fastq' column: ${row}"
            def meta  = [id: row.sample]
            def fastq = file(row.fastq, checkIfExists: true)
            [meta, fastq]
        }
        .set { ch_reads }

    emit:
    reads = ch_reads
}

// ── Filtered reads from outdir → [meta, filtered_fq] ─────────────────────────
// Finds: <outdir>/<SID>/<SID>.filtered.fq.gz

workflow STAGE_IO_FILTERED_FQ {
    main:
    Channel
        .fromPath("${params.outdir}/*/*.filtered.fq.gz", checkIfExists: true)
        .map { fq ->
            def meta = [id: fq.parent.name]
            [meta, fq]
        }
        .set { ch_reads }

    emit:
    reads = ch_reads
}

// ── Flye assembly from outdir → [meta, assembly_fasta] ────────────────────────
// Finds: <outdir>/<SID>/01_flye/assembly.fasta

workflow STAGE_IO_ASSEMBLY {
    main:
    Channel
        .fromPath("${params.outdir}/*/01_flye/assembly.fasta", checkIfExists: true)
        .map { fa ->
            def meta = [id: fa.parent.parent.name]
            [meta, fa]
        }
        .set { ch_assembly }

    emit:
    assembly = ch_assembly
}

// ── Medaka consensus (contig-renamed) from outdir → [meta, renamed_fasta] ────
// Finds: <outdir>/<SID>/03_medaka_consensus/consensus.contig_renamed.fa
// Use the contig-renamed file so BLAST/sierrapy hits carry the sample prefix.

workflow STAGE_IO_MEDAKA {
    main:
    Channel
        .fromPath("${params.outdir}/*/03_medaka_consensus/consensus.contig_renamed.fa", checkIfExists: true)
        .map { fa ->
            def meta = [id: fa.parent.parent.name]
            [meta, fa]
        }
        .set { ch_consensus }

    emit:
    consensus = ch_consensus
}

// ── Medaka consensus (plain) from outdir → [meta, consensus_fasta] ───────────
// Finds: <outdir>/<SID>/03_medaka_consensus/consensus.fasta
// Used by QUAST; the plain fasta keeps the original medaka contig names.

workflow STAGE_IO_CONSENSUS {
    main:
    Channel
        .fromPath("${params.outdir}/*/03_medaka_consensus/consensus.fasta", checkIfExists: true)
        .map { fa ->
            def meta = [id: fa.parent.parent.name]
            [meta, fa]
        }
        .set { ch_consensus }

    emit:
    consensus = ch_consensus
}
