#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// ── Imports ───────────────────────────────────────────────────────────────────

include { READ_QC          } from './subworkflows/local/read_qc'
include { MAP_QC           } from './subworkflows/local/map_qc'
include { ASSEMBLY         } from './subworkflows/local/assembly'
include { POLISH_CONSENSUS } from './subworkflows/local/polish_consensus'
include { VARIANT          } from './subworkflows/local/variant'
include { SEQUENCE_ANALYSES } from './subworkflows/local/sequence_analyses'
include { AGGREGATE_QC     } from './subworkflows/local/aggregate_qc'
include {
    SAMPLESHEET_TO_CHANNEL
    STAGE_IO_FILTERED_FQ
    STAGE_IO_ASSEMBLY
    STAGE_IO_MEDAKA
    STAGE_IO_CONSENSUS
} from './subworkflows/local/stage_io'

// ── Helpers ───────────────────────────────────────────────────────────────────

def mappingRefChannel() {
    if (!params.mapping_reference)
        error "params.mapping_reference is required for the map_qc stage. " +
              "Pass --mapping_reference <path> or set it in nextflow.config."
    if (!params.mapping_reference_gff)
        error "params.mapping_reference_gff is required for the map_qc stage. " +
              "Pass --mapping_reference_gff <path> or set it in nextflow.config."
    return Channel.of([
        file(params.mapping_reference,     checkIfExists: true),
        file(params.mapping_reference_gff, checkIfExists: true)
    ])
}

// Build the per-reference channel from params.references for the variant fan-out.
// Each element: [[id, snpeff_db], ref_fasta]
def refsChannel() {
    def refs = params.references.findAll { ref -> ref.fasta != null }
    if (refs.isEmpty()) {
        log.warn "[ViroWatch] variant stage: no reference fasta paths are configured — " +
                 "VARIANT will produce no output. " +
                 "Set params.references[*].fasta in conf/references.config (or a site profile)."
    }
    Channel.fromList(refs)
        .map { ref ->
            [
                [id: ref.id, snpeff_db: ref.snpeff_db],
                file(ref.fasta, checkIfExists: false)
            ]
        }
}

// Persist the Nextflow session id so the post-run manifest emitter (bin/emit_manifest.py
// via --run-id-file) can use it as producer.run_id. In the staged Airflow model each stage
// is its own session; the last stage (aggregate_qc) writes last, so emit_manifest reads it.
// (Top-level `workflow.onComplete {}` is rejected by the Nextflow 26 strict parser, so this
// is a helper called from the entry workflow instead.)
def writeSessionId() {
    def session_file = file("${params.outdir}/pipeline_info/nextflow_session.txt")
    session_file.parent.mkdirs()
    session_file.text = "${workflow.sessionId}\n"
}

// ── Entry workflow ────────────────────────────────────────────────────────────
// Use --stage <name> to run a single stage (for Airflow --resume mode).
// Default (params.stage = 'all') chains all four stages in one run.
//
// Airflow invocations:
//   nextflow run . --stage read_qc         --outdir <outdir> -resume
//   nextflow run . --stage map_qc          --outdir <outdir> -resume
//   nextflow run . --stage assembly        --outdir <outdir> -resume
//   nextflow run . --stage polish_consensus --outdir <outdir> -resume
//
// End-to-end / CI:
//   nextflow run . -profile test,docker    (no --stage)

workflow {

    def stage = params.stage ?: 'all'

    // Record the session id up front (fixed for the run) for the manifest emitter.
    writeSessionId()

    if (stage == 'read_qc') {
        // Stage 1: deduplicate → quality filter → NanoStat QC
        SAMPLESHEET_TO_CHANNEL()
        READ_QC(SAMPLESHEET_TO_CHANNEL.out.reads)

    } else if (stage == 'map_qc') {
        // Stage 2: map to reference → sorted BAM → qualimap
        STAGE_IO_FILTERED_FQ()
        MAP_QC(STAGE_IO_FILTERED_FQ.out.reads, mappingRefChannel())

    } else if (stage == 'assembly') {
        // Stage 3: de novo assembly (Flye)
        STAGE_IO_FILTERED_FQ()
        ASSEMBLY(STAGE_IO_FILTERED_FQ.out.reads)

    } else if (stage == 'polish_consensus') {
        // Stage 4: Racon ×3 → Medaka consensus
        STAGE_IO_FILTERED_FQ()
        STAGE_IO_ASSEMBLY()
        POLISH_CONSENSUS(
            STAGE_IO_ASSEMBLY.out.assembly,
            STAGE_IO_FILTERED_FQ.out.reads
        )

    } else if (stage == 'variant') {
        // Stage 5: per-reference variant calling + SnpEff annotation
        STAGE_IO_FILTERED_FQ()
        VARIANT(STAGE_IO_FILTERED_FQ.out.reads, refsChannel())

    } else if (stage == 'sequence_analyses') {
        // Stage 6: Stanford HIVDR (sierrapy) + BLAST (core_nt + los_alamos)
        STAGE_IO_MEDAKA()
        SEQUENCE_ANALYSES(STAGE_IO_MEDAKA.out.consensus)

    } else if (stage == 'aggregate_qc') {
        // Stage 7: QUAST + software-version manifest + MultiQC
        // Reads consensus from published 03_medaka_consensus/; scans the full
        // outdir so all prior stage outputs are included in the MultiQC report.
        STAGE_IO_CONSENSUS()
        AGGREGATE_QC(
            STAGE_IO_CONSENSUS.out.consensus,
            Channel.of(file(params.outdir)),
            Channel.empty()
        )

    } else {
        // Full end-to-end pipeline (stage == 'all' or unrecognised)
        if (stage != 'all') {
            log.warn "Unknown --stage value '${stage}'; running full pipeline."
        }

        SAMPLESHEET_TO_CHANNEL()
        READ_QC(SAMPLESHEET_TO_CHANNEL.out.reads)

        // Stages 2 & 3 run in parallel — both consume filtered_fq
        MAP_QC(READ_QC.out.filtered_fq, mappingRefChannel())
        ASSEMBLY(READ_QC.out.filtered_fq)

        POLISH_CONSENSUS(ASSEMBLY.out.assembly, READ_QC.out.filtered_fq)

        // Stages 5 & 6 run in parallel — both consume medaka consensus
        VARIANT(READ_QC.out.filtered_fq, refsChannel())
        // Use the contig-renamed fasta so BLAST/sierrapy hits carry the sample prefix
        SEQUENCE_ANALYSES(POLISH_CONSENSUS.out.consensus_renamed)

        // Stage 7: QUAST on consensus + MultiQC over all QC outputs
        def ch_all_versions = READ_QC.out.versions
            .mix(MAP_QC.out.versions)
            .mix(ASSEMBLY.out.versions)
            .mix(POLISH_CONSENSUS.out.versions)
            .mix(VARIANT.out.versions)
            .mix(SEQUENCE_ANALYSES.out.versions)

        def ch_qc_files = READ_QC.out.nanostat.map  { meta, d -> d }
            .mix(MAP_QC.out.qualimap.map             { meta, f -> f })
            .mix(ASSEMBLY.out.info.map               { meta, f -> f })

        AGGREGATE_QC(POLISH_CONSENSUS.out.consensus, ch_qc_files, ch_all_versions)
    }
}
