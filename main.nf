#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

// ── Imports ───────────────────────────────────────────────────────────────────

include { READ_QC          } from './subworkflows/local/read_qc'
include { MAP_QC           } from './subworkflows/local/map_qc'
include { ASSEMBLY         } from './subworkflows/local/assembly'
include { POLISH_CONSENSUS } from './subworkflows/local/polish_consensus'
include { META_FALLBACK    } from './subworkflows/local/meta_fallback'
include { JOIN_FRAGMENTS   } from './subworkflows/local/join_fragments'
include { VARIANT          } from './subworkflows/local/variant'
include { SEQUENCE_ANALYSES } from './subworkflows/local/sequence_analyses'
include { AGGREGATE_QC     } from './subworkflows/local/aggregate_qc'
include { VIROWATCH_REPORT } from './modules/local/virowatch_report'
include {
    SAMPLESHEET_TO_CHANNEL
    STAGE_IO_FILTERED_FQ
    STAGE_IO_ASSEMBLY
    STAGE_IO_FLYE_INFO
    STAGE_IO_FRAGMENT_INPUTS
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
    return channel.of([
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
    channel.fromList(refs)
        .map { ref ->
            [
                [id: ref.id, snpeff_db: ref.snpeff_db],
                file(ref.fasta, checkIfExists: false)
            ]
        }
}

// Self-describe the run for the NosoGraph manifest emitter (bin/emit_manifest.py).
// Writing run_id/producer/organism/references to the outdir makes the emitter
// orchestrator-agnostic: it only needs --outdir, regardless of who launched the run.
// run_id defaults to the Nextflow session id (the common engine in CLI and Airflow);
// any orchestrator can still override it via emit_manifest.py --run-id.
def writeManifestInputs() {
    def inputs = [
        run_id           : workflow.sessionId,
        producer_name    : workflow.manifest.name?.tokenize('/')?.last() ?: workflow.manifest.name,
        producer_version : workflow.manifest.version,
        software_versions: 'pipeline_info/software_versions.yml',
        organism         : params.organism ?: [:],
        // Run settings the report shows (bin/virowatch_report.py); recorded here so they
        // are not reconstructed from the launch command in .nextflow.log
        settings         : [
            medaka_model      : params.medaka_model,
            flye_mode         : params.flye_mode ?: 'meta',
            flye_meta_fallback: boolParam('flye_meta_fallback'),
            fragment_scheme   : params.fragment_scheme ?: null,
            fragment_subsample: params.fragment_subsample,
            fragment_seed     : params.fragment_seed,
            chopper           : params.chopper,
            kraken2_db        : params.kraken2_db ?: null,
            kraken2_confidence: params.kraken2_confidence,
            mapping_reference : params.mapping_reference ?: null,
            skip_sierrapy     : boolParam('skip_sierrapy'),
            use_local_python  : boolParam('use_local_python')
        ],
        references       : (params.references ?: []).collect { r ->
            def m = [id: r.id, accession: r.accession]
            if (r.name) m.name = r.name
            m
        }
    ]
    def f = file("${params.outdir}/pipeline_info/manifest_inputs.json")
    f.parent.mkdirs()
    f.text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(inputs)) + '\n'
}

// A boolean param. On the command line every value arrives as a string (`--report false`
// gives 'false', which Groovy treats as true), so read true/false text explicitly.
def boolParam(String name) {
    def v = params[name]
    if (v instanceof Boolean) return v
    def s = v?.toString()?.trim()?.toLowerCase()
    if (s == 'true')  return true
    if (s == 'false') return false
    error "--${name} must be true or false, not '${v}'"
}

// The MetaFlye fallback runs with --flye_mode isolate and --flye_meta_fallback (default true)
def metaFallback() {
    return params.flye_mode == 'isolate' && boolParam('flye_meta_fallback')
}

// The fragment scheme file; a placeholder when it is not set (only fragments read it)
def schemeFile() {
    return params.fragment_scheme ? file(params.fragment_scheme, checkIfExists: true)
                                  : file("${projectDir}/assets/schemes/hiv1_2frag.json")
}

// HXB2 FASTA for the run report's genome map: --report_hxb2, else the HXB2 entry of
// params.references, else the bundled assets/refs/HXB2.fa.
def reportHxb2() {
    if (params.report_hxb2) return params.report_hxb2
    def ref = (params.references ?: []).find { r -> r.id == 'HXB2' && r.fasta }
    return ref ? ref.fasta : "${projectDir}/assets/refs/HXB2.fa"
}

// ── Entry workflow ────────────────────────────────────────────────────────────
// Use --stage <name> to run a single stage (used by the Airflow DAG).
// Default (params.stage = 'all') chains every stage in one run.
//
// Airflow invocations:
//   nextflow run . --stage read_qc         --outdir <outdir> -resume
//   nextflow run . --stage map_qc          --outdir <outdir> -resume
//   nextflow run . --stage assembly        --outdir <outdir> -resume
//   nextflow run . --stage polish_consensus --outdir <outdir> -resume
//   ... variant, sequence_analyses, aggregate_qc, then (after emit_manifest.py):
//   nextflow run . --stage report          --outdir <outdir>
//
// End-to-end / CI:
//   nextflow run . -profile test,docker    (no --stage)

workflow {

    def stage = params.stage ?: 'all'
    def stages = ['all', 'read_qc', 'map_qc', 'assembly', 'polish_consensus', 'fragment_join',
                  'variant', 'sequence_analyses', 'aggregate_qc', 'report']
    if (!(stage in stages))
        error "Unknown --stage '${stage}'. Valid stages: ${stages.join(', ')}"

    // Self-describe the run up front (values are fixed for the run) for the emitter.
    // Not for `--stage report`: it only reads a finished outdir (possibly from an older
    // run), and must not replace that run's recorded run_id, producer or settings.
    if (stage != 'report') writeManifestInputs()

    // Direct-CLI path: a full `nextflow run` emits the NosoGraph manifest itself once
    // publishing is complete. Airflow runs individual `--stage` tasks (never 'all') and
    // emits via its own post-aggregate_qc task instead, so the two paths never overlap.
    // The implicit `workflow`/`log`/`projectDir`/`params` do not resolve inside the
    // onComplete closure, so capture what we need as locals here first.
    def wfMeta    = workflow
    def logger    = log
    def projDir   = projectDir
    def outDir    = params.outdir
    def losAlamos = params.blast?.los_alamos_db
    def taxdbDir  = params.blast?.taxdb
    def doReport  = boolParam('report')
    def repHxb2   = reportHxb2()
    def repBlastn = params.report_blastn
    def repBandage = params.report_bandage
    workflow.onComplete {
        if (stage == 'all' && wfMeta.success) {
            def cmd = ['python3', "${projDir}/bin/emit_manifest.py",
                       '--outdir', "${outDir}",
                       '--cache', "${outDir}/pipeline_info/taxid_cache.json"]
            if (losAlamos) cmd += ['--taxid-db', "${losAlamos}"]
            if (taxdbDir)  cmd += ['--taxdb', "${taxdbDir}"]
            def proc = cmd.execute()
            proc.waitForProcessOutput(System.out, System.err)
            if (proc.exitValue() != 0)
                logger.warn "[ViroWatch] manifest emission failed (exit ${proc.exitValue()})"
            // Run report after the manifest (it reads manifest.json). Stdlib-only Python;
            // blastn from --report_blastn or PATH (without it the HXB2 map is left out).
            if (doReport) {
                def rcmd = ['python3', "${projDir}/bin/virowatch_report.py", '--outdir', "${outDir}",
                            '--hxb2', "${repHxb2}"]
                if (repBlastn)  rcmd += ['--blastn', "${repBlastn}"]
                if (repBandage) rcmd += ['--bandage', "${repBandage}"]
                def rp = rcmd.execute()
                rp.waitForProcessOutput(System.out, System.err)
                if (rp.exitValue() != 0)
                    logger.warn "[ViroWatch] run report failed (exit ${rp.exitValue()})"
            }
        }
    }

    if (stage == 'read_qc') {
        // Stage 1: deduplicate → quality filter → NanoStat QC
        SAMPLESHEET_TO_CHANNEL()
        READ_QC(SAMPLESHEET_TO_CHANNEL.out)

    } else if (stage == 'map_qc') {
        // Stage 2: map to reference → sorted BAM → qualimap
        STAGE_IO_FILTERED_FQ()
        MAP_QC(STAGE_IO_FILTERED_FQ.out, mappingRefChannel())

    } else if (stage == 'assembly') {
        // Stage 3: de novo assembly (Flye)
        STAGE_IO_FILTERED_FQ()
        ASSEMBLY(STAGE_IO_FILTERED_FQ.out)

    } else if (stage == 'polish_consensus') {
        // Stage 4: Racon ×3 → Medaka consensus, then the MetaFlye fallback (--flye_mode isolate)
        STAGE_IO_FILTERED_FQ()
        STAGE_IO_ASSEMBLY()
        STAGE_IO_FLYE_INFO()
        POLISH_CONSENSUS(
            STAGE_IO_ASSEMBLY.out,
            STAGE_IO_FILTERED_FQ.out
        )
        META_FALLBACK(
            STAGE_IO_FILTERED_FQ.out, STAGE_IO_FLYE_INFO.out,
            POLISH_CONSENSUS.out.consensus, POLISH_CONSENSUS.out.consensus_renamed,
            schemeFile(), file(reportHxb2(), checkIfExists: true), metaFallback()
        )

    } else if (stage == 'fragment_join') {
        // Stage 4b: two-fragment samples: pick or read-seed each fragment's consensus, score the
        // overlap, join; SierraPy/BLAST on the genome (or SierraPy on the drm fragment)
        STAGE_IO_FILTERED_FQ()
        STAGE_IO_FRAGMENT_INPUTS()
        JOIN_FRAGMENTS(
            STAGE_IO_FILTERED_FQ.out.filter { meta, _fq -> meta.fragment },
            STAGE_IO_FRAGMENT_INPUTS.out.iso_renamed, STAGE_IO_FRAGMENT_INPUTS.out.iso_info,
            STAGE_IO_FRAGMENT_INPUTS.out.meta_renamed, STAGE_IO_FRAGMENT_INPUTS.out.meta_info,
            schemeFile(), file(reportHxb2(), checkIfExists: true), boolParam('skip_sierrapy')
        )

    } else if (stage == 'variant') {
        // Stage 5: per-reference variant calling + SnpEff annotation
        STAGE_IO_FILTERED_FQ()
        VARIANT(STAGE_IO_FILTERED_FQ.out, refsChannel())

    } else if (stage == 'sequence_analyses') {
        // Stage 6: Stanford HIVDR (sierrapy) + BLAST (core_nt + los_alamos)
        STAGE_IO_MEDAKA()
        SEQUENCE_ANALYSES(STAGE_IO_MEDAKA.out, STAGE_IO_MEDAKA.out, boolParam('skip_sierrapy'))

    } else if (stage == 'aggregate_qc') {
        // Stage 7: QUAST + software-version manifest + MultiQC
        // Reads consensus from published 03_medaka_consensus/; scans the full
        // outdir so all prior stage outputs are included in the MultiQC report.
        STAGE_IO_CONSENSUS()
        AGGREGATE_QC(
            STAGE_IO_CONSENSUS.out,
            channel.of(file(params.outdir)),
            channel.empty()
        )

    } else if (stage == 'report') {
        // Stage 8: run report from the published outdir (after aggregate_qc + emit_manifest)
        VIROWATCH_REPORT(
            channel.of(file(params.outdir, checkIfExists: true)),
            channel.of(file(reportHxb2(), checkIfExists: true))
        )

    } else {
        // Full end-to-end pipeline (stage == 'all')
        SAMPLESHEET_TO_CHANNEL()
        READ_QC(SAMPLESHEET_TO_CHANNEL.out)

        // Stages 2 & 3 run in parallel — both consume filtered_fq
        MAP_QC(READ_QC.out.filtered_fq, mappingRefChannel())
        ASSEMBLY(READ_QC.out.filtered_fq)

        POLISH_CONSENSUS(ASSEMBLY.out.assembly, READ_QC.out.filtered_fq)
        // With --flye_mode isolate: flye --meta for ids without a usable contig
        META_FALLBACK(
            READ_QC.out.filtered_fq, ASSEMBLY.out.info,
            POLISH_CONSENSUS.out.consensus, POLISH_CONSENSUS.out.consensus_renamed,
            schemeFile(), file(reportHxb2(), checkIfExists: true), metaFallback()
        )

        // Two-fragment samples: per-fragment consensus, overlap score, join, genome analyses
        JOIN_FRAGMENTS(
            READ_QC.out.filtered_fq.filter { meta, _fq -> meta.fragment },
            POLISH_CONSENSUS.out.consensus_renamed, ASSEMBLY.out.info,
            META_FALLBACK.out.meta_renamed, META_FALLBACK.out.meta_info,
            schemeFile(), file(reportHxb2(), checkIfExists: true), boolParam('skip_sierrapy')
        )

        // Stages 5 & 6 run in parallel — both consume medaka consensus
        VARIANT(READ_QC.out.filtered_fq, refsChannel())
        // Use the contig-renamed fasta so BLAST/sierrapy hits carry the sample prefix
        SEQUENCE_ANALYSES(META_FALLBACK.out.consensus_renamed, META_FALLBACK.out.consensus_renamed,
                          boolParam('skip_sierrapy'))

        // Stage 7: QUAST on consensus + MultiQC over all QC outputs
        def ch_all_versions = READ_QC.out.versions
            .mix(MAP_QC.out.versions)
            .mix(ASSEMBLY.out.versions)
            .mix(POLISH_CONSENSUS.out.versions)
            .mix(META_FALLBACK.out.versions)
            .mix(JOIN_FRAGMENTS.out.versions)
            .mix(VARIANT.out.versions)
            .mix(SEQUENCE_ANALYSES.out.versions)

        def ch_qc_files = READ_QC.out.nanostat.map  { _meta, d -> d }
            .mix(READ_QC.out.kraken2.map             { _meta, f -> f })
            .mix(MAP_QC.out.qualimap.map             { _meta, f -> f })
            .mix(ASSEMBLY.out.info.map               { _meta, f -> f })

        AGGREGATE_QC(META_FALLBACK.out.consensus, ch_qc_files, ch_all_versions)
    }
}
