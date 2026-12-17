include { QUAST                       } from '../../modules/local/quast'
include { CUSTOM_DUMPSOFTWAREVERSIONS } from '../../modules/local/custom_dumpsoftwareversions'
include { MULTIQC                     } from '../../modules/local/multiqc'

// Runs QUAST on the medaka consensus, merges software versions, and
// aggregates all QC reports into a single MultiQC HTML report.
//
// ch_consensus:    [meta, consensus.fasta]
// ch_qc_files:     flat channel of files/dirs to include in MultiQC
//                  (nanostat dir, qualimap files, flye info, or the outdir in staged mode)
// ch_all_versions: flat channel of versions.yml files from upstream processes

workflow AGGREGATE_QC {
    take:
    ch_consensus    // channel: [meta, consensus.fasta]
    ch_qc_files     // channel: path (files or directories for MultiQC)
    ch_all_versions // channel: path (versions.yml files)

    main:
    ch_versions = channel.empty()

    QUAST(ch_consensus)
    ch_versions = ch_versions.mix(QUAST.out.versions.first())

    // Merge all upstream versions with the QUAST version
    CUSTOM_DUMPSOFTWAREVERSIONS(
        ch_all_versions.mix(QUAST.out.versions.first()).collect()
    )
    ch_versions = ch_versions.mix(CUSTOM_DUMPSOFTWAREVERSIONS.out.versions)

    // Combine pre-existing QC files + QUAST per-sample dirs + versions summary
    ch_multiqc = ch_qc_files
        .mix(QUAST.out.quast_dir.map { _meta, d -> d })
        .mix(CUSTOM_DUMPSOFTWAREVERSIONS.out.mqc_yml)
        .collect()

    MULTIQC(ch_multiqc)
    ch_versions = ch_versions.mix(MULTIQC.out.versions)

    emit:
    quast_report = QUAST.out.report_tsv    // [meta, report.tsv]
    multiqc_html = MULTIQC.out.report      // multiqc_report.html
    versions     = ch_versions
}
