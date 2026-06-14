include { SIERRAPY } from '../../modules/local/sierrapy'
include { BLASTN   } from '../../modules/local/blastn'

// Runs SIERRAPY and BLASTN independently against the medaka consensus.
// ch_consensus: [meta, path(consensus.fasta)]  meta = {id: <sample>}

workflow RESISTANCE_BLAST {
    take:
    ch_consensus  // channel: [meta, consensus.fasta]

    main:
    ch_versions = Channel.empty()

    SIERRAPY(ch_consensus)
    ch_versions = ch_versions.mix(SIERRAPY.out.versions.first())

    BLASTN(ch_consensus)
    ch_versions = ch_versions.mix(BLASTN.out.versions.first())

    emit:
    sierrapy       = SIERRAPY.out.results           // [meta, sierrapy_result.0.json]
    core_nt_tsv    = BLASTN.out.core_nt_tsv         // [meta, *.core_nt.blast.tsv]
    core_nt_json   = BLASTN.out.core_nt_json        // [meta, *.core_nt.blast.json]
    los_alamos_tsv = BLASTN.out.los_alamos_tsv      // [meta, *.los_alamos.blast.tsv]
    los_alamos_json = BLASTN.out.los_alamos_json    // [meta, *.los_alamos.blast.json]
    versions       = ch_versions
}
