include { FLYE } from '../../modules/local/flye'

workflow ASSEMBLY {
    take:
    ch_filtered_fq  // channel: [meta, filtered.fq.gz]

    main:
    ch_versions = Channel.empty()

    FLYE(ch_filtered_fq)
    ch_versions = ch_versions.mix(FLYE.out.versions)

    emit:
    assembly = FLYE.out.assembly  // [meta, assembly.fasta]
    info     = FLYE.out.info      // [meta, assembly_info.txt]
    gfa      = FLYE.out.gfa       // [meta, assembly_graph.gfa]
    versions = ch_versions
}
