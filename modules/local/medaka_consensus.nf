// Medaka consensus polishing on the racon-polished assembly.
// Copies consensus.fasta to the work root and renames contigs to <SID>_contig_N.

process MEDAKA_CONSENSUS {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/../../envs/medaka.yaml"
    container "quay.io/biocontainers/medaka:2.1.1--py312ha65e1bd_1"

    input:
    tuple val(meta), path(racon_fa), path(reads)

    output:
    tuple val(meta), path("consensus.fasta"),             emit: consensus
    tuple val(meta), path("consensus.contig_renamed.fa"), emit: consensus_renamed
    path "versions.yml",                                  emit: versions

    script:
    def args   = task.ext.args   ?: ''  // default args set in conf/modules.config
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    medaka_consensus \\
        -i ${reads} \\
        -d ${racon_fa} \\
        -o medaka_out \\
        -t ${task.cpus} \\
        ${args}

    cp medaka_out/consensus.fasta .

    # Rename contigs: >contig_N  →  ><sample_id>_contig_N
    sed 's/>contig_\\([0-9]*\\)/>'"${prefix}"'_contig_\\1/' \\
        consensus.fasta > consensus.contig_renamed.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        medaka: \$(medaka --version 2>&1 | sed 's/medaka //')
    END_VERSIONS
    """

    stub:
    """
    touch consensus.fasta consensus.contig_renamed.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        medaka: 2.1.1
    END_VERSIONS
    """
}
