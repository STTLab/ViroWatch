process FLYE {
    tag "$meta.id"
    label 'process_high'

    // Samples with too few reads to assemble are skipped (matching legacy behaviour)
    errorStrategy 'ignore'

    conda "${projectDir}/envs/assemblers.yaml"
    container "quay.io/biocontainers/flye:2.9.6--py312h5e9d817_0"

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("assembly.fasta"),      emit: assembly
    tuple val(meta), path("assembly_info.txt"),   emit: info
    tuple val(meta), path("assembly_graph.gfa"),  emit: gfa
    path "versions.yml",                           emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args   ?: ''  // default args set in conf/modules.config
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    flye \\
        --nano-hq \\
        ${reads} \\
        ${args} \\
        -o flye_out \\
        -t ${task.cpus}

    cp flye_out/assembly.fasta    assembly.fasta
    cp flye_out/assembly_info.txt assembly_info.txt
    cp flye_out/assembly_graph.gfa assembly_graph.gfa
    cp flye_out/assembly_graph.gv  assembly_graph.gv 2>/dev/null || true

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flye: \$(flye --version 2>&1)
    END_VERSIONS
    """

    stub:
    """
    touch assembly.fasta assembly_info.txt assembly_graph.gfa assembly_graph.gv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        flye: 2.9.6
    END_VERSIONS
    """
}
