// Calls variants from filtered ONT reads against one reference genome.
// meta must contain: id (sample), ref_id (reference label).
// Copies the raw VCF and alignment BAM to the work root for downstream processing.

process MEDAKA_VARIANT {
    tag "${meta.id}:${meta.ref_id}"
    label 'process_high'

    conda "${projectDir}/envs/medaka.yaml"
    container "ontresearch/medaka:v2.1.1"

    input:
    tuple val(meta), path(reads), path(ref_fasta)

    output:
    tuple val(meta), path("medaka.annotated.vcf"),  emit: vcf
    tuple val(meta), path("calls_to_ref.bam"),      emit: bam
    tuple val(meta), path("calls_to_ref.bam.bai"),  emit: bai
    path "versions.yml",                             emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    """
    medaka_variant \\
        -i ${reads} \\
        -r ${ref_fasta} \\
        -o medaka_var_out \\
        -t ${task.cpus} \\
        ${args}

    cp medaka_var_out/medaka.annotated.vcf .
    cp medaka_var_out/calls_to_ref.bam     .
    cp medaka_var_out/calls_to_ref.bam.bai .

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        medaka: \$(medaka --version 2>&1 | sed 's/medaka //')
    END_VERSIONS
    """

    stub:
    """
    touch medaka.annotated.vcf calls_to_ref.bam calls_to_ref.bam.bai

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        medaka: 2.1.1
    END_VERSIONS
    """
}
