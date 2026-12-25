// The reads a fragment's read-seeded consensus, its overlap scoring and the joined genome's
// polish use (the lab's one_sample.sh): reads with a supplementary alignment to the reference
// (intra-read duplication, chimeras) dropped, sorted by name (so the seeded shuffle does not
// depend on the read order of earlier steps), shuffled with --fragment_seed, the first
// --fragment_subsample kept.

process FRAGMENT_READS {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/../../envs/fragment_join.yaml"
    container "community.wave.seqera.io/library/python_pysam_biopython_minimap2_pruned:a7627da706a40b41"

    input:
    tuple val(meta), path(reads)
    path ref

    output:
    tuple val(meta), path("${meta.id}.subsample.fq.gz"), emit: reads
    path "versions.yml",                                  emit: versions

    script:
    def n    = params.fragment_subsample
    def seed = params.fragment_seed
    """
    minimap2 -t ${task.cpus} -ax map-ont ${ref} ${reads} 2>/dev/null \\
        | samtools view -f 2048 - | cut -f1 | sort -u > dup.ids
    seqkit grep -v -f dup.ids ${reads} 2>/dev/null > clean.fq
    seqkit sort -n -o sorted.fq clean.fq 2>/dev/null
    seqkit shuffle -s ${seed} -o shuf.fq sorted.fq 2>/dev/null
    seqkit head -n ${n} shuf.fq | gzip -n > ${meta.id}.subsample.fq.gz
    echo "${meta.id}: \$(wc -l < dup.ids) reads with a supplementary alignment dropped, \$(seqkit stats -T ${meta.id}.subsample.fq.gz | awk 'NR==2{print \$4}') used"

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version 2>&1)
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
        seqkit: \$(seqkit version | sed 's/seqkit v//')
    END_VERSIONS
    """

    stub:
    """
    echo | gzip -n > ${meta.id}.subsample.fq.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: 2.29
        samtools: 1.22
        seqkit: 2.10.0
    END_VERSIONS
    """
}
