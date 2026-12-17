// Racon polishing: 3 rounds of minimap2 overlap + racon.
// Needs both minimap2 and racon — uses envs/assemblers.yaml.
// Fixes the legacy exit_code=0 #$? bug: real exit codes propagate via set -e.

process RACON {
    tag "$meta.id"
    label 'process_high'

    conda "${moduleDir}/../../envs/assemblers.yaml"
    // Multi-tool container: minimap2 2.26 + racon 1.5.0 (no published image pairs racon with 2.29)
    container "quay.io/biocontainers/mulled-v2-2973f577872b788012017f5706a30dd2f5037017:e7faa7a4fc0adc003d6e7a651d0626ddd4602819-0"

    input:
    tuple val(meta), path(assembly), path(reads)

    output:
    tuple val(meta), path("final_polished.fa"), emit: consensus
    // Intermediate polishing rounds published to 02_racon/ but not consumed downstream
    tuple val(meta), path("racon_iter_1.fa")
    tuple val(meta), path("racon_iter_2.fa")
    tuple val(meta), path("racon_iter_3.fa")
    path "overlap_iter_*.paf",                  emit: overlaps
    path "versions.yml",                        emit: versions

    script:
    """
    # Iteration 1
    minimap2 -x map-ont -t ${task.cpus} -o overlap_iter_1.paf ${assembly} ${reads}
    racon -t ${task.cpus} ${reads} overlap_iter_1.paf ${assembly} > racon_iter_1.fa

    # Iteration 2
    minimap2 -x map-ont -t ${task.cpus} -o overlap_iter_2.paf racon_iter_1.fa ${reads}
    racon -t ${task.cpus} ${reads} overlap_iter_2.paf racon_iter_1.fa > racon_iter_2.fa

    # Iteration 3
    minimap2 -x map-ont -t ${task.cpus} -o overlap_iter_3.paf racon_iter_2.fa ${reads}
    racon -t ${task.cpus} ${reads} overlap_iter_3.paf racon_iter_2.fa > racon_iter_3.fa

    cp racon_iter_3.fa final_polished.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version 2>&1)
        racon: \$(racon --version 2>&1 | sed 's/v//')
    END_VERSIONS
    """

    stub:
    """
    touch racon_iter_1.fa racon_iter_2.fa racon_iter_3.fa final_polished.fa
    touch overlap_iter_1.paf overlap_iter_2.paf overlap_iter_3.paf

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: 2.29
        racon: 1.5.0
    END_VERSIONS
    """
}
