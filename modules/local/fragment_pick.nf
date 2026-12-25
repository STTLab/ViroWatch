// The usable contig of one id, from the isolate assembly and then MetaFlye (bin/fragment_pick.py).
// Full-genome samples: usable = any contig (decides the MetaFlye fallback only).
// Fragments: a contig covering pick.min_span_fraction of the scheme's expected span, oriented to
// the reference and cut before a duplicated (concatemer) copy.

process FRAGMENT_PICK {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/../../envs/fragment_join.yaml"
    container "community.wave.seqera.io/library/python_pysam_biopython_minimap2_pruned:a7627da706a40b41"

    input:
    // sources: e.g. ['flye'] or ['flye', 'metaflye'], in the order to try; one consensus and one
    // assembly_info.txt per source, in the same order (empty lists when an assembly failed)
    tuple val(meta), val(sources), path(consensus, stageAs: 'cand??/consensus.fa'), path(info, stageAs: 'cand??/assembly_info.txt')
    path scheme
    path ref

    output:
    tuple val(meta), env('PICK'),                                    emit: decision
    tuple val(meta), path("${meta.id}.pick.tsv"),                    emit: tsv
    tuple val(meta), path("${meta.id}.pick.fa"), optional: true,     emit: fasta
    path "versions.yml",                                             emit: versions

    script:
    def frag = meta.fragment ? "--fragment ${meta.fragment} --scheme ${scheme}" : ''
    def srcs = sources.join(' ')
    """
    set -- ${srcs}
    args=""
    for d in \$(ls -d cand*/ 2>/dev/null | sort); do
        args="\$args --candidate \$1 \${d}consensus.fa \${d}assembly_info.txt"
        shift
    done

    PICK=\$(fragment_pick.py --id ${meta.id} ${frag} --ref ${ref} \$args --out-prefix ${meta.id}.pick)

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        minimap2: \$(minimap2 --version 2>&1)
    END_VERSIONS
    """

    stub:
    // Stub consensus files are empty: no usable contig, so the fallbacks run
    """
    printf 'id\\tfragment\\tsource\\n${meta.id}\\t${meta.fragment ?: ''}\\tnone\\n' > ${meta.id}.pick.tsv
    PICK=none

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12
        minimap2: 2.29
    END_VERSIONS
    """
}
