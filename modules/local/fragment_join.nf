// Score the overlap of a two-fragment sample with its reads and join it (bin/fragment_join.py,
// ported from the lab's score_overlap.py and join_fragments.py). Published to
// <sample>/06_fragment_join/. joined.fa is polished once more (MEDAKA_GENOME) into
// <sample>_genome.fa.

process FRAGMENT_JOIN {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/../../envs/fragment_join.yaml"
    container "community.wave.seqera.io/library/python_pysam_biopython_minimap2_pruned:a7627da706a40b41"

    input:
    // meta: the sample (id = sample); one element per fragment that has a consensus, in any order
    tuple val(meta), val(fragments), path(fastas, stageAs: 'frag??/consensus.fa'), path(reads, stageAs: 'frag??/reads.fq.gz'), path(picks, stageAs: 'frag??/pick.tsv')
    path scheme
    path ref

    output:
    tuple val(meta), path("join.json"),                       emit: json
    tuple val(meta), path("joined.fa"), path("joined_reads.fq.gz"), optional: true, emit: joined
    tuple val(meta), path("${meta.id}_*.fa"),                 emit: fragments
    tuple val(meta), path("fragment_source.tsv"),             emit: source
    tuple val(meta), path("assembly_info.txt"),               emit: info
    path "{overlap_*.tsv,candidate.fa,*.bam,*.bai}",          optional: true, emit: scoring
    path "versions.yml",                                      emit: versions

    script:
    def names = fragments.join(' ')
    """
    set -- ${names}
    args=""
    for d in \$(ls -d frag*/ 2>/dev/null | sort); do
        args="\$args --fragment \$1 \${d}consensus.fa \${d}reads.fq.gz \${d}pick.tsv"
        shift
    done
    fragment_join.py --sample ${meta.id} --scheme ${scheme} --ref ${ref} --outdir . \\
        --threads ${task.cpus} \$args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //')
        pysam: \$(python -c 'import pysam; print(pysam.__version__)')
        biopython: \$(python -c 'import Bio; print(Bio.__version__)')
        minimap2: \$(minimap2 --version 2>&1)
        samtools: \$(samtools --version | head -1 | sed 's/samtools //')
    END_VERSIONS
    """

    stub:
    // Stub: every complete sample is joined, so the genome steps run too
    def complete = fragments.size() >= 2
    """
    for f in ${fragments.join(' ')}; do printf '>${meta.id}_%s\\nACGT\\n' \$f > ${meta.id}_\$f.fa; done
    cat ${meta.id}_*.fa > ${meta.id}_fragments.fa
    printf '#seq_name\\tlength\\tcov.\\n' > assembly_info.txt
    printf 'sample\\tfragment\\tsource\\n' > fragment_source.tsv
    printf 'sample\\tverdict\\n${meta.id}\\tsame_virus\\n' > overlap_score.tsv
    status=${complete ? 'joined' : 'missing_fragment'}
    printf '{"sample": "${meta.id}", "status": "%s", "resistance_source": "%s"}\\n' \$status \$( [ \$status = joined ] && echo genome || echo F1 ) > join.json
    if [ \$status = joined ]; then printf '>${meta.id}_genome\\nACGT\\n' > joined.fa; echo | gzip -n > joined_reads.fq.gz; fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12
        pysam: 0.23.3
        biopython: 1.85
        minimap2: 2.29
        samtools: 1.22
    END_VERSIONS
    """
}
