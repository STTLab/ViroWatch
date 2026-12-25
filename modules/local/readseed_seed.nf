// Seed for a fragment's read-seeded consensus (the lab's one_sample.sh, default branch): the
// highest-quality read within ±100 bp of the median read length, oriented to the reference.
// MEDAKA_READSEED_R1/R2 then polish it twice with the same reads. No seed (no reads): no output.

process READSEED_SEED {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/../../envs/fragment_join.yaml"
    container "community.wave.seqera.io/library/python_pysam_biopython_minimap2_pruned:a7627da706a40b41"

    input:
    tuple val(meta), path(reads)
    path ref

    output:
    tuple val(meta), path("seed.fa"), optional: true, emit: seed
    path "versions.yml",                               emit: versions

    script:
    """
    med=\$(seqkit fx2tab -n -l ${reads} | awk '{print \$NF}' | sort -n | awk '{a[NR]=\$1} END{if (NR) print a[int((NR+1)/2)]}')
    if [ -n "\$med" ]; then
        sid=\$(seqkit fx2tab -n -i -l -q ${reads} | awk -v m=\$med '\$2>=m-100 && \$2<=m+100' | sort -k3,3gr | awk 'NR==1{print \$1}')
        seqkit grep -p "\$sid" ${reads} | seqkit fq2fa > seed.fa
        strand=\$(minimap2 -x asm20 ${ref} seed.fa 2>/dev/null | sort -k10,10nr | awk 'NR==1{print \$5}')
        if [ "\$strand" = "-" ]; then seqkit seq -r -p -t dna seed.fa > seed.tmp && mv seed.tmp seed.fa; fi
        echo "${meta.id}: seed \$sid (median read \$med bp, strand \$strand)"
    else
        echo "${meta.id}: no reads, no read-seeded consensus"
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$(minimap2 --version 2>&1)
        seqkit: \$(seqkit version | sed 's/seqkit v//')
    END_VERSIONS
    """

    stub:
    """
    touch seed.fa

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        minimap2: 2.29
        seqkit: 2.10.0
    END_VERSIONS
    """
}
