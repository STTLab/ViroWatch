// Stage I/O helpers for Airflow staged invocation.
// Each workflow rebuilds the input channel for a stage from published 0N_ files on disk,
// so individual --stage <name> runs find upstream outputs without in-memory channel state.

// ── Samplesheet → [meta, fastq] ───────────────────────────────────────────────

// A relative fastq path is read from the samplesheet's own folder, so a sheet works
// from any launch dir. Older sheets written relative to the launch dir still work:
// that path is tried when the sheet-relative one does not exist.
//
// meta: id, sample, fragment, scheme. A full-genome sample has one row and no fragment
// (id = sample). A two-fragment sample has one row per fragment of --fragment_scheme
// (id = <sample>_<fragment>). The rows are checked here, before any task runs, and the
// id → sample/fragment table is written to pipeline_info/sample_groups.tsv for the
// later stages and for bin/ (manifest, report).

workflow SAMPLESHEET_TO_CHANNEL {
    main:
    def rows = samplesheetRows()
    writeSampleGroups(rows.collect { r -> r[0] })

    emit:
    channel.fromList(rows)
}

def samplesheetRows() {
    def sheet = file(params.input, checkIfExists: true)
    def rows = sheet.splitCsv(header: true, strip: true)
    rows.eachWithIndex { row, i ->
        if (!row.sample) error "Samplesheet row ${i + 2} has no 'sample': ${row}"
        if (!row.fastq)  error "Samplesheet row ${i + 2} has no 'fastq': ${row}"
    }
    def scheme = null
    def out = []
    rows.groupBy { row -> row.sample }.each { sample, group ->
        def frags = group.collect { row -> row.fragment ?: '' }
        if (frags.every { f -> !f }) {
            if (group.size() > 1)
                error "Sample '${sample}' has ${group.size()} rows and no fragment column values. " +
                      "A full-genome sample has one row; a two-fragment sample has one row per fragment."
            out << [[id: sample, sample: sample, fragment: null, scheme: null],
                    samplesheetFastq(group[0].fastq, sheet)]
            return
        }
        scheme = scheme ?: fragmentScheme()
        def want = scheme.fragments as List
        if (frags.any { f -> !f })
            error "Sample '${sample}' mixes rows with and without a fragment. " +
                  "Give every row a fragment (${want.join(', ')}), or use one row without."
        if (frags.sort() != want.collect().sort())
            error "Sample '${sample}' has fragments ${frags.join(', ')}; scheme '${scheme.name}' " +
                  "needs exactly one row for each of ${want.join(', ')}."
        group.sort { row -> want.indexOf(row.fragment) }.each { row ->
            out << [[id: "${sample}_${row.fragment}".toString(), sample: sample,
                     fragment: row.fragment, scheme: scheme.name],
                    samplesheetFastq(row.fastq, sheet)]
        }
    }
    def ids = out.collect { r -> r[0].id }
    def clash = ids.findAll { id -> ids.count(id) > 1 }.unique()
    if (clash)
        error "Samplesheet ids clash: ${clash.join(', ')}. A fragment id is <sample>_<fragment>, " +
              "so it must not also be the name of another sample."
    return out
}

// The fragment scheme (--fragment_scheme): fragment order, expected spans, overlap primers
// and scoring thresholds. Only two-fragment schemes are supported.
def fragmentScheme() {
    def f = file(params.fragment_scheme, checkIfExists: true)
    def s = new groovy.json.JsonSlurper().parse(f)
    if (!s.name || !(s.fragments instanceof List) || s.fragments.size() != 2)
        error "--fragment_scheme ${f}: needs a name and exactly two fragments, in genome order"
    return s
}

def writeSampleGroups(metas) {
    def f = file("${params.outdir}/pipeline_info/sample_groups.tsv")
    f.parent.mkdirs()
    f.text = "id\tsample\tfragment\tscheme\n" + metas.collect { m ->
        [m.id, m.sample, m.fragment ?: '', m.scheme ?: ''].join('\t')
    }.join('\n') + '\n'
}

// meta for a published sample folder, from pipeline_info/sample_groups.tsv. A folder the
// table does not list (or an outdir from before 0.3.0, without the table) is a full genome.
def sampleMeta(String id) {
    def f = file("${params.outdir}/pipeline_info/sample_groups.tsv")
    if (f.exists()) {
        def row = f.splitCsv(header: true, sep: '\t').find { r -> r.id == id }
        if (row) return [id: id, sample: row.sample, fragment: row.fragment ?: null, scheme: row.scheme ?: null]
    }
    return [id: id, sample: id, fragment: null, scheme: null]
}

def samplesheetFastq(String path, sheet) {
    if (path.startsWith('/') || path.contains('://')) {
        def given = file(path)
        if (given.exists()) return given
        error "Samplesheet fastq not found: '${path}'"
    }
    def nearSheet = sheet.parent.resolve(path)
    if (nearSheet.exists()) return nearSheet
    def fromLaunchDir = file(path)
    if (fromLaunchDir.exists()) return fromLaunchDir
    error "Samplesheet fastq not found: '${path}' (looked in ${sheet.parent} and the launch dir)"
}

// ── Filtered reads from outdir → [meta, filtered_fq] ─────────────────────────
// Finds: <outdir>/<SID>/<SID>.filtered.fq.gz

workflow STAGE_IO_FILTERED_FQ {
    emit:
    channel
        .fromPath("${params.outdir}/*/*.filtered.fq.gz", checkIfExists: true)
        .map { fq ->
            def meta = sampleMeta(fq.parent.name)
            [meta, fq]
        }
}

// ── Flye assembly from outdir → [meta, assembly_fasta] ────────────────────────
// Finds: <outdir>/<SID>/01_flye/assembly.fasta

workflow STAGE_IO_ASSEMBLY {
    emit:
    channel
        .fromPath("${params.outdir}/*/01_flye/assembly.fasta", checkIfExists: true)
        .map { fa ->
            def meta = sampleMeta(fa.parent.parent.name)
            [meta, fa]
        }
}

// ── Flye assembly_info from outdir → [meta, assembly_info.txt] ───────────────
// Finds: <outdir>/<SID>/01_flye/assembly_info.txt (the isolate/default assembly)

workflow STAGE_IO_FLYE_INFO {
    emit:
    publishedFiles('01_flye/assembly_info.txt')
}

// ── Inputs of the fragment_join stage ────────────────────────────────────────
// The isolate (or default) and MetaFlye consensus and Flye assembly_info of every id.

workflow STAGE_IO_FRAGMENT_INPUTS {
    emit:
    iso_renamed  = publishedFiles('03_medaka_consensus/consensus.contig_renamed.fa')
    iso_info     = publishedFiles('01_flye/assembly_info.txt')
    meta_renamed = publishedFiles('03_medaka_consensus_meta/consensus.contig_renamed.fa')
    meta_info    = publishedFiles('01_flye_meta/assembly_info.txt')
}

// [meta, file] for <outdir>/<id>/<rel>, for every id that has it
def publishedFiles(String rel) {
    channel
        .fromPath("${params.outdir}/*/${rel}")
        .map { f -> [sampleMeta(f.parent.parent.name), f] }
}

// ── Polished consensus from outdir → [meta, fasta] ───────────────────────────
// The consensus each id goes on with: 03_medaka_consensus_meta/ (the MetaFlye fallback)
// where it exists, else 03_medaka_consensus/.
//   STAGE_IO_MEDAKA:    consensus.contig_renamed.fa (BLAST/sierrapy hits carry the sample prefix)
//   STAGE_IO_CONSENSUS: consensus.fasta (QUAST; the original medaka contig names)

workflow STAGE_IO_MEDAKA {
    emit:
    consensusPreferMeta('consensus.contig_renamed.fa')
}

workflow STAGE_IO_CONSENSUS {
    emit:
    consensusPreferMeta('consensus.fasta')
}

def consensusPreferMeta(String name) {
    channel
        .fromPath("${params.outdir}/*/03_medaka_consensus{,_meta}/${name}")
        .map { fa -> [fa.parent.parent.name, fa] }
        .groupTuple()
        .map { id, fas ->
            def meta = fas.find { fa -> fa.parent.name.endsWith('_meta') }
            [sampleMeta(id), meta ?: fas[0]]
        }
}
