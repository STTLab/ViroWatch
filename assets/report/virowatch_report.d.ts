/**
 * ViroWatch run report data: the shape of <outdir>/report/report_data.json,
 * written by bin/virowatch_report.py (collect step) and read by its render step.
 *
 * This file is the contract for anything else that renders or ingests the report
 * (a web front end, NosoGraph). Contract rules: docs/REPORT_CONTRACT.md.
 *
 * Versioning: `schema_version` is MAJOR.MINOR. A new optional field bumps MINOR; a
 * removed or renamed field, or a changed meaning, bumps MAJOR.
 *
 * Privacy: sample IDs only. No field may hold patient data (name, HN, birth date,
 * viral load, CD4); a clinical report is a separate, later step.
 *
 * Conventions: positions are 1-based and inclusive. A missing value is `null`, never
 * an empty string or 0. A section whose tool did not run for the sample is `null`.
 */

/**
 * "1.1" added RunSettings.skip_sierrapy and SampleReport.drug_resistance_status.
 * "1.2" added two-fragment samples (ReportData.genomes, SampleReport.fragment/sample_group),
 * SampleReport.consensus_source (MetaFlye fallback), the fragment/fallback RunSettings and the
 * MapSegment classes "meta" and "disc".
 */
export type SchemaVersion = "1.0" | "1.1" | "1.2";

/** Top level of report_data.json. */
export interface ReportData {
  schema_version: SchemaVersion;
  generator: { name: "virowatch_report.py"; schema_version: SchemaVersion };
  /** ISO 8601 with offset, e.g. "2026-12-06T17:02:11+00:00". */
  generated: string;
  /** "hiv1" turns on the HIV-only parts: HXB2 map, SierraPy, PR/RT/IN mutation lists. */
  organism_sections: "hiv1" | "generic";
  run: RunInfo;
  /** Run-level caveats for the reader, e.g. a missing optional tool. */
  notes: string[];
  /**
   * One per published sample folder, sorted by sample_id. A two-fragment sample has one
   * entry per fragment (sample_id "<sample>_<fragment>", with `fragment` and `sample_group`).
   */
  samples: SampleReport[];
  /** Two-fragment samples at genome level (1.2+), sorted by sample; [] when there are none. */
  genomes?: GenomeReport[];
}

// ── run level ────────────────────────────────────────────────────────────────

export interface RunInfo {
  /** Name of the run's outdir folder. */
  name: string;
  /** Nextflow session id (manifest_inputs.json / manifest.json). */
  run_id: string | null;
  producer: { name: string | null; version: string | null };
  organism: { taxid?: string; sciname?: string };
  references: ReferenceInfo[];
  settings: RunSettings;
  /** Where `settings` came from. Runs made before ViroWatch 0.2.0 did not record them. */
  settings_source: "manifest_inputs" | "nextflow_log" | "not_recorded";
  tool_versions: ToolVersion[];
  /** Whether <outdir>/manifest.json (NosoGraph run manifest) exists. */
  has_manifest: boolean;
}

export interface ReferenceInfo {
  id: string;          // e.g. "HXB2"
  accession: string;   // e.g. "K03455.1"
  name?: string;       // e.g. "HIV-1 HXB2"
}

/** pipeline_info/manifest_inputs.json "settings". Every key optional (older runs). */
export interface RunSettings {
  medaka_model?: string;
  flye_mode?: "meta" | "isolate";
  chopper?: { q?: number; minlength?: number; maxlength?: number };
  kraken2_db?: string | null;
  kraken2_confidence?: number;
  mapping_reference?: string | null;
  /** --skip_sierrapy (1.1+): true = SierraPy was not run, by the user's choice. */
  skip_sierrapy?: boolean;
  /** --flye_meta_fallback (1.2+); only acts with flye_mode "isolate". */
  flye_meta_fallback?: boolean;
  /** --fragment_scheme file, --fragment_subsample and --fragment_seed (1.2+). */
  fragment_scheme?: string | null;
  fragment_subsample?: number;
  fragment_seed?: number;
}

/** One line of pipeline_info/software_versions.yml. */
export interface ToolVersion {
  process: string | null;   // e.g. "ASSEMBLY:FLYE"
  tool: string;             // e.g. "flye"
  version: string;          // e.g. "2.9.6-b1802"
}

// ── per sample ───────────────────────────────────────────────────────────────

export interface SampleReport {
  sample_id: string;
  /** Two-fragment samples (1.2+): this entry's fragment, e.g. "F1", and its sample. */
  fragment?: string;
  sample_group?: string;
  /**
   * Which assembly `contigs` come from (1.2+): "metaflye" when the MetaFlye fallback ran
   * (03_medaka_consensus_meta), else "flye"; null without a consensus.
   */
  consensus_source?: "flye" | "metaflye" | null;
  /** assembled = at least one consensus contig; no_assembly = ran, no contig; no_output = no read QC, mapping QC, variants or contig. */
  status: "assembled" | "no_assembly" | "no_output";
  read_qc: ReadQC | null;
  kraken2: Kraken2Summary | null;
  mapping_qc: MappingQC | null;
  assembly_qc: AssemblyQC | null;
  /** medaka consensus contigs (03_medaka_consensus), sorted by contig number. */
  contigs: Contig[];
  assembly_graph: AssemblyGraph | null;
  /** null when organism_sections is "generic", blastn is unavailable or nothing hit HXB2. */
  hxb2_map: GenomeMap | null;
  /** null when organism_sections is "generic" or SierraPy did not run; [] when no contig had PR/RT/IN. */
  drug_resistance: ContigResistance[] | null;
  /**
   * Why drug_resistance is what it is (1.1+; absent in 1.0 reports).
   * reported = SierraPy result read ([] = no contig with PR/RT/IN);
   * skipped = --skip_sierrapy was set: not run on purpose, NOT "no resistance found"
   *           (drug_resistance and contigs[].subtype are then null);
   * not_available = SierraPy output missing or unreadable (see notes);
   * not_applicable = organism_sections is "generic".
   */
  drug_resistance_status?: DrugResistanceStatus;
  /** One per reference under 05_medaka_variant/<REF>/. */
  variants: VariantSet[];
}

export type DrugResistanceStatus = "reported" | "skipped" | "not_available" | "not_applicable";

/** NanoStat summary of the reads ViroWatch assembled (00_nanostat). */
export interface ReadQC {
  reads: number | null;
  bases: number | null;
  mean_length: number | null;
  median_length: number | null;
  length_sd: number | null;
  n50: number | null;
  mean_q: number | null;
  median_q: number | null;
  /** NanoStat's own text, e.g. { cutoff: ">Q20", value: "838 (63.8%) 3.2Mb" }. */
  q_cutoffs: { cutoff: string; value: string }[];
}

/** Kraken2 report (00_kraken2, optional). */
export interface Kraken2Summary {
  classified_pct: number;
  unclassified_pct: number;
  /** Top 10 by clade read count. */
  top_species: KrakenTaxon[];
  top_genera: KrakenTaxon[];
}

export interface KrakenTaxon {
  rank: "S" | "G";
  taxid: string;
  name: string;
  /** % of all reads in this clade. */
  pct: number | null;
  /** Reads in this clade. */
  reads: number;
}

/** Qualimap bamqc genome_results.txt (00_qualimap). */
export interface MappingQC {
  /** Reference file name, or the sequence name Qualimap reports. */
  reference: string | null;
  ref_bp?: number | null;
  mapped_reads?: number | null;
  mapped_pct?: number | null;
  mean_cov?: number | null;
  sd_cov?: number | null;
  /** sd_cov / mean_cov. */
  cv: number | null;
  pct_ge1x: number | null;
  /** "% of reference with coverage >= depth", as Qualimap lists it. */
  coverage: { depth: number; pct: number | null }[];
  mean_mapq?: number | null;
  error_rate?: number | null;
}

/** QUAST report.tsv (04_quast). */
export interface AssemblyQC {
  contigs: number | null;
  total_length: number | null;
  largest: number | null;
  n50: number | null;
  l50: number | null;
  aun: number | null;
  gc_pct: number | null;
}

export interface Contig {
  /** "<SID>_contig_N" (consensus.contig_renamed.fa). */
  name: string;
  length: number;
  /** From Flye assembly_info.txt; null if the contig is not listed there. */
  flye_depth: number | null;
  circular: boolean | null;
  repeat: boolean | null;
  hxb2: Hxb2Location | null;
  /** Top 3 hits per BLAST database, keyed by database name ("core_nt", "los_alamos", ...). */
  blast: Record<string, BlastHit[]>;
  /** SierraPy subtype text for contigs that cover PR, RT or IN; otherwise null. */
  subtype: string | null;
}

/** Collinear dc-megablast HSPs of a contig against HXB2 (K03455.1). */
export interface Hxb2Location {
  strand: "+" | "-";
  start: number;
  end: number;
  /** HXB2 bases covered (union of blocks). */
  covered: number;
  /** Merged HXB2 intervals [start, end]. */
  blocks: [number, number][];
}

/** One BLAST subject; identity and length summed over all its HSPs. */
export interface BlastHit {
  accession: string;
  title: string;
  sciname: string;
  pct_identity: number | null;
  align_len: number;
  /** Union of HSP query spans / contig length, %. */
  query_cov: number | null;
  evalue: number;
  bits: number;
  hsps: number;
}

/** Flye assembly_graph.gfa summary (01_flye). */
export interface AssemblyGraph {
  nodes: number;
  /** Links between different nodes. */
  links: number;
  /** "assets/graphs/<SID>.png" relative to the report folder, or null without Bandage. */
  image: string | null;
  /** Flye contigs (all, before ViroWatch filtering) that share >= 500 bp of HXB2. */
  alt_pairs: { a: string; b: string; shared_bp: number }[];
  /** alt_pairs not empty, or any link between nodes. */
  alternative_path: boolean;
  contigs: GraphContig[];
}

export interface GraphContig {
  /** Flye name, e.g. "contig_3". */
  name: string;
  length: number;
  depth: number;
  circular: boolean;
  repeat: boolean;
  /** CSS colour shared by the graph image, the map and the table. */
  colour: string;
  /** [start, end] on HXB2, or null without a hit. */
  hxb2: [number, number] | null;
}

/** Data for the HXB2 genome map (the renderer draws the gene track itself). */
export interface GenomeMap {
  reference: string;   // "K03455.1 (HXB2)"
  length: number;      // 9719
  rows: MapRow[];
}

export interface MapRow {
  label: string;       // e.g. "Flye assembly"
  sublabel: string;    // e.g. "3 contigs (all)"
  segments: MapSegment[];
}

export interface MapSegment {
  start: number;
  end: number;
  /**
   * "ctg" = Flye contig or fragment, "gen" = consensus contig or joined genome,
   * "meta" = MetaFlye contig (1.2+), "disc" = fragment of a DISCORDANT sample (1.2+).
   */
  cls: "ctg" | "gen" | "meta" | "disc";
  /** Fill colour; null = the class colour. */
  colour: string | null;
  /** Hover text. */
  tip: string;
}

/** SierraPy (Stanford HIVdb) result for one contig with PR, RT or IN. */
export interface ContigResistance {
  contig: string;
  subtype: string;
  genes: {
    gene: "PR" | "RT" | "IN" | string;
    first_aa: number;
    last_aa: number;
    mutations: { text: string; sdrm: boolean; apobec: boolean; unusual: boolean }[];
  }[];
  drugs: DrugScore[];
  /** Surveillance DRMs plus mutations contributing to a drug score >= 15. */
  drms: string[];
}

export interface DrugScore {
  drug_class: "PI" | "NRTI" | "NNRTI" | "INSTI" | string;
  drug: string;        // HIVdb display abbreviation, e.g. "DTG"
  score: number;
  /** 1 Susceptible, 2 Potential low-level, 3 Low-level, 4 Intermediate, 5 High-level. */
  level: 1 | 2 | 3 | 4 | 5;
  text: string;
  partial: { mutations: string[]; score: number }[];
}

/** medaka variant + SnpEff calls against one reference. */
export interface VariantSet {
  reference: string;   // e.g. "HXB2"
  /** ##contig IDs in the VCF header. */
  accessions: string[];
  records: number;
  snps: number;
  indels: number;
  passed: number;
  median_dp: number | null;
  median_qual: number | null;
  /** Records with a SnpEff HIGH or MODERATE effect. */
  protein_changing: number;
  /** Amino-acid changes in PR / RT / IN (SnpEff HGVS.p, short form, e.g. "K103N"). */
  local_mutations: { PR: string[]; RT: string[]; IN: string[] };
  annotations: VariantAnnotation[];
}

export interface VariantAnnotation {
  pos: number;
  change: string;          // "A>G"
  qual: number | null;
  filter: string;
  dp: number | null;
  /** Alt-supporting / all spanning reads, from medaka INFO/SR. */
  alt_fraction: number | null;
  gene: string;
  feature: string;
  effect: string;
  hgvs_c: string;
  hgvs_p: string;
}

// ── two-fragment samples (1.2+) ─────────────────────────────────────────────

/**
 * joined = the fragments were joined into one genome;
 * not_joined_discordant = the overlap has >= 2 fixed differences: the fragments come from
 *   different viruses, no genome; not_joined_no_overlap = the overlap is shorter than the
 *   scheme's minimum, longer than its maximum or below its identity; missing_fragment = a
 *   fragment has no consensus. When not joined, drug resistance is the scheme's drm fragment's.
 */
export type GenomeStatus = "joined" | "not_joined_discordant" | "not_joined_no_overlap" | "missing_fragment";

export interface GenomeReport {
  /** The samplesheet sample; its fragments are SampleReports "<sample>_<fragment>". */
  sample: string;
  /** Fragment scheme name, e.g. "hiv1_2frag". */
  scheme: string | null;
  status: GenomeStatus;
  /** In scheme order. */
  fragments: FragmentReport[];
  /** null when the overlap was not scored (a fragment missing). */
  overlap: OverlapScore | null;
  /** The joined genome (06_fragment_join/<sample>_genome.fa); null when not joined. */
  genome: { name: string; length: number; hxb2: Hxb2Location | null; blast: Record<string, BlastHit[]> } | null;
  /** Fragments and genome on HXB2; null as for SampleReport.hxb2_map. */
  hxb2_map: GenomeMap | null;
  /** SierraPy of the genome, or of resistance_source when not joined; null as for SampleReport. */
  resistance: ContigResistance[] | null;
  /** "genome", or the fragment the resistance comes from (e.g. "F1"). */
  resistance_source: string | null;
  drug_resistance_status: DrugResistanceStatus;
}

export interface FragmentReport {
  fragment: string;
  /** The fragment's SampleReport. */
  sample_id: string;
  /** flye / metaflye = a picked contig of that assembly; readseed = read-seeded consensus. */
  source: "flye" | "metaflye" | "readseed" | "missing";
  /** The picked contig ("<sample>_<fragment>_contig_N"); null for readseed or missing. */
  contig: string | null;
  length: number | null;
  /** Reads used for the read-seeded consensus, the overlap scoring and the genome polish. */
  reads: number | null;
  hxb2: Hxb2Location | null;
}

/** The read-based overlap score (06_fragment_join/overlap_score.tsv). Counts are columns of the inner window. */
export interface OverlapScore {
  /** same_virus, "same_virus(polymorphic)", check, low_depth, DISCORDANT, or not_joined (outside the overlap limits). */
  verdict: string | null;
  /** Overlap length (bp) and identity (0–1) of the two fragment consensus sequences. */
  bp: number | null;
  identity: number | null;
  fixed?: number | null;
  shared?: number | null;
  one_sided?: number | null;
  indel_disc?: number | null;
  low_depth?: number | null;
  /** Scored window between the overlap primers. */
  window_bp?: number | null;
  primers?: string | null;
  /** [last base taken from the first fragment, first base taken from the second], each in its own fragment's coordinates. */
  junction?: [number, number] | null;
  /** Reads used per fragment (first, second in scheme order). */
  reads_f1?: number | null;
  reads_f2?: number | null;
  /** Median read depth in the window per fragment. */
  depth_f1?: number | null;
  depth_f2?: number | null;
  /** Share of the first fragment's reads that look like the second (cross_f1), and the reverse. */
  cross_f1?: number | null;
  cross_f2?: number | null;
  /** false when the overlap is not at the fragments' ends (> 50 bp in). */
  at_fragment_ends?: boolean | null;
}
