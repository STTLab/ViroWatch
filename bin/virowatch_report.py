#!/usr/bin/env python3
"""ViroWatch run report: one HTML page per run plus one per sample, from a finished outdir.

Two steps with a fixed contract between them (docs/REPORT_CONTRACT.md):

  collect  <outdir>  ->  <out>/report_data.json   (shape: assets/report/virowatch_report.d.ts)
  render   report_data.json  ->  <out>/index.html, <out>/samples/<SID>.html

The JSON is the interface: another renderer (a web front end, NosoGraph) can read it
without knowing ViroWatch's folder layout, which only bin/virowatch_layout.py knows.

The report shows sample IDs only. It never reads or writes patient data (names, HN,
viral load, CD4); clinical reporting is a separate, later step.

usage:
  virowatch_report.py --outdir results [--out results/report] [--hxb2 HXB2.fa]
                      [--blastn blastn] [--bandage Bandage] [--collect-only | --render-only]

Standard library only. Optional tools: blastn (places contigs on HXB2), Bandage (draws
the Flye assembly graph). Without them those parts are left out, with a note.
"""
from __future__ import annotations

import argparse
import collections
import datetime as dt
import gzip
import html
import json
import os
import re
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import virowatch_layout as L  # noqa: E402

SCHEMA_VERSION = "1.2"
GENERATOR = "virowatch_report.py"
HIV1_TAXID = "11676"
HXB2_LEN = 9719
GENES = [("5' LTR", 1, 634, 1), ('gag', 790, 2292, 1), ('pol', 2085, 5096, 3), ('vif', 5041, 5619, 1),
         ('vpr', 5559, 5850, 3), ('vpu', 6062, 6310, 2), ('env', 6225, 8795, 3), ('nef', 8797, 9417, 1),
         ("3' LTR", 9086, 9719, 2), ('tat', 5831, 6045, 2), ('tat', 8379, 8469, 1), ('rev', 5970, 6045, 3),
         ('rev', 8379, 8653, 2)]
PAL = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#17becf', '#bcbd22', '#7f7f7f']
ALT_MIN = 500   # bp of shared HXB2 span for two contigs of one assembly to count as alternative paths
LEVEL = {1: 'S', 2: 'Potential low', 3: 'Low', 4: 'Int', 5: 'High'}
CLASS_ORDER = ['PI', 'NRTI', 'NNRTI', 'INSTI']
AA3 = dict(Ala='A', Arg='R', Asn='N', Asp='D', Cys='C', Gln='Q', Glu='E', Gly='G', His='H', Ile='I', Leu='L', Lys='K',
           Met='M', Phe='F', Pro='P', Ser='S', Thr='T', Trp='W', Tyr='Y', Val='V', Ter='*')
DRUG_GENE = {'PR': 'PR', 'RT': 'RT', 'IN': 'IN', 'protease': 'PR', 'reverse_transcriptase': 'RT', 'integrase': 'IN'}


# ══════════════════════════════════════════════════════════════════ helpers
def num(s):
    """'1,314.0' -> 1314.0; None on failure."""
    try:
        return float(str(s).replace(',', '').strip())
    except (TypeError, ValueError):
        return None


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith('>'):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name:
                seqs[name].append(line)
    return {k: ''.join(v) for k, v in seqs.items()}


def merge(iv):
    iv = sorted(iv)
    out = [list(iv[0])] if iv else []
    for a, b in iv[1:]:
        if a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def union_len(iv):
    return sum(b - a + 1 for a, b in merge(iv))


def contig_key(name):
    m = re.search(r'(\d+)$', name)
    return (int(m.group(1)) if m else 0, name)


# ══════════════════════════════════════════════════════════════════ collect: run level
def run_info(outdir: Path) -> dict:
    mi_path = outdir / L.RUN_MANIFEST_INPUTS
    mi = json.loads(mi_path.read_text()) if mi_path.exists() else {}
    man_path = outdir / L.RUN_MANIFEST
    man = json.loads(man_path.read_text()) if man_path.exists() else {}
    producer = man.get('producer', {})
    settings = mi.get('settings')
    source = 'manifest_inputs' if settings else 'not_recorded'
    if not settings:
        settings = {}
        log = outdir / '.nextflow.log'
        if log.exists():   # runs made before 0.2.0: best effort from the launch command
            cmd = next((l for l in open(log, errors='replace') if 'nextflow run' in l), '')
            m = re.search(r'--medaka_model (\S+)', cmd)
            if m:
                settings['medaka_model'] = m.group(1)
            if 'flye_nometa' in cmd or '--flye_mode isolate' in cmd:
                settings['flye_mode'] = 'isolate'
            source = 'nextflow_log' if settings else source
    versions = []
    vf = outdir / L.RUN_SOFTWARE_VERSIONS
    if vf.exists():
        proc = None
        for line in open(vf):
            if not line.strip():
                continue
            if not line.startswith(' ') and line.rstrip().endswith(':'):
                proc = line.strip()[:-1].strip('"')
            elif ':' in line:
                tool, ver = line.strip().split(':', 1)
                versions.append(dict(process=proc, tool=tool.strip(), version=ver.strip().strip('"')))
    return dict(
        name=outdir.resolve().name,
        run_id=mi.get('run_id') or producer.get('run_id'),
        producer=dict(name=mi.get('producer_name') or producer.get('name'),
                      version=mi.get('producer_version') or producer.get('version')),
        organism=mi.get('organism') or man.get('organism') or {},
        references=mi.get('references') or man.get('references') or [],
        settings=settings, settings_source=source, tool_versions=versions,
        has_manifest=man_path.exists())


# ══════════════════════════════════════════════════════════════════ collect: per sample
def read_qc(sd: Path):
    p = L.nanostat_file(sd)
    if not p.exists():
        return None
    kv, q = {}, {}
    for line in open(p):
        if line.startswith('>Q') and ':' in line:
            k, v = line.split(':', 1)
            q[k.strip()] = v.strip()
        elif ':' in line and not line.startswith((' ', 'Top', 'Number, percentage')) and line.split(':', 1)[1].strip():
            k, v = line.split(':', 1)
            if not k.strip().isdigit():
                kv[k.strip()] = v.strip().split('\t')[0]
    g = lambda k: num(kv.get(k))
    return dict(reads=g('Number of reads'), bases=g('Total bases'), mean_length=g('Mean read length'),
                median_length=g('Median read length'), length_sd=g('STDEV read length'), n50=g('Read length N50'),
                mean_q=g('Mean read quality'), median_q=g('Median read quality'),
                q_cutoffs=[dict(cutoff=k, value=v) for k, v in q.items()])


def kraken2(sd: Path, top=10):
    p = L.kraken2_report(sd)
    if p is None or p.stat().st_size == 0:
        return None
    unclassified = classified = 0.0
    taxa = []
    for line in open(p):
        f = line.rstrip('\n').split('\t')
        if len(f) < 6:
            continue
        pct, clade, rank, taxid, name = num(f[0]), int(f[1]), f[3].strip(), f[4].strip(), f[5].strip()
        if rank == 'U':
            unclassified = pct or 0.0
        elif rank == 'R':
            classified = pct or 0.0
        if rank in ('S', 'G'):
            taxa.append(dict(rank=rank, taxid=taxid, name=name, pct=pct, reads=clade))
    taxa.sort(key=lambda t: -t['reads'])
    return dict(classified_pct=classified, unclassified_pct=unclassified,
                top_species=[t for t in taxa if t['rank'] == 'S'][:top],
                top_genera=[t for t in taxa if t['rank'] == 'G'][:top])


def mapping_qc(sd: Path, settings: dict):
    p = sd / L.QUALIMAP_RESULTS
    if not p.exists():
        return None
    out, cov, contigs, in_contigs = {}, [], [], False
    pats = (('ref_bp', r'number of bases = ([\d,]+)'), ('mapped_reads', r'number of mapped reads = ([\d,]+)'),
            ('mapped_pct', r'number of mapped reads = [\d,]+ \(([\d.]+)%\)'), ('mean_cov', r'mean coverageData = ([\d,.]+)X'),
            ('sd_cov', r'std coverageData = ([\d,.]+)X'), ('mean_mapq', r'mean mapping quality = ([\d.]+)'),
            ('error_rate', r'general error rate = ([\d.]+)'))
    for line in open(p):
        line = line.strip()
        for key, pat in pats:
            m = re.match(pat, line)
            if m and key not in out:
                out[key] = num(m.group(1))
        m = re.match(r'There is a ([\d.]+)% of reference with a coverageData >= (\d+)X', line)
        if m:
            cov.append(dict(depth=int(m.group(2)), pct=num(m.group(1))))
        if line.startswith('>' * 7):
            in_contigs = 'Coverage per contig' in line
        elif in_contigs and line:
            contigs.append(line.split('\t')[0])
    ref = settings.get('mapping_reference')
    # file name from the recorded settings; else the sequence name(s) Qualimap reports
    out.update(reference=Path(ref).name if ref else (', '.join(contigs) or None), coverage=cov,
               cv=(out['sd_cov'] / out['mean_cov']) if out.get('sd_cov') is not None and out.get('mean_cov') else None,
               pct_ge1x=next((c['pct'] for c in cov if c['depth'] == 1), None))
    return out


def assembly_qc(sd: Path):
    p = sd / L.QUAST_REPORT
    if not p.exists():
        return None
    kv = dict(l.rstrip('\n').split('\t')[:2] for l in open(p) if '\t' in l)
    g = lambda k: num(kv.get(k))
    return dict(contigs=g('# contigs'), total_length=g('Total length'), largest=g('Largest contig'), n50=g('N50'),
                l50=g('L50'), aun=g('auN'), gc_pct=g('GC (%)'))


def flye_info(p: Path) -> dict:
    out = {}
    if p.exists():
        for line in open(p):
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            out[f[0]] = dict(length=int(f[1]), depth=int(f[2]), circular=f[3] == 'Y', repeat=f[4] == 'Y',
                             graph_path=f[7] if len(f) > 7 else '')
    return out


def blast_json(p: Path, n=3) -> dict:
    """BLAST JSON (outfmt 15) -> {query: [hit]}; identity/coverage over all HSPs of a subject."""
    out = {}
    for rep in json.loads(p.read_text()).get('BlastOutput2', []):
        s = rep['report']['results']['search']
        hits = []
        for h in s.get('hits', [])[:n]:
            ds, hs = h['description'][0], h['hsps']
            al, idt = sum(x['align_len'] for x in hs), sum(x['identity'] for x in hs)
            qc = union_len([(min(x['query_from'], x['query_to']), max(x['query_from'], x['query_to'])) for x in hs])
            hits.append(dict(accession=ds.get('accession', ''), title=ds.get('title', ''), sciname=ds.get('sciname', ''),
                             pct_identity=100 * idt / al if al else None, align_len=al,
                             query_cov=100 * qc / s['query_len'] if s.get('query_len') else None,
                             evalue=hs[0]['evalue'], bits=hs[0]['bit_score'], hsps=len(hs)))
        out[s.get('query_title', '')] = hits
    return out


def hxb2_location(fa: Path, hxb2: Path | None, blastn: str | None) -> dict:
    """Per record: collinear dc-megablast HSPs vs HXB2 -> strand, start, end, covered bp, blocks."""
    if not (hxb2 and blastn and fa.exists() and fa.stat().st_size):
        return {}
    res = subprocess.run([blastn, '-task', 'dc-megablast', '-query', str(fa), '-subject', str(hxb2), '-evalue', '1e-10',
                          '-outfmt', '6 qseqid qstart qend sstart send bitscore'],
                         capture_output=True, text=True, check=True).stdout
    hsps = collections.defaultdict(list)
    for line in res.splitlines():
        q, qs, qe, ss, se, b = line.split('\t')
        hsps[q].append((int(qs), int(qe), int(ss), int(se), float(b)))
    out = {}
    for q, H in hsps.items():
        best = max(H, key=lambda h: h[4])
        plus = best[3] > best[2]
        off = lambda h: (h[2] - h[0]) if plus else (h[2] + h[0])
        keep = [h for h in H if (h[3] > h[2]) == plus and abs(off(h) - off(best)) < 700]
        blocks = merge([(min(h[2], h[3]), max(h[2], h[3])) for h in keep])
        out[q] = dict(strand='+' if plus else '-', start=blocks[0][0], end=max(b for _, b in blocks),
                      covered=union_len(blocks), blocks=blocks)
    return out


def sierrapy(p: Path | None):
    if p is None:
        return None
    out = []
    for x in json.loads(p.read_text()):
        if not x.get('alignedGeneSequences'):
            continue
        genes = [dict(gene=g['gene']['name'], first_aa=g['firstAA'], last_aa=g['lastAA'],
                      mutations=[dict(text=m['text'], sdrm=bool(m.get('isSDRM')), apobec=bool(m.get('isApobecMutation')),
                                      unusual=bool(m.get('isUnusual'))) for m in g['mutations']])
                 for g in x['alignedGeneSequences']]
        drugs, drms = [], {m['text'] for g in x['alignedGeneSequences'] for m in g.get('SDRMs', [])}
        for dr in x.get('drugResistance', []):
            for ds in dr['drugScores']:
                partial = [dict(mutations=[m['text'] for m in ps['mutations']], score=ps['score'])
                           for ps in ds.get('partialScores', [])]
                drugs.append(dict(drug_class=ds['drugClass']['name'] if 'drugClass' in ds else dr['gene']['name'],
                                  drug=ds['drug']['displayAbbr'], score=ds['score'], level=ds['level'],
                                  text=ds['text'], partial=partial))
                if ds['score'] >= 15:
                    drms |= {m for ps in partial for m in ps['mutations']}
        out.append(dict(contig=x['inputSequence']['header'], subtype=x.get('subtypeText', ''), genes=genes,
                        drugs=drugs, drms=sorted(drms)))
    return out


def short_p(p):
    m = re.match(r'p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|fs|del|dup|\*|\?)(.*)', p)
    if not m:
        return p.replace('p.', '')
    a, n, b, rest = m.groups()
    return f"{AA3.get(a, a)}{n}{AA3.get(b, b)}{rest}"


def variants(sd: Path, notes: list) -> list:
    out = []
    for ref, vcf in L.variant_vcfs(sd).items():
        opener = gzip.open if vcf.suffix == '.gz' else open
        accs, rows, names = [], [], set()
        with opener(vcf, 'rt') as fh:
            for line in fh:
                if line.startswith('##contig=<ID='):
                    accs.append(re.match(r'##contig=<ID=([^,>]+)', line).group(1))
                if line.startswith('#'):
                    continue
                f = line.rstrip('\n').split('\t')
                pos, r, a, qual, flt, info = int(f[1]), f[3], f[4], num(f[5]), f[6], f[7]
                kv = dict(x.split('=', 1) for x in info.split(';') if '=' in x)
                sr = [int(x) for x in kv.get('SR', '').split(',') if x.isdigit()]
                af = sum(sr[2:]) / sum(sr) if len(sr) >= 4 and sum(sr) else None
                dp = int(kv['DP']) if kv.get('DP', '').isdigit() else None
                eff = []
                for e in kv.get('ANN', '').split(','):
                    x = e.split('|')
                    if len(x) > 6:
                        names.add(x[3] if ref == 'HXB2' else x[6])
                    if len(x) > 10 and x[2] in ('HIGH', 'MODERATE'):
                        eff.append(dict(effect=x[1], impact=x[2], gene=x[3], feature=x[6], hgvs_c=x[9], hgvs_p=x[10]))
                rows.append(dict(pos=pos, ref=r, alt=a, qual=qual, filter=flt, dp=dp, af=af,
                                 type='SNP' if len(r) == len(a) == 1 else 'indel', effects=eff))
        if names and not names & set(DRUG_GENE):
            notes.append(f'{sd.name}: the SnpEff database used for {ref} has no PR, RT or IN genes, so mutations in them '
                         f'are not listed for {ref} ("none" in that table does not mean that there are none).')
        local = collections.defaultdict(list)
        ann = []
        for x in rows:
            for e in x['effects']:
                key = e['gene'] if ref == 'HXB2' else e['feature']
                if key in DRUG_GENE and e['hgvs_p']:
                    local[DRUG_GENE[key]].append(short_p(e['hgvs_p']))
                ann.append(dict(pos=x['pos'], change=f"{x['ref']}>{x['alt']}", qual=x['qual'], filter=x['filter'],
                                dp=x['dp'], alt_fraction=x['af'], gene=e['gene'], feature=e['feature'],
                                effect=e['effect'], hgvs_c=e['hgvs_c'], hgvs_p=short_p(e['hgvs_p'])))
        dps = [x['dp'] for x in rows if x['dp'] is not None]
        qls = [x['qual'] for x in rows if x['qual'] is not None]
        out.append(dict(reference=ref, accessions=accs, records=len(rows), snps=sum(x['type'] == 'SNP' for x in rows),
                        indels=sum(x['type'] != 'SNP' for x in rows), passed=sum(x['filter'] == 'PASS' for x in rows),
                        median_dp=statistics.median(dps) if dps else None,
                        median_qual=statistics.median(qls) if qls else None,
                        protein_changing=sum(bool(x['effects']) for x in rows),
                        local_mutations={g: list(dict.fromkeys(local.get(g, []))) for g in ('PR', 'RT', 'IN')},
                        annotations=ann))
    return out


def assembly_graph(sd: Path, gfa: Path, info_path: Path, spans: dict, out_assets: Path | None, bandage: str | None):
    """Flye assembly_graph.gfa: nodes/links, contig colours, contigs sharing HXB2 region, optional Bandage PNG.
    spans: {flye contig name: (hxb2_start, hxb2_end)} from Flye's assembly.fasta."""
    info = flye_info(info_path)
    if not gfa.exists() or not info:
        return None
    names = sorted(info, key=contig_key)
    colour = {c: PAL[i % len(PAL)] for i, c in enumerate(names)}
    edge_col = {}
    for c in names:
        for tok in info[c]['graph_path'].split(','):
            if tok.strip().lstrip('-').isdigit():
                edge_col[f'edge_{abs(int(tok))}'] = colour[c]
    nodes, links = 0, set()
    for line in open(gfa):
        f = line.split('\t')
        if f[0] == 'S':
            nodes += 1
        elif f[0] == 'L' and f[1] != f[3]:
            links.add(frozenset((f[1], f[3])))
    pairs = []
    sp = [(c, *spans[c]) for c in names if c in spans]
    for i in range(len(sp)):
        for j in range(i + 1, len(sp)):
            ov = min(sp[i][2], sp[j][2]) - max(sp[i][1], sp[j][1])
            if ov >= ALT_MIN:
                pairs.append(dict(a=sp[i][0], b=sp[j][0], shared_bp=ov))
    image = None
    if bandage and out_assets is not None:
        (out_assets / 'graphs').mkdir(parents=True, exist_ok=True)
        png, csv = out_assets / 'graphs' / f'{sd.name}.png', out_assets / 'graphs' / f'{sd.name}.colours.csv'
        csv.write_text('Name,Color\n' + ''.join(f'{e},{c}\n' for e, c in edge_col.items()))
        try:
            subprocess.run([bandage, 'image', str(gfa), str(png), '--width', '900', '--color', str(csv)], check=True,
                           capture_output=True, env={**os.environ, 'QT_QPA_PLATFORM': 'offscreen'})
            image = f'assets/graphs/{sd.name}.png'
        except (OSError, subprocess.CalledProcessError) as e:
            print(f'[virowatch_report] {sd.name}: Bandage failed ({e}); graph image left out', file=sys.stderr)
        csv.unlink(missing_ok=True)
    return dict(nodes=nodes, links=len(links), image=image, alt_pairs=pairs,
                alternative_path=bool(pairs) or bool(links),
                contigs=[dict(name=c, length=info[c]['length'], depth=info[c]['depth'], circular=info[c]['circular'],
                              repeat=info[c]['repeat'], colour=colour[c],
                              hxb2=list(spans[c]) if c in spans else None) for c in names])


def guarded(notes, sid, what, fn, *a, default=None):
    """Run one section's parser; an unreadable or empty input leaves that section out with a note."""
    try:
        return fn(*a)
    except Exception as e:  # noqa: BLE001  (one bad file must not stop the whole report)
        notes.append(f'{sid}: {what} not read ({type(e).__name__}: {str(e)[:120]})')
        print(f'[virowatch_report] {notes[-1]}', file=sys.stderr)
        return default


def collect_sample(sd: Path, run: dict, hiv: bool, hxb2, blastn, bandage, out_assets, notes, groups=None) -> dict:
    sid = sd.name
    # The consensus the id went on with: MetaFlye's where the fallback ran, else the isolate one
    cons = L.consensus_files(sd)
    fa = (cons['renamed'] or cons['fasta']) if cons else sd / L.CONSENSUS_RENAMED
    seqs = guarded(notes, sid, 'consensus FASTA', read_fasta, fa, default={}) if fa.exists() and fa.stat().st_size else {}
    meta_fb = bool(cons and cons['meta_fallback'])
    info_path = cons['info'] if cons else sd / L.FLYE_INFO
    finfo = guarded(notes, sid, 'Flye assembly_info.txt', flye_info, info_path, default={}) if info_path.exists() else {}
    blast = {}
    for p in L.blast_jsons(sd):
        if p.stat().st_size:
            blast[L.blast_db_name(p.name)] = guarded(notes, sid, f'BLAST {p.name}', blast_json, p, default={})
    # --skip_sierrapy: no drug resistance and no SierraPy subtype, even if an earlier run left a file
    skipped = hiv and L.sierrapy_skipped(run['settings'])
    sier = guarded(notes, sid, 'SierraPy JSON', sierrapy, L.sierrapy_json(sd)) if hiv and not skipped else None
    dr_status = ('not_applicable' if not hiv else 'skipped' if skipped
                 else 'reported' if sier is not None else 'not_available')
    sub = {s['contig']: s['subtype'] for s in (sier or [])}
    loc = guarded(notes, sid, 'HXB2 placement (blastn)', hxb2_location, fa, hxb2, blastn, default={}) if hiv and seqs else {}
    contigs = []
    for name in sorted(seqs, key=contig_key):
        fl = finfo.get(name.replace(f'{sid}_', '', 1), {})
        contigs.append(dict(name=name, length=len(seqs[name]), flye_depth=fl.get('depth'), circular=fl.get('circular'),
                            repeat=fl.get('repeat'), hxb2=loc.get(name),
                            blast={db: hits.get(name, []) for db, hits in blast.items()},
                            subtype=sub.get(name)))
    # Flye's own contigs (all, before ViroWatch's filters) on HXB2: graph colours + map row
    flye_fa = cons['flye_fasta'] if cons else sd / L.FLYE_FASTA
    floc = guarded(notes, sid, 'Flye HXB2 placement (blastn)', hxb2_location, flye_fa, hxb2, blastn,
                   default={}) if hiv and flye_fa.exists() else {}
    gfa = cons['graph'] if cons else sd / L.FLYE_GRAPH
    graph = guarded(notes, sid, 'Flye assembly graph', assembly_graph, sd, gfa, info_path,
                    {c: (v['start'], v['end']) for c, v in floc.items()}, out_assets, bandage) \
        if gfa.exists() and info_path.exists() else None
    hxmap = None
    if hiv and (loc or floc):
        rows = []
        if graph:
            segs = [dict(start=c['hxb2'][0], end=c['hxb2'][1], cls='meta' if meta_fb else 'ctg', colour=c['colour'],
                         tip=f"{c['name']}: {c['length']:,} bp, Flye depth {c['depth']:,}, HXB2 {c['hxb2'][0]:,}–{c['hxb2'][1]:,}")
                    for c in graph['contigs'] if c['hxb2']]
            rows.append(dict(label='MetaFlye assembly' if meta_fb else 'Flye assembly',
                             sublabel=f"{len(graph['contigs'])} contigs (all)", segments=segs))
        segs = [dict(start=a, end=b, cls='gen', colour=None,
                     tip=f"{c['name']}: {c['length']:,} bp, HXB2 {c['hxb2']['start']:,}–{c['hxb2']['end']:,}")
                for c in contigs if c['hxb2'] for a, b in c['hxb2']['blocks']]
        rows.append(dict(label='Medaka consensus', sublabel=f'{len(contigs)} contigs (reported)', segments=segs))
        hxmap = dict(reference='K03455.1 (HXB2)', length=HXB2_LEN, rows=rows)
    rq = guarded(notes, sid, 'NanoStat summary', read_qc, sd)
    mq = guarded(notes, sid, 'Qualimap results', mapping_qc, sd, run['settings'])
    vs = guarded(notes, sid, 'medaka/SnpEff VCF', variants, sd, notes, default=[])
    # no_output only when nothing at all came out: read QC, mapping QC or variants
    # mean the sample ran, even when its assembly failed.
    ran = (sd / L.FLYE_DIR).exists() or rq or mq or vs
    status = 'assembled' if contigs else ('no_assembly' if ran else 'no_output')
    g = (groups or {}).get(sid) or {}
    extra = dict(consensus_source=('metaflye' if meta_fb else 'flye') if cons else None)
    if g.get('fragment'):
        extra.update(fragment=g['fragment'], sample_group=g['sample'])
    return dict(sample_id=sid, status=status, **extra, read_qc=rq, kraken2=guarded(notes, sid, 'Kraken2 report', kraken2, sd),
                mapping_qc=mq,
                assembly_qc=guarded(notes, sid, 'QUAST report', assembly_qc, sd), contigs=contigs,
                assembly_graph=graph, hxb2_map=hxmap, drug_resistance=sier, drug_resistance_status=dr_status,
                variants=vs)


def collect_genome(gd: Path, run: dict, hiv: bool, hxb2, blastn, notes) -> dict:
    """A two-fragment sample's genome level (06_fragment_join/): verdict, fragments, genome,
    and the drug resistance of the genome (joined) or of the drm fragment (not joined)."""
    S = gd.name
    j = L.join_json(gd) or {}
    fj = gd / L.FRAGMENT_JOIN
    frags = []
    for f in j.get('fragments', []):
        fa = fj / f"{S}_{f['fragment']}.fa"
        loc = (guarded(notes, S, f"{f['fragment']} HXB2 placement (blastn)", hxb2_location, fa, hxb2, blastn, default={})
               if hiv and fa.exists() else {})
        frags.append(dict(fragment=f['fragment'], sample_id=f"{S}_{f['fragment']}", source=f.get('source'),
                          contig=f.get('contig'), length=f.get('length'), reads=f.get('reads'),
                          hxb2=loc.get(f"{S}_{f['fragment']}")))
    ov = j.get('overlap')
    by = {f['fragment']: f for f in frags}
    names = [f['fragment'] for f in frags]
    up, down = (names + [None, None])[:2]
    overlap = None
    if ov:
        overlap = dict(verdict=ov.get('verdict'), bp=ov.get('bp'), identity=ov.get('identity'),
                       fixed=ov.get('fixed'), shared=ov.get('shared'), one_sided=ov.get('one_sided'),
                       indel_disc=ov.get('indel_disc'), low_depth=ov.get('low_depth'),
                       window_bp=ov.get('window_bp'), primers=ov.get('primers'),
                       junction=[ov['junction_up'], ov['junction_down'] + 1] if ov.get('junction_up') is not None else None,
                       reads_f1=(by.get(up) or {}).get('reads'), reads_f2=(by.get(down) or {}).get('reads'),
                       depth_f1=ov.get('depth_up'), depth_f2=ov.get('depth_down'),
                       cross_f1=ov.get('cross_up'), cross_f2=ov.get('cross_down'),
                       at_fragment_ends=ov.get('at_fragment_ends'))
    genome = None
    gfa = L.genome_fasta(gd)
    if j.get('status') == 'joined' and gfa.exists() and gfa.stat().st_size:
        seqs = guarded(notes, S, 'genome FASTA', read_fasta, gfa, default={})
        loc = guarded(notes, S, 'genome HXB2 placement (blastn)', hxb2_location, gfa, hxb2, blastn, default={}) if hiv else {}
        name = next(iter(seqs), None)
        if name:
            blast = {}
            for p in L.genome_blast_jsons(gd):
                if p.stat().st_size:
                    blast[L.blast_db_name(p.name)] = guarded(notes, S, f'BLAST {p.name}', blast_json, p, default={}).get(name, [])
            genome = dict(name=name, length=len(seqs[name]), hxb2=loc.get(name), blast=blast)
    skipped = hiv and L.sierrapy_skipped(run['settings'])
    res = guarded(notes, S, 'genome SierraPy JSON', sierrapy, L.genome_sierrapy_json(gd)) if hiv and not skipped else None
    dr_status = ('not_applicable' if not hiv else 'skipped' if skipped
                 else 'reported' if res is not None else 'not_available')
    hxmap = None
    if hiv and (genome and genome['hxb2'] or any(f['hxb2'] for f in frags)):
        disc = j.get('status') == 'not_joined_discordant'
        rows = [dict(label='Fragments', sublabel=f"{sum(f['source'] != 'missing' for f in frags)} of {len(names)}",
                     segments=[dict(start=a, end=b, cls='disc' if disc else 'ctg', colour=None,
                                    tip=f"{f['fragment']} ({f['source']}): {f['length']:,} bp, HXB2 {f['hxb2']['start']:,}–{f['hxb2']['end']:,}")
                               for f in frags if f['hxb2'] for a, b in f['hxb2']['blocks']])]
        if genome and genome['hxb2']:
            rows.append(dict(label='Genome', sublabel=f"{genome['length']:,} bp",
                             segments=[dict(start=a, end=b, cls='gen', colour=None,
                                            tip=f"{genome['name']}: {genome['length']:,} bp, HXB2 {genome['hxb2']['start']:,}–{genome['hxb2']['end']:,}")
                                       for a, b in genome['hxb2']['blocks']]))
        hxmap = dict(reference='K03455.1 (HXB2)', length=HXB2_LEN, rows=rows)
    return dict(sample=S, scheme=j.get('scheme'), status=j.get('status') or 'missing_fragment',
                fragments=frags, overlap=overlap, genome=genome, hxb2_map=hxmap,
                resistance=res, resistance_source=j.get('resistance_source'), drug_resistance_status=dr_status)


def collect(outdir: Path, out: Path, hxb2, blastn, bandage) -> dict:
    run = run_info(outdir)
    taxid = str((run['organism'] or {}).get('taxid') or '')
    hiv = taxid in ('', HIV1_TAXID)
    notes = []
    if hiv and not blastn:
        notes.append('blastn not found: contigs are not placed on HXB2 (no HXB2 map, no HXB2 spans).')
    if hiv and blastn and not hxb2:
        notes.append('No HXB2 FASTA given: contigs are not placed on HXB2.')
    if not bandage:
        notes.append('Bandage not found: assembly graphs are summarised without images.')
    if hiv and L.sierrapy_skipped(run['settings']):
        notes.append('Drug resistance (SierraPy) was skipped for this run (--skip_sierrapy): no resistance '
                     'results or SierraPy subtypes are shown. This is not a finding of no resistance.')
    if run['settings_source'] != 'manifest_inputs':
        notes.append('Run settings were not recorded by the pipeline (run made before ViroWatch 0.2.0); '
                     + ('values shown come from the launch command in .nextflow.log.' if run['settings'] else 'none shown.'))
    groups = L.sample_groups(outdir)
    dirs = L.sample_dirs(outdir)
    samples = [collect_sample(sd, run, hiv, hxb2, blastn, bandage, out / 'assets', notes, groups)
               for sd in dirs if not L.is_group_dir(sd)]
    genomes = [collect_genome(gd, run, hiv, hxb2, blastn, notes) for gd in dirs if L.is_group_dir(gd)]
    return dict(schema_version=SCHEMA_VERSION, generator=dict(name=GENERATOR, schema_version=SCHEMA_VERSION),
                generated=dt.datetime.now().astimezone().isoformat(timespec='seconds'),
                organism_sections='hiv1' if hiv else 'generic', run=run, notes=notes, samples=samples,
                genomes=genomes)


# ══════════════════════════════════════════════════════════════════ render: primitives
esc = html.escape

CSS = """
:root{--bg:#fbfbf9;--fg:#1d1f21;--mut:#6b6f76;--line:#e3e3de;--card:#fff;--head:#f2f2ee;--acc:#2f5d8a;
--g:#cfd3da;--gt:#2b2f36;--band:#f5f5f1;--c1:#3b78b4;--c2:#d0802a;--cg:#2e8b57;--cx:#b8443b;--cm:#8a6fb8;
--good:#2e7d4f;--goodbg:#e4f2e9;--warn:#9a6400;--warnbg:#fbf0d9;--bad:#a8322b;--badbg:#f9e3e1;--nbg:#ecedf0}
@media (prefers-color-scheme:dark){:root:not([data-theme=light]){--bg:#17191c;--fg:#e6e6e3;--mut:#9aa0a8;--line:#2e3136;
--card:#1e2125;--head:#25282d;--acc:#8cb8e6;--g:#3a3f47;--gt:#e6e6e3;--band:#1b1e22;--c1:#6aa3dc;--c2:#e09a4f;--cg:#57b37f;
--cx:#e0716a;--cm:#a991d6;--good:#7fd1a0;--goodbg:#1f3a2a;--warn:#f0c068;--warnbg:#3b3018;--bad:#f2928b;--badbg:#45231f;--nbg:#2a2d33}}
*{box-sizing:border-box}body{margin:0;background:var(--bg);color:var(--fg);font:14px/1.5 system-ui,-apple-system,"Segoe UI",sans-serif}
header{position:sticky;top:0;z-index:5;background:var(--bg);border-bottom:1px solid var(--line)}
nav{max-width:1200px;margin:auto;padding:10px 16px;display:flex;gap:4px;flex-wrap:wrap;align-items:center}
nav b{margin-right:12px}nav a{color:var(--mut);text-decoration:none;padding:4px 10px;border-radius:6px}
nav a:hover{background:var(--head)}nav a.on{color:var(--fg);background:var(--head);font-weight:600}
main{max-width:1200px;margin:auto;padding:16px 16px 60px}h1{font-size:24px;margin:12px 0 4px}
h2{font-size:18px;margin:34px 0 8px;padding-top:6px}h3{font-size:15px;margin:22px 0 6px}h4{font-size:14px;margin:18px 0 4px}
p.lead{color:var(--mut);margin:0 0 16px;max-width:900px}.note{color:var(--mut);font-size:12.5px;max-width:960px}
.cards{display:grid;grid-template-columns:repeat(auto-fit,minmax(170px,1fr));gap:10px;margin:14px 0}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;padding:12px 14px}
.card .v{font-size:24px;font-weight:650}.card .k{color:var(--mut);font-size:12.5px}
.tw{overflow-x:auto;border:1px solid var(--line);border-radius:10px;background:var(--card);margin:8px 0}
table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:6px 10px;text-align:left;border-bottom:1px solid var(--line);vertical-align:top}
th{background:var(--head);font-weight:600;position:sticky;top:0;white-space:nowrap}tr:last-child td{border-bottom:0}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}.muted{color:var(--mut)}
.pill{display:inline-block;padding:1px 8px;border-radius:99px;font-size:12px;white-space:nowrap;background:var(--nbg)}
.pill.good{background:var(--goodbg);color:var(--good)}.pill.warn{background:var(--warnbg);color:var(--warn)}
.pill.bad{background:var(--badbg);color:var(--bad)}.res.bad{color:var(--bad);font-weight:600}.res.warn{color:var(--warn);font-weight:600}
.gmap{width:100%;height:auto;display:block;background:var(--card);border:1px solid var(--line);border-radius:10px;margin:8px 0}
.gene{fill:var(--g)}.gl{fill:var(--gt);font-size:10px;text-anchor:middle}.tick{stroke:var(--line)}.tl{fill:var(--mut);font-size:10px;text-anchor:middle}
.band{fill:var(--band)}.rl{fill:var(--fg);font-size:12px;font-weight:600}.rs{fill:var(--mut);font-weight:400;font-size:11px}
.seg.gen,.sw.gen{fill:var(--cg);background:var(--cg)}.seg.ctg,.sw.ctg{fill:var(--c1);background:var(--c1)}
.seg.meta,.sw.meta{fill:var(--cm);background:var(--cm)}.seg.disc,.sw.disc{fill:var(--cx);background:var(--cx)}
.legend{display:flex;gap:16px;flex-wrap:wrap;font-size:12.5px;color:var(--mut)}.legend i{display:inline-block;width:14px;height:10px;border-radius:2px;margin-right:6px;vertical-align:middle}
figure{margin:10px 0;background:var(--card);border:1px solid var(--line);border-radius:10px;padding:10px}
figure img{width:100%;height:auto;display:block;background:#fff;border-radius:6px}figcaption{color:var(--mut);font-size:12.5px;margin-top:6px}
details{margin:4px 0}summary{cursor:pointer;color:var(--acc)}a{color:var(--acc)}
.toc{display:flex;gap:8px;flex-wrap:wrap;margin:8px 0 0}.toc a{font-size:13px;padding:2px 10px;border:1px solid var(--line);border-radius:99px;text-decoration:none}
td i.sw{display:inline-block;width:12px;height:12px;border-radius:2px;margin-right:6px;vertical-align:middle}
code{font-size:12px;overflow-wrap:anywhere}
"""


def fmt(n, d=0):
    if n is None:
        return '–'
    try:
        return f'{float(n):,.{d}f}'
    except (TypeError, ValueError):
        return esc(str(n))


def table(head, rows, num=()):
    h = ''.join(f'<th{" class=n" if i in num else ""}>{c}</th>' for i, c in enumerate(head))
    b = ''.join('<tr>' + ''.join(f'<td{" class=n" if i in num else ""}>{c}</td>' for i, c in enumerate(r)) + '</tr>'
                for r in rows)
    return f'<div class="tw"><table><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


def kv_table(rows):
    return table(['', ''], [[f'<b>{esc(k)}</b>', v] for k, v in rows])


def pill(text, kind=''):
    return f'<span class="pill {kind}">{esc(text)}</span>'


def muted(t):
    return f'<span class="muted">{esc(t)}</span>'


def legend(items):
    return '<div class="legend">' + ''.join(f'<span><i class="sw {c}"></i>{esc(t)}</span>' for c, t in items) + '</div>'


def res_cell(level, text):
    if level <= 1:
        return muted(text)
    kind = 'bad' if level >= 5 else 'warn' if level >= 3 else ''
    return f'<span class="res {kind}">{esc(text)}</span>'


def lanes(segs):
    ends, out = [], []
    for sg in sorted(segs, key=lambda t: t['start']):
        for i, e in enumerate(ends):
            if sg['start'] > e + 30:
                ends[i] = sg['end']; out.append((i, sg)); break
        else:
            ends.append(sg['end']); out.append((len(ends) - 1, sg))
    return out, max(1, len(ends))


def genome_map(m, label_w=170):
    W, gx = 980, label_w
    sx = lambda p: gx + (W - gx - 10) * (p / m['length'])
    rh, lh, top = 22, 12, 74
    packed = [lanes(r['segments']) for r in m['rows']]
    hs = [max(rh, 10 + lh * n) for _, n in packed]
    H = top + sum(hs) + 30
    s = [f'<svg class="gmap" viewBox="0 0 {W} {H}" role="img" aria-label="Contigs on HXB2 coordinates">']
    for name, a, b, r in GENES:
        y = 6 + (r - 1) * 18
        s.append(f'<rect class="gene" x="{sx(a):.1f}" y="{y}" width="{sx(b) - sx(a):.1f}" height="15" rx="2">'
                 f'<title>{esc(name)} {a}–{b}</title></rect>')
        if b - a > 240:
            s.append(f'<text class="gl" x="{(sx(a) + sx(b)) / 2:.1f}" y="{y + 11.5}">{esc(name)}</text>')
    for t in range(0, m['length'] + 1, 1000):
        s.append(f'<line class="tick" x1="{sx(t):.1f}" x2="{sx(t):.1f}" y1="{top - 10}" y2="{top + sum(hs)}"/>'
                 f'<text class="tl" x="{sx(t):.1f}" y="{top + sum(hs) + 16}">{t:,}</text>')
    y = top
    for i, (row, (pk, n), h) in enumerate(zip(m['rows'], packed, hs)):
        if i % 2 == 0:
            s.append(f'<rect class="band" x="0" y="{y}" width="{W}" height="{h}"/>')
        s.append(f'<text class="rl" x="6" y="{y + 15}">{esc(row["label"])}<tspan class="rs"> {esc(row["sublabel"])}</tspan></text>')
        sh = rh - 10 if n == 1 else lh - 3
        for ln, sg in pk:
            st = f' style="fill:{sg["colour"]}"' if sg.get('colour') else ''
            s.append(f'<rect class="seg {sg["cls"]}"{st} x="{sx(sg["start"]):.1f}" y="{y + 5 + ln * lh}" '
                     f'width="{max(sx(sg["end"]) - sx(sg["start"]), 1.5):.1f}" height="{sh}" rx="3"><title>{esc(sg["tip"])}</title></rect>')
        y += h
    s.append('</svg>')
    return ''.join(s)


def page(path: Path, title, lead, body, prefix='', toc=()):
    t = '<div class="toc">' + ''.join(f'<a href="#{i}">{esc(n)}</a>' for i, n in toc) + '</div>' if toc else ''
    doc = f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{esc(title)}</title><style>{CSS}</style></head><body>
<header><nav><b>ViroWatch run report</b><a href="{prefix}index.html">Overview</a></nav></header>
<main><h1>{esc(title)}</h1><p class="lead">{lead}</p>{t}{body}
<p class="note" style="margin-top:40px">Generated by bin/virowatch_report.py (report schema {SCHEMA_VERSION}) · sample IDs only, no patient data.</p></main></body></html>"""
    path.write_text(doc)


# ══════════════════════════════════════════════════════════════════ render: components
def r_run(run, notes):
    s = run['settings']
    rows = [('Run folder', f'<code>{esc(run["name"])}</code>'),
            ('Pipeline', esc(f"{run['producer'].get('name') or '–'} {run['producer'].get('version') or ''}")),
            ('Nextflow run ID', f'<code>{esc(run["run_id"] or "–")}</code>'),
            ('Organism', esc(f"{run['organism'].get('sciname', '–')} (taxid {run['organism'].get('taxid', '–')})")),
            ('References', esc('; '.join(f"{r.get('id')} {r.get('accession')}" for r in run['references']) or '–')),
            ('medaka model', esc(s.get('medaka_model') or '–')),
            ('Flye mode', esc(s.get('flye_mode') or '–')),
            ('MetaFlye fallback', esc(('on' if s.get('flye_meta_fallback') else 'off') if s.get('flye_mode') == 'isolate'
                                      and 'flye_meta_fallback' in s else 'n/a (Flye mode meta)' if 'flye_meta_fallback' in s else '–')),
            ('Read filter (chopper)', esc(', '.join(f'{k} {v}' for k, v in (s.get('chopper') or {}).items()) or '–')),
            ('Kraken2', esc('on' if s.get('kraken2_db') else 'off' if 'kraken2_db' in s else '–')),
            ('Drug resistance (SierraPy)', esc('skipped (--skip_sierrapy)' if L.sierrapy_skipped(s)
                                               else 'on' if 'skip_sierrapy' in s else '–')),
            ('Settings source', esc({'manifest_inputs': 'recorded by the pipeline', 'nextflow_log': 'launch command (.nextflow.log)',
                                     'not_recorded': 'not recorded'}[run['settings_source']]))]
    out = '<h2 id="run">Run</h2>' + kv_table(rows)
    if run['tool_versions']:
        out += '<details><summary>Tool versions per process (software_versions.yml)</summary>' + table(
            ['Process', 'Tool', 'Version'], [[esc(v['process'] or ''), esc(v['tool']), esc(v['version'])]
                                             for v in run['tool_versions']]) + '</details>'
    if notes:
        out += ''.join(f'<p class="note">{esc(n)}</p>' for n in notes)
    return out


def drms_of(smp):
    return sorted({m for r in (smp['drug_resistance'] or []) for m in r['drms']})


def top_hit(c, db):
    h = (c['blast'].get(db) or [None])[0]
    return h


def r_index(data, out: Path):
    run, S, G = data['run'], data['samples'], data.get('genomes') or []
    hiv = data['organism_sections'] == 'hiv1'
    full = [x for x in S if not x.get('sample_group')]
    frag_of = collections.defaultdict(list)
    for x in S:
        if x.get('sample_group'):
            frag_of[x['sample_group']].append(x)
    assembled = [x for x in full if x['status'] == 'assembled'] + [g for g in G if g['status'] == 'joined']
    cards = '<div class="cards">' + ''.join(
        f'<div class="card"><div class="v">{v}</div><div class="k">{k}</div></div>' for v, k in (
            (len(full) + len(G), 'samples' + (f' ({len(G)} as two fragments)' if G else '')),
            (len(assembled), 'with an assembled or joined genome' if G else 'with assembled contigs'),
            (fmt(sum(x['read_qc']['reads'] or 0 for x in S if x['read_qc'])), 'reads after filtering'),
            (sum(len(x['contigs']) for x in full), 'consensus contigs'))) + '</div>'
    kraken = any(s['kraken2'] for s in S)
    entries = sorted([('s', x['sample_id'], x) for x in full] + [('g', g['sample'], g) for g in G], key=lambda e: e[1])
    rows = []
    for kind, name, x in entries:
        if kind == 's':
            rq, mq = x['read_qc'] or {}, x['mapping_qc'] or {}
            main = max(x['contigs'], key=lambda c: c['flye_depth'] or 0) if x['contigs'] else None
            kr = x['kraken2']
            row = [f'<a href="samples/{esc(name)}.html"><b>{esc(name)}</b></a>',
                   fmt(rq.get('reads')), fmt(rq.get('mean_q'), 1), f"{fmt(mq.get('mean_cov'))}×" if mq.get('mean_cov') is not None else '–',
                   (str(len(x['contigs'])) if x['contigs'] else muted('none')) +
                   (' ' + pill('MetaFlye') if x.get('consensus_source') == 'metaflye' else ''),
                   fmt(main['length']) if main else '–']
            if hiv:
                hx = main['hxb2'] if main else None
                skip = x.get('drug_resistance_status') == 'skipped'
                row += [f"{hx['start']:,}–{hx['end']:,}" if hx else '–',
                        muted('skipped') if skip else esc(main['subtype']) if main and main['subtype'] else '–',
                        muted('skipped') if skip else
                        ', '.join(f'<b>{esc(m)}</b>' for m in drms_of(x)) or (muted('none') if x['drug_resistance'] else '–')]
            if kraken:
                row.append(esc(f"{kr['top_species'][0]['name']} ({kr['top_species'][0]['pct']:.1f}%)") if kr and kr['top_species'] else '–')
        else:
            fr = frag_of.get(name, [])
            reads = [f['read_qc']['reads'] for f in fr if f['read_qc'] and f['read_qc']['reads'] is not None]
            gn = x['genome']
            links = ' '.join(f'<a href="samples/{esc(f["sample_id"])}.html">{esc(f.get("fragment") or f["sample_id"])}</a>' for f in fr)
            row = [f'<a href="genomes/{esc(name)}.html"><b>{esc(name)}</b></a> {genome_pill(x)}<br><span class=muted>{links}</span>',
                   fmt(sum(reads)) if reads else '–', '–', '–',
                   'genome' if gn else muted(', '.join(f['fragment'] for f in x['fragments'] if f['source'] != 'missing') or 'none'),
                   fmt(gn['length']) if gn else '–']
            if hiv:
                hx = gn['hxb2'] if gn else None
                skip = x['drug_resistance_status'] == 'skipped'
                res = x['resistance']
                sub = next((r['subtype'] for r in res or [] if r['subtype']), None)
                drms = sorted({m for r in res or [] for m in r['drms']})
                src = '' if x['resistance_source'] == 'genome' else f" <span class=muted>({esc(x['resistance_source'] or '')} only)</span>"
                row += [f"{hx['start']:,}–{hx['end']:,}" if hx else '–',
                        muted('skipped') if skip else (esc(sub) + src) if sub else '–',
                        muted('skipped') if skip else
                        (', '.join(f'<b>{esc(m)}</b>' for m in drms) or (muted('none') if res is not None else '–'))]
            if kraken:
                row.append('–')
        rows.append(row)
    head = ['Sample', 'Reads', 'Mean Q', 'Mean coverage', 'Contigs', 'Main contig nt']
    if hiv:
        head += ['Main contig on HXB2', 'Subtype (main)', 'DRMs']
    if kraken:
        head.append('Kraken2 top species')
    body = cards + r_run(run, data['notes']) + '<h2 id="samples">Samples</h2>' + table(head, rows, num=(1, 2, 3, 5)) + \
        '<p class="note">Main contig = consensus contig with the highest Flye depth. DRMs = surveillance DRMs plus ' \
        'mutations contributing a penalty score ≥ 15 to any drug (SierraPy / Stanford HIVdb), over all contigs.' + \
        (' A two-fragment sample is one row: its joined genome, or, when not joined, its drug-resistance fragment; ' \
         'its fragments are linked below its name.' if G else '') + '</p>'
    page(out / 'index.html', f'{run["name"]} · run report', f'{len(full) + len(G)} samples · generated {esc(data["generated"])}', body,
         toc=[('run', 'Run'), ('samples', 'Samples')])


def r_resistance(res):
    """SierraPy results (ContigResistance[]) as per-sequence blocks."""
    b = ''
    for r in res:
        gm = '; '.join(f"{gn['gene']} {gn['first_aa']}–{gn['last_aa']}: " + (', '.join(
            f'<b>{esc(m["text"])}</b>' if m['sdrm'] else esc(m['text']) for m in gn['mutations']) or muted('none'))
            for gn in r['genes'])
        above = [d for d in r['drugs'] if d['level'] >= 2]
        drows = [[esc(d['drug_class']), esc(d['drug']), fmt(d['score']), res_cell(d['level'], d['text']),
                  esc('; '.join(f"{'+'.join(p['mutations'])} ({p['score']:g})" for p in d['partial']))]
                 for d in sorted(r['drugs'], key=lambda d: (CLASS_ORDER.index(d['drug_class'])
                                                            if d['drug_class'] in CLASS_ORDER else 9, d['drug']))]
        b += f'<h4>{esc(r["contig"])} · {esc(r["subtype"])}</h4><p>{gm}</p>' + \
             (f'<p class="note">{len(above)} drug(s) above susceptible.</p>' if above else '') + \
             f'<details><summary>Per-drug scores ({len(r["drugs"])} drugs)</summary>' + table(
                 ['Class', 'Drug', 'Score', 'Interpretation', 'Contributing mutations (score)'], drows, num=(2,)) + '</details>'
    return (b or muted('No sequence with PR/RT/IN.')) + \
        '<p class="note">Mutations vs the subtype B consensus as listed by SierraPy (bold = surveillance DRM); per-drug ' \
        'penalty score and level from Stanford HIVdb.</p>'


GENOME_STATUS = {'joined': ('joined', 'good'), 'not_joined_discordant': ('not joined: F1/F2 discordant', 'bad'),
                 'not_joined_no_overlap': ('not joined: no usable overlap', 'warn'),
                 'missing_fragment': ('not joined: fragment missing', 'warn')}


def genome_pill(g):
    t, k = GENOME_STATUS.get(g['status'], (g['status'], ''))
    return pill(t, k)


def r_genome(data, g, out: Path, prev, nxt):
    S, hiv = g['sample'], data['organism_sections'] == 'hiv1'
    nav = ' · '.join(x for x in (f'<a href="{esc(prev)}.html">← {esc(prev)}</a>' if prev else '',
                                 f'<a href="{esc(nxt)}.html">{esc(nxt)} →</a>' if nxt else '') if x)
    body, toc = '', [('fragments', 'Fragments')]
    src = {'flye': 'Flye (isolate) contig', 'metaflye': 'MetaFlye contig', 'readseed': 'read-seeded consensus',
           'missing': 'missing'}
    body += '<h2 id="fragments">Fragments</h2>' + table(
        ['Fragment', 'Consensus from', 'Contig', 'Length', 'Reads used', 'HXB2 span'],
        [[f'<a href="../samples/{esc(f["sample_id"])}.html">{esc(f["fragment"])}</a>', esc(src.get(f['source'], f['source'] or '–')),
          esc(f['contig'] or '–'), fmt(f['length']), fmt(f['reads']),
          f"{f['hxb2']['start']:,}–{f['hxb2']['end']:,}" if f['hxb2'] else '–'] for f in g['fragments']], num=(3, 4)) + \
        '<p class="note">Each fragment\'s consensus: its usable Flye contig (covering half the expected span, oriented, ' \
        'a duplicated end copy cut), else the MetaFlye contig, else a consensus seeded from one read and polished twice.</p>'
    ov = g['overlap']
    if ov:
        toc.append(('overlap', 'Overlap'))
        f1, f2 = (([f['fragment'] for f in g['fragments']]) + ['F1', 'F2'])[:2]
        body += '<h2 id="overlap">Overlap</h2>' + kv_table(
            [('Verdict', pill(ov['verdict'] or '–', 'good' if (ov['verdict'] or '').startswith('same_virus') else
                              'bad' if ov['verdict'] == 'DISCORDANT' else 'warn')),
             ('Overlap', f"{fmt(ov['bp'])} bp, identity {fmt((ov['identity'] or 0) * 100, 2)}%"
                         + ('' if ov.get('at_fragment_ends') in (None, True) else ' (not at the fragment ends)')),
             ('Inner window', f"{fmt(ov.get('window_bp'))} bp ({esc(ov.get('primers') or '–')})"),
             ('Columns', f"fixed {fmt(ov.get('fixed'))} · shared {fmt(ov.get('shared'))} · one-sided {fmt(ov.get('one_sided'))} · "
                         f"indel {fmt(ov.get('indel_disc'))} · low depth {fmt(ov.get('low_depth'))}"),
             ('Junction', f"{esc(f1)} up to {fmt(ov['junction'][0])}, {esc(f2)} from {fmt(ov['junction'][1])}" if ov.get('junction') else '–'),
             ('Reads used', f"{esc(f1)} {fmt(ov.get('reads_f1'))} · {esc(f2)} {fmt(ov.get('reads_f2'))}"),
             ('Median depth in window', f"{esc(f1)} {fmt(ov.get('depth_f1'))} · {esc(f2)} {fmt(ov.get('depth_f2'))}"),
             ('Reads like the other fragment', f"{esc(f1)} reads {esc(f2)}-like {fmt(ov.get('cross_f1'), 3)} · "
                                               f"{esc(f2)} reads {esc(f1)}-like {fmt(ov.get('cross_f2'), 3)}")]) + \
            '<p class="note">Each fragment\'s reads are mapped to the joined candidate and compared column by column ' \
            'between the overlap primers. Fixed = the two fragments\' majority bases differ and neither is in the other ' \
            'fragment\'s reads (≥ 2: DISCORDANT, not joined). Shared/one-sided = a polymorphism seen in both or one ' \
            'fragment.</p>'
    if g['genome']:
        toc.append(('genome', 'Genome'))
        gn = g['genome']
        body += '<h2 id="genome">Genome</h2>' + kv_table(
            [('Sequence', f'<code>{esc(gn["name"])}</code>'), ('Length', fmt(gn['length'])),
             ('HXB2 span', f"{gn['hxb2']['start']:,}–{gn['hxb2']['end']:,} ({fmt(gn['hxb2']['covered'])} bp covered)"
                           if gn['hxb2'] else '–')] +
            [(f'{db} top hit', f"{esc(h[0]['accession'])} · {esc(h[0]['title'][:70])} · {fmt(h[0]['pct_identity'], 1)}% id"
              if h else muted('no hit')) for db, h in gn['blast'].items()])
    if g['hxb2_map']:
        toc.append(('map', 'HXB2 map'))
        body += '<h2 id="map">Fragments and genome on HXB2</h2>' + genome_map(g['hxb2_map']) + legend(
            [('ctg', 'fragment'), ('disc', 'fragment, discordant'), ('gen', 'joined genome')])
    if hiv:
        toc.append(('drm', 'Drug resistance'))
        srcs = 'the joined genome' if g['resistance_source'] == 'genome' else f"fragment {g['resistance_source']} only"
        body += f'<h2 id="drm">Drug resistance ({esc(srcs)})</h2>'
        if g['drug_resistance_status'] == 'skipped':
            body += '<p>' + pill('skipped', 'warn') + ' SierraPy was not run: <code>--skip_sierrapy</code>. ' \
                    'This is not a finding of no resistance.</p>'
        elif g['resistance'] is not None:
            body += r_resistance(g['resistance'])
        else:
            body += muted('No SierraPy result.')
        if g['resistance_source'] != 'genome':
            body += '<p class="note">Not joined: drug resistance comes from the scheme\'s drug-resistance fragment, ' \
                    'which holds PR, RT and IN. There is no whole-genome sequence.</p>'
    page(out / 'genomes' / f'{S}.html', f'{S} · {data["run"]["name"]}',
         f'{genome_pill(g)} two-fragment sample ({esc(g["scheme"] or "–")}) {nav}', body, prefix='../', toc=toc)


def r_sample(data, smp, out: Path, prev, nxt):
    sid, hiv = smp['sample_id'], data['organism_sections'] == 'hiv1'
    skip = smp.get('drug_resistance_status') == 'skipped'
    nav = ' · '.join(x for x in (f'<a href="{esc(prev)}.html">← {esc(prev)}</a>' if prev else '',
                                 f'<a href="{esc(nxt)}.html">{esc(nxt)} →</a>' if nxt else '') if x)
    body, toc = '', []
    # read QC
    rq = smp['read_qc']
    if rq:
        toc.append(('reads', 'Read QC'))
        body += '<h2 id="reads">Read QC (NanoStat)</h2>' + kv_table(
            [('Reads', fmt(rq['reads'])), ('Total bases', fmt(rq['bases'])),
             ('Mean / median length', f"{fmt(rq['mean_length'])} / {fmt(rq['median_length'])}"),
             ('Length SD', fmt(rq['length_sd'])), ('Read length N50', fmt(rq['n50'])),
             ('Mean / median Q', f"{fmt(rq['mean_q'], 1)} / {fmt(rq['median_q'], 1)}")] +
            [(f"Reads {q['cutoff']}", esc(q['value'])) for q in rq['q_cutoffs']]) + \
            '<p class="note">NanoStat on the reads ViroWatch assembled: after seqkit rmdup and the chopper filter.</p>'
    kr = smp['kraken2']
    if kr:
        toc.append(('kraken2', 'Kraken2'))
        body += f'<h2 id="kraken2">Taxonomic read QC (Kraken2)</h2><p>{fmt(kr["classified_pct"], 1)}% classified · ' \
                f'{fmt(kr["unclassified_pct"], 1)}% unclassified</p>' + table(
                    ['Rank', 'Taxon', 'Taxid', 'Reads (clade)', '% reads'],
                    [[t['rank'], esc(t['name']), esc(t['taxid']), fmt(t['reads']), fmt(t['pct'], 2)]
                     for t in kr['top_species'] + kr['top_genera']], num=(3, 4)) + \
            '<p class="note">Top species and genera by clade read count from the Kraken2 report.</p>'
    mq = smp['mapping_qc']
    if mq:
        toc.append(('mapping', 'Mapping'))
        body += '<h2 id="mapping">Read mapping (Qualimap bamqc)</h2>' + kv_table(
            [('Mapping reference', esc(f"{mq.get('reference') or '–'} ({fmt(mq.get('ref_bp'))} bp)")),
             ('Mapped reads', f"{fmt(mq.get('mapped_reads'))} ({fmt(mq.get('mapped_pct'), 2)}%)"),
             ('Mean coverage', f"{fmt(mq.get('mean_cov'))}×"),
             ('Coverage SD / CV', f"{fmt(mq.get('sd_cov'))}× / {fmt(mq.get('cv'), 2)}"),
             ('Reference ≥ 1×', f"{fmt(mq.get('pct_ge1x'), 2)}%"),
             ('Mean mapping quality', fmt(mq.get('mean_mapq'), 2)), ('General error rate', fmt(mq.get('error_rate'), 4))])
    aq = smp['assembly_qc']
    if aq:
        toc.append(('assembly', 'Assembly'))
        body += '<h2 id="assembly">Assembly (QUAST)</h2>' + kv_table(
            [('Contigs', fmt(aq['contigs'])), ('Total length', fmt(aq['total_length'])), ('Largest contig', fmt(aq['largest'])),
             ('N50', fmt(aq['n50'])), ('L50', fmt(aq['l50'])), ('auN', fmt(aq['aun'], 1)), ('GC %', fmt(aq['gc_pct'], 2))])
    if smp['hxb2_map']:
        toc.append(('map', 'HXB2 map'))
        body += '<h2 id="map">Contigs on HXB2</h2>' + genome_map(smp['hxb2_map']) + legend(
            [('ctg', 'Flye contig (colour = graph)'), ('gen', 'medaka consensus contig')]) + \
            '<p class="note">BLASTN (dc-megablast) of each contig against HXB2 K03455.1; collinear HSPs merged.</p>'
    if smp['contigs']:
        toc.append(('contigs', 'Contigs'))
        dbs = sorted({db for c in smp['contigs'] for db in c['blast']})
        hit = lambda h: (f"{esc(h['accession'])} · {esc(h['title'][:70])}<br><span class=muted>{fmt(h['pct_identity'], 1)}% id · "
                         f"aln {fmt(h['align_len'])} bp · qcov {fmt(h['query_cov'])}%</span>") if h else muted('no hit')
        rows = [[esc(c['name']), fmt(c['length']), fmt(c['flye_depth']),
                 f"{c['hxb2']['start']:,}–{c['hxb2']['end']:,}" if c['hxb2'] else '–'] +
                [hit(top_hit(c, db)) for db in dbs] + ([muted('skipped') if skip else esc(c['subtype']) if c['subtype']
                                                        else muted('no PR/RT/IN')] if hiv else [])
                for c in smp['contigs']]
        body += '<h2 id="contigs">Consensus contigs</h2>' + table(
            ['Contig', 'Length', 'Flye depth', 'HXB2 span'] + [f'{db} top hit' for db in dbs] + (['SierraPy subtype'] if hiv else []),
            rows, num=(1, 2)) + '<p class="note">BLAST % identity and alignment length summed over the HSPs of the ' \
                                'subject; query coverage = union of HSP query spans ÷ contig length.</p>'
        srow = [[esc(c['name']), esc(db), str(i), esc(h['accession']), esc(h['sciname']), esc(h['title']), fmt(h['pct_identity'], 2),
                 fmt(h['align_len']), fmt(h['query_cov']), f"{h['evalue']:.0e}" if h['evalue'] else '0', fmt(h['bits'])]
                for c in smp['contigs'] for db, H in c['blast'].items() for i, h in enumerate(H, 1)]
        if srow:
            body += '<details><summary>Top hits per contig and database</summary>' + table(
                ['Contig', 'DB', '#', 'Accession', 'Organism', 'Title', '% id', 'Aln length', 'Query cov %', 'E-value', 'Bits'],
                srow, num=(2, 6, 7, 8, 10)) + '</details>'
    g = smp['assembly_graph']
    if g:
        toc.append(('graph', 'Assembly graph'))
        pr = '; '.join(f"{p['a']} / {p['b']} ({p['shared_bp']:,} bp)" for p in g['alt_pairs']) or '–'
        flag = pill('alternative path', 'warn') if g['alternative_path'] else muted('single path')
        body += f'<h2 id="graph">Assembly graph (Flye)</h2><p>{g["nodes"]} nodes · {g["links"]} links · {flag}</p>'
        if g['image']:
            body += f'<figure><a href="../{g["image"]}"><img src="../{g["image"]}" alt="Bandage graph {esc(sid)}" loading="lazy"></a>' \
                    f'<figcaption>Bandage render of assembly_graph.gfa; node colour = contig (table).</figcaption></figure>'
        body += table(['Contig', 'Length', 'Flye depth', 'Circular', 'Repeat', 'HXB2 span'],
                      [[f'<i class="sw" style="background:{c["colour"]}"></i>{esc(c["name"])}', fmt(c['length']), fmt(c['depth']),
                        'yes' if c['circular'] else '', 'yes' if c['repeat'] else '',
                        f"{c['hxb2'][0]:,}–{c['hxb2'][1]:,}" if c['hxb2'] else muted('no HXB2 hit')] for c in g['contigs']],
                      num=(1, 2)) + \
            f'<p class="note">Contigs sharing HXB2 region (≥ {ALT_MIN} bp): {esc(pr)}. Alternative path = two or more contigs ' \
            'cover the same HXB2 region, or graph nodes are linked. Flye collapses variants that differ by about 1% or less ' \
            'into one contig, so a single path does not rule out minority variants.</p>'
    if skip:
        toc.append(('drm', 'Drug resistance'))
        body += '<h2 id="drm">Drug resistance (SierraPy)</h2><p>' + pill('skipped', 'warn') + \
            ' SierraPy was not run: <code>--skip_sierrapy</code> was set for this run. This is not a finding of ' \
            'no resistance.</p>'
    if smp['drug_resistance'] is not None:
        toc.append(('drm', 'Drug resistance'))
        body += '<h2 id="drm">Drug resistance per contig (SierraPy)</h2>' + r_resistance(smp['drug_resistance'])
    if smp['variants']:
        toc.append(('variants', 'Variants'))
        vs = smp['variants']
        body += '<h2 id="variants">Variants vs reference (medaka variant + SnpEff)</h2>' + table(
            ['Reference', 'Records', 'SNPs', 'Indels', 'PASS', 'Median DP', 'Median QUAL', 'Protein-changing'],
            [[esc(f"{v['reference']} ({', '.join(v['accessions'])})"), fmt(v['records']), fmt(v['snps']), fmt(v['indels']),
              fmt(v['passed']), fmt(v['median_dp']), fmt(v['median_qual'], 1), fmt(v['protein_changing'])] for v in vs],
            num=(1, 2, 3, 4, 5, 6, 7))
        if hiv:
            body += '<h4>Mutations in PR / RT / IN (SnpEff HGVS.p)</h4>' + table(
                ['Reference', 'PR', 'RT', 'IN'],
                [[esc(v['reference'])] + [', '.join(esc(m) for m in v['local_mutations'][gn]) or muted('none')
                                          for gn in ('PR', 'RT', 'IN')] for v in vs])
        ann = [[esc(v['reference']), fmt(a['pos']), esc(a['change']), fmt(a['qual'], 1), esc(a['filter']), fmt(a['dp']),
                fmt(a['alt_fraction'], 2), esc(a['gene']), esc(a['feature']), esc(a['effect']), esc(a['hgvs_c']), esc(a['hgvs_p'])]
               for v in vs for a in v['annotations']]
        body += f'<details><summary>All protein-changing annotations ({len(ann)})</summary>' + table(
            ['Ref', 'Pos', 'Change', 'QUAL', 'FILTER', 'DP', 'Alt read fraction', 'Gene', 'Feature', 'Effect', 'HGVS.c', 'HGVS.p'],
            ann, num=(1, 3, 5, 6)) + '</details><p class="note">Alt read fraction = alt-supporting ÷ all spanning reads ' \
            'from medaka INFO/SR. Protein-changing = SnpEff impact HIGH or MODERATE.</p>'
    if not body:
        body = muted('No ViroWatch output for this sample.')
    status = {'assembled': pill('assembled', 'good'), 'no_assembly': pill('no assembly', 'warn'),
              'no_output': pill('no output', 'bad')}[smp['status']]
    if smp.get('consensus_source') == 'metaflye':
        status += ' ' + pill('MetaFlye fallback')
    if smp.get('sample_group'):
        status += f' fragment {esc(smp["fragment"])} of <a href="../genomes/{esc(smp["sample_group"])}.html">' \
                  f'{esc(smp["sample_group"])}</a> ·'
    page(out / 'samples' / f'{sid}.html', f'{sid} · {data["run"]["name"]}', f'{status} {nav}', body, prefix='../', toc=toc)


def render(data, out: Path):
    (out / 'samples').mkdir(parents=True, exist_ok=True)
    r_index(data, out)
    ids = [s['sample_id'] for s in data['samples']]
    for i, s in enumerate(data['samples']):
        r_sample(data, s, out, ids[i - 1] if i else None, ids[i + 1] if i + 1 < len(ids) else None)
    G = data.get('genomes') or []
    if G:
        (out / 'genomes').mkdir(parents=True, exist_ok=True)
        gids = [g['sample'] for g in G]
        for i, g in enumerate(G):
            r_genome(data, g, out, gids[i - 1] if i else None, gids[i + 1] if i + 1 < len(gids) else None)


# ══════════════════════════════════════════════════════════════════ CLI
def find_tool(given, name):
    if given:
        return given if shutil.which(given) or Path(given).is_file() else None
    return shutil.which(name)


def default_hxb2():
    here = Path(__file__).resolve().parent.parent
    for p in (here / 'assets' / 'refs' / 'HXB2.fa',):
        if p.exists():
            return p
    return None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--outdir', required=True, type=Path, help='finished ViroWatch outdir')
    ap.add_argument('--out', type=Path, help='report folder (default: <outdir>/report)')
    ap.add_argument('--hxb2', type=Path, help='HXB2 K03455.1 FASTA (default: assets/refs/HXB2.fa)')
    ap.add_argument('--blastn', help='blastn executable (default: blastn on PATH)')
    ap.add_argument('--bandage', help='Bandage executable (default: Bandage on PATH; optional)')
    g = ap.add_mutually_exclusive_group()
    g.add_argument('--collect-only', action='store_true', help='write report_data.json only')
    g.add_argument('--render-only', action='store_true', help='render from an existing report_data.json')
    a = ap.parse_args(argv)
    out = a.out or a.outdir / L.RUN_REPORT
    out.mkdir(parents=True, exist_ok=True)
    data_path = out / 'report_data.json'
    if a.render_only:
        data = json.loads(data_path.read_text())
    else:
        hxb2 = a.hxb2
        if hxb2 is not None and not hxb2.is_file():
            print(f'[virowatch_report] {hxb2} not found; using the bundled HXB2', file=sys.stderr)
            hxb2 = None
        hxb2 = hxb2 or default_hxb2()
        if hxb2 is not None:
            n = sum(len(l.strip()) for l in open(hxb2) if not l.startswith('>'))
            if n < 9000:
                print(f'[virowatch_report] {hxb2} is {n} bp, not a real HXB2 genome; contigs are not placed on HXB2',
                      file=sys.stderr)
                hxb2 = None
        data = collect(a.outdir, out, hxb2, find_tool(a.blastn, 'blastn'),
                       find_tool(a.bandage, 'Bandage') or find_tool(None, 'bandage'))
        data_path.write_text(json.dumps(data, separators=(',', ':'), default=str) + '\n')
    if not a.collect_only:
        render(data, out)
    print(f"[virowatch_report] {len(data['samples'])} sample(s) -> {out}")
    return 0


if __name__ == '__main__':
    sys.exit(main())
