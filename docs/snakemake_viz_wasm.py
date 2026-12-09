"""
snakemake_viz_wasm.py — Snakemake workflow visualizer for browser / Pyodide use.

Adapted from snakemake_viz.py: all file-system I/O removed; exposes
visualize_string(content, title) -> full HTML string as the public API.
"""

import re, textwrap
from collections import defaultdict


# ════════════════════════════════════════════════════════════════════════════
# 0. ARCHIVE EXTRACTION  (zip / tar — called from JS via Pyodide)
# ════════════════════════════════════════════════════════════════════════════

def _is_snakefile_path(name: str) -> bool:
    base = name.replace('\\', '/').split('/')[-1]
    return (base in ('Snakefile', 'snakefile') or
            base.endswith('.smk') or base.endswith('.snakefile'))


def extract_snakefiles_list(data, filename: str) -> str:
    """
    Extract every Snakefile/.smk from a zip or tar archive.
    `data` is a bytes-like object (Uint8Array from JS).
    Returns a JSON list of {"name": <path in archive>, "content": <text>}.
    """
    import io, json
    buf   = io.BytesIO(bytes(data))
    files = []
    fname = filename.lower()

    if fname.endswith('.zip'):
        import zipfile
        try:
            with zipfile.ZipFile(buf) as zf:
                for name in sorted(zf.namelist()):
                    if not name.endswith('/') and _is_snakefile_path(name):
                        try:
                            files.append({'name': name, 'content':
                                          zf.read(name).decode('utf-8', errors='replace')})
                        except Exception:
                            pass
        except zipfile.BadZipFile as exc:
            raise ValueError(f'Invalid zip archive: {exc}') from exc

    elif any(fname.endswith(ext)
             for ext in ('.tar.gz', '.tgz', '.tar.bz2', '.tar.xz', '.tar')):
        import tarfile
        try:
            with tarfile.open(fileobj=buf) as tf:
                for member in sorted(tf.getmembers(), key=lambda m: m.name):
                    if member.isfile() and _is_snakefile_path(member.name):
                        try:
                            fobj = tf.extractfile(member)
                            if fobj:
                                files.append({'name': member.name, 'content':
                                              fobj.read().decode('utf-8', errors='replace')})
                        except Exception:
                            pass
        except tarfile.TarError as exc:
            raise ValueError(f'Invalid tar archive: {exc}') from exc
    else:
        files.append({'name': filename,
                      'content': bytes(data).decode('utf-8', errors='replace')})

    if not files:
        raise ValueError('No Snakefile or .smk files found in the archive.')
    return json.dumps(files)


def extract_snakefiles_from_archive(data, filename: str) -> str:
    """Extract and concatenate all Snakefile/.smk content from an archive."""
    import json
    return '\n\n'.join(f['content']
                        for f in json.loads(extract_snakefiles_list(data, filename)))


def make_zip_from_json(files_json: str) -> bytes:
    """Build a zip archive from a JSON list of {"name", "content"} (for download)."""
    import io, json, zipfile
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, 'w', zipfile.ZIP_DEFLATED) as zf:
        for f in json.loads(files_json):
            name = str(f.get('name') or 'Snakefile').lstrip('/')
            zf.writestr(name, f.get('content', ''))
    return buf.getvalue()


# ════════════════════════════════════════════════════════════════════════════
# 1. REGEXES & PARSING
# ════════════════════════════════════════════════════════════════════════════

RULE_RE   = re.compile(r'^rule\s+(\w+)\s*:', re.M)
INPUT_RE  = re.compile(
    r'\binput\s*:(.*?)(?=\n[ \t]*(?:output|params|threads|resources|conda|'
    r'shell|run|log|benchmark|wildcard_constraints|message|priority|group|'
    r'envmodules|cache|wrapper|notebook|\Z))', re.S)
OUTPUT_RE = re.compile(
    r'\boutput\s*:(.*?)(?=\n[ \t]*(?:input|params|threads|resources|conda|'
    r'shell|run|log|benchmark|wildcard_constraints|message|priority|group|'
    r'envmodules|cache|wrapper|notebook|\Z))', re.S)
SHELL_RE  = re.compile(
    r'\bshell\s*:(.*?)(?=\n[ \t]*(?:input|output|params|threads|resources|'
    r'conda|log|benchmark|run|\Z))', re.S)
STR_RE    = re.compile(r'["\']([^"\']+)["\']')
PATH_RE   = re.compile(r'["\']([^"\']*\/[^"\']+)["\']')


def extract_paths(block: str) -> list:
    paths = []
    for m in STR_RE.finditer(block):
        s = m.group(1)
        if ('/' in s or '{' in s) and len(s) > 4:
            paths.append(s)
    return paths


def parse_rules_from_string(content: str):
    """Parse rule blocks directly from Snakefile content string."""
    rules, order = {}, []
    positions = [(m.start(), m.group(1)) for m in RULE_RE.finditer(content)]
    for i, (pos, name) in enumerate(positions):
        if name == 'all':
            continue
        end = positions[i + 1][0] if i + 1 < len(positions) else len(content)
        block = content[pos:end]
        inp_m = INPUT_RE.search(block)
        out_m = OUTPUT_RE.search(block)
        sh_m  = SHELL_RE.search(block)
        rules[name] = {
            'inputs':  extract_paths(inp_m.group(1)) if inp_m else [],
            'outputs': extract_paths(out_m.group(1)) if out_m else [],
            'shell':   sh_m.group(1).strip()[:200]   if sh_m  else '',
        }
        if name not in order:
            order.append(name)
    return rules, order


# ════════════════════════════════════════════════════════════════════════════
# 2. FALLBACK: synthesise nodes from rule all output paths
# ════════════════════════════════════════════════════════════════════════════

CANONICAL = {
    'fastp':'fastp', 'fastqc':'FastQC', 'multiqc':'MultiQC',
    'trimmomatic':'Trimmomatic', 'trim_galore':'Trim Galore',
    'nanoq':'NanoQ', 'filtlong':'Filtlong', 'nanostat':'NanoStat',
    'kraken':'Kraken2', 'bracken':'Bracken', 'gambit':'Gambit',
    'melon':'Melon', 'metaphlan':'MetaPhlAn', 'kaiju':'Kaiju',
    'centrifuge':'Centrifuge', 'sylph':'Sylph',
    'sample_validation':'Sample Validation', 'validation':'Validation',
    'dragonflye':'Dragonflye', 'spades':'SPAdes', 'flye':'Flye',
    'unicycler':'Unicycler', 'hifiasm':'Hifiasm', 'raven':'Raven',
    'miniasm':'Miniasm', 'canu':'Canu', 'wtdbg':'wtdbg2',
    'medaka':'Medaka', 'polypolish':'Polypolish', 'pilon':'Pilon',
    'bwa':'BWA', 'bowtie':'Bowtie2', 'minimap':'Minimap2',
    'samtools':'SAMtools', 'bamtools':'BAMtools',
    'checkm2':'CheckM2', 'checkm':'CheckM', 'compleasm':'Compleasm',
    'busco':'BUSCO', 'quast':'QUAST',
    'mlst':'MLST', 'rmlst':'rMLST',
    'wgkb':'WG Kraken+Bracken', 'wgv':'WG Validation',
    'abricate':'ABRicate', 'amrfinderplus':'AMRFinder+',
    'amrfinder':'AMRFinder+', 'resfinder':'ResFinder', 'rgi':'RGI',
    'prokka':'Prokka', 'bakta':'Bakta', 'eggnog':'eggNOG',
    'interpro':'InterPro',
    'chewbbaca':'chewBBACA', 'chewie':'chewBBACA',
    'grapetree':'GrapeTree', 'mst':'MST', 'distance_matrix':'Distance Matrix',
    'gas_mcluster':'GAS mclustering', 'contigs_dir':'Contigs Dir',
    'schema':'Schema Creation', 'allelecall':'Allelecall',
    'gatk':'GATK', 'bcftools':'BCFtools', 'freebayes':'FreeBayes',
    'deepvariant':'DeepVariant',
    'diamond':'DIAMOND', 'blast':'BLAST', 'hmmer':'HMMER',
}

SKIP_PARTS = {'output','input','assembly','reads','SR','LR','sample',
              'comparisongroup','modules','*',''}


def tool_from_path(path: str):
    clean = re.sub(r'\{[^}]+\}', '*', path)
    parts = [p for p in re.split(r'[/]', clean) if p not in SKIP_PARTS]
    for p in reversed(parts):
        key = p.lower().rstrip('0123456789').rstrip('_-')
        if key in CANONICAL:
            return CANONICAL[key]
    flat = '/'.join(parts).lower()
    for keyword, canon in CANONICAL.items():
        if keyword in flat:
            return canon
    return None


def synthesise_from_string(content: str):
    """Synthesise nodes from rule all output paths when real rules are sparse."""
    m = re.search(r'^rule\s+all\s*:(.*?)(?=^rule\s|\Z)', content, re.M | re.S)
    block = m.group(1) if m else content
    paths = [pm.group(1) for pm in PATH_RE.finditer(block)]
    seen_tools, order = {}, []
    for path in paths:
        tool = tool_from_path(path)
        if tool and tool not in seen_tools:
            seen_tools[tool] = path
            order.append(tool)
    rules = {t: {'inputs': [], 'outputs': [seen_tools[t]], 'shell': ''}
             for t in order}
    return rules, order


# ════════════════════════════════════════════════════════════════════════════
# 3. EDGE INFERENCE
# ════════════════════════════════════════════════════════════════════════════

def stem_tokens(path: str) -> set:
    clean = re.sub(r'\{[^}]+\}', '*', path)
    parts = re.split(r'[/._\-]', clean)
    return {p.lower() for p in parts
            if len(p) > 2 and p not in ('output','input','sample','*','tsv',
                                         'txt','csv','gz','html','json','png',
                                         'tre','tab','trn','bam','vcf','fa',
                                         'fasta','fastq')}


KNOWN_ORDER = [
    'fastp','FastQC','Trimmomatic','Trim Galore',
    'NanoQ','Filtlong','NanoStat',
    'Kraken2','Bracken','Gambit','Melon','Sample Validation',
    'Dragonflye','SPAdes','Flye','Unicycler','Hifiasm',
    'CheckM2','CheckM','Compleasm','BUSCO','QUAST',
    'WG Kraken+Bracken','WG Validation','MLST','rMLST',
    'ABRicate','AMRFinder+','ResFinder','RGI',
    'BWA','Bowtie2','Minimap2','SAMtools',
    'GATK','BCFtools','FreeBayes','DeepVariant',
    'Prokka','Bakta','eggNOG','InterPro',
    'Contigs Dir','chewBBACA','Schema Creation','Allelecall',
    'MST','Distance Matrix','GrapeTree',
    'GAS mclustering',
]


def infer_edges(rules: dict, order: list) -> list:
    names = list(rules.keys())
    out_toks = {n: [stem_tokens(p) for p in rules[n]['outputs']] for n in names}
    edges = set()

    for a in names:
        for b in names:
            if a == b:
                continue
            for atoks in out_toks.get(a, []):
                for binp in rules[b]['inputs']:
                    overlap = atoks & stem_tokens(binp) - {
                        'output','reads','assembly','speciesid','resistome',
                        'cgmlst','comparisongroup','contigs'}
                    if len(overlap) >= 2:
                        edges.add((a, b))

    if len(edges) < max(1, len(names) // 4):
        idx = {n: KNOWN_ORDER.index(n) if n in KNOWN_ORDER else 9999
               for n in names}
        sorted_names = sorted(names, key=lambda n: (idx[n], order.index(n)
                                                     if n in order else 9999))
        for i in range(len(sorted_names) - 1):
            edges.add((sorted_names[i], sorted_names[i + 1]))

    return list(edges)


# ════════════════════════════════════════════════════════════════════════════
# 4. COLOUR / GROUP HEURISTIC
# ════════════════════════════════════════════════════════════════════════════

KEYWORD_GROUPS = [
    (['qc','fastp','fastqc','multiqc','trimmomatic','trim','nanoq','filtlong',
      'nanostat','checkm','compleasm','busco','quast'],
     'QC',           '#fff8e8','#c9960a','#6b4700'),
    (['kraken','bracken','metaphlan','centrifuge','gambit','melon','kaiju',
      'diamond','sylph','validation','validate','mlst','rmlst',
      'wgkb','wgv','taxon','species','classify'],
     'Species ID',   '#edfaf4','#2fa868','#0e5532'),
    (['assembly','dragonflye','spades','flye','unicycler','hifiasm','raven',
      'canu','wtdbg','miniasm','medaka','polypolish','pilon','contigs'],
     'Assembly',     '#fff4ee','#d4631a','#6b2800'),
    (['abricate','amrfinder','resfinder','card','vfdb','rgi','resistome',
      'amr','resistance','virulence'],
     'Resistome',    '#fff0f0','#d43535','#6b0000'),
    (['cgmlst','chewbbaca','chewie','grapetree','mst','phylo','tree',
      'distance','cluster','gas','schema','allelecall','trainingfiles'],
     'cgMLST',       '#f8f0ff','#8b3fd4','#3a0070'),
    (['align','bwa','bowtie','minimap','samtools','bamtools','mapping'],
     'Mapping',      '#edf6ff','#1a7fc4','#00305a'),
    (['variant','snp','gatk','bcftools','freebayes','deepvariant','vcf'],
     'Variants',     '#fff0f8','#c43580','#60003a'),
    (['annotate','prokka','bakta','annotation','eggnog','interpro','hmmer',
      'blast','diamond'],
     'Annotation',   '#f4fbec','#5a9e18','#244a00'),
]

DEFAULT_GROUP = ('Other', '#f0f2f8', '#5a6480', '#1e2535')


def classify(name: str, shell: str = '') -> tuple:
    key = (name + ' ' + shell).lower()
    for keywords, grp, fill, stroke, text in KEYWORD_GROUPS:
        if any(k in key for k in keywords):
            return grp, fill, stroke, text
    return DEFAULT_GROUP


# ════════════════════════════════════════════════════════════════════════════
# 5. TOPOLOGICAL LAYOUT
# ════════════════════════════════════════════════════════════════════════════

def topo_layout(rules: dict, edges: list, order: list) -> dict:
    names = [n for n in order if n in rules]
    col = {n: 0 for n in names}
    for _ in range(len(names) + 2):
        changed = False
        for a, b in edges:
            if a in col and b in col and col[b] <= col[a]:
                col[b] = col[a] + 1
                changed = True
        if not changed:
            break

    col_rows: dict = defaultdict(list)
    for n in names:
        col_rows[col[n]].append(n)

    pos = {}
    for c, ns in col_rows.items():
        for r, n in enumerate(ns):
            pos[n] = (c, r)
    return pos


# ════════════════════════════════════════════════════════════════════════════
# 6. HTML / SVG BUILDER
# ════════════════════════════════════════════════════════════════════════════

LANE_BG = {
    'QC':         '#fffcf2',
    'Species ID': '#f2fdf7',
    'Assembly':   '#fff8f4',
    'Resistome':  '#fff5f5',
    'cgMLST':     '#f8f2ff',
    'Mapping':    '#f2f8ff',
    'Variants':   '#fff4fc',
    'Annotation': '#f4faee',
    'Other':      '#f5f6fa',
}


def build_html(rules: dict, edges: list, pos: dict, title: str,
               groups: dict, direction: str = 'LR') -> str:
    BW, BH, BR        = 148, 38, 7
    COL_GAP, ROW_GAP  = 30, 14
    LANE_PAD_X        = 14
    LANE_PAD_Y        = 12
    MARGIN            = 16

    lane_members: dict = defaultdict(list)
    for name, (c, r) in pos.items():
        grp = groups[name][0]
        lane_members[grp].append((c, r, name))

    lane_order = sorted(lane_members,
                        key=lambda g: min(c for c, r, n in lane_members[g]))
    for g in lane_order:
        lane_members[g].sort()

    local_pos: dict = {}
    lane_max_rows: dict = {}
    for g in lane_order:
        col_cnt: dict = defaultdict(int)
        for c, r, name in lane_members[g]:
            local_pos[name] = (c, col_cnt[c])
            col_cnt[c] += 1
        lane_max_rows[g] = max(col_cnt.values(), default=1)

    if direction == 'TB':
        # Vertical strips — nodes flow top-to-bottom by DAG depth
        LANE_LBL_H = 26

        lane_x: dict = {}
        cur_x = MARGIN
        for g in lane_order:
            w = lane_max_rows[g] * (BW + COL_GAP) - COL_GAP + 2 * LANE_PAD_X
            lane_x[g] = (cur_x, w)
            cur_x += w + 10

        total_w   = cur_x + MARGIN
        max_col   = max((c for c, r in pos.values()), default=0)
        ROW_H     = BH + ROW_GAP
        CONTENT_Y = LANE_LBL_H + LANE_PAD_Y
        total_h   = CONTENT_Y + (max_col + 1) * ROW_H + MARGIN

        def box_xy(name):
            g = groups[name][0]
            c, lr = local_pos[name]
            gx, gw = lane_x[g]
            x = gx + LANE_PAD_X + lr * (BW + COL_GAP)
            y = CONTENT_Y + c * ROW_H
            return x, y

    else:
        # Horizontal strips — nodes flow left-to-right by DAG depth (default)
        LANE_LBL_W = 70

        lane_y: dict = {}
        cur_y = MARGIN
        for g in lane_order:
            h = lane_max_rows[g] * (BH + ROW_GAP) - ROW_GAP + 2 * LANE_PAD_Y
            lane_y[g] = (cur_y, h)
            cur_y += h + 10

        total_h   = cur_y + MARGIN
        max_col   = max((c for c, r in pos.values()), default=0)
        COL_W     = BW + COL_GAP
        CONTENT_X = LANE_LBL_W + LANE_PAD_X
        total_w   = CONTENT_X + (max_col + 1) * COL_W + MARGIN

        def box_xy(name):
            g = groups[name][0]
            c, lr = local_pos[name]
            gy, gh = lane_y[g]
            x = CONTENT_X + c * COL_W
            y = gy + LANE_PAD_Y + lr * (BH + ROW_GAP)
            return x, y

    coords = {n: box_xy(n) for n in rules if n in local_pos}

    parts = []

    # Lane backgrounds + labels
    for g in lane_order:
        bg = LANE_BG.get(g, '#f5f6fa')
        ge = g.replace('&', '&amp;')
        if direction == 'TB':
            gx, gw = lane_x[g]
            parts.append(
                f'<rect x="{gx}" y="4" width="{gw}" height="{total_h-8}" '
                f'rx="8" fill="{bg}" stroke="#d0d6e8" stroke-width="1"/>')
            parts.append(
                f'<text x="{gx + gw/2:.1f}" y="{LANE_LBL_H/2:.1f}" fill="#5a6480" '
                f'font-family="\'Source Sans 3\',sans-serif" '
                f'font-size="11" font-weight="700" letter-spacing="0.04em" '
                f'text-anchor="middle" dominant-baseline="middle">{ge}</text>')
        else:
            gy, gh = lane_y[g]
            parts.append(
                f'<rect x="4" y="{gy}" width="{total_w-8}" height="{gh}" '
                f'rx="8" fill="{bg}" stroke="#d0d6e8" stroke-width="1"/>')
            tx, ty = 4 + LANE_LBL_W / 2, gy + gh / 2
            parts.append(
                f'<text x="{tx:.1f}" y="{ty:.1f}" fill="#5a6480" '
                f'font-family="\'Source Sans 3\',sans-serif" '
                f'font-size="11" font-weight="700" letter-spacing="0.04em" '
                f'text-anchor="middle" dominant-baseline="middle" '
                f'transform="rotate(-90,{tx:.1f},{ty:.1f})">{ge}</text>')

    parts.append(textwrap.dedent("""
      <defs>
        <marker id="arr" markerWidth="7" markerHeight="7"
                refX="6" refY="3.5" orient="auto">
          <polygon points="0 0,7 3.5,0 7" fill="#8a96ad"/>
        </marker>
        <marker id="arrd" markerWidth="7" markerHeight="7"
                refX="6" refY="3.5" orient="auto">
          <polygon points="0 0,7 3.5,0 7" fill="#b0a0d4"/>
        </marker>
      </defs>"""))

    for a, b in edges:
        if a not in coords or b not in coords:
            continue
        ax, ay = coords[a]
        bx, by = coords[b]
        same_lane = groups[a][0] == groups[b][0]
        dashed = not same_lane
        marker = 'arrd' if dashed else 'arr'
        stroke = '#b0a0d4' if dashed else '#8a96ad'
        da = 'stroke-dasharray="5,3"' if dashed else ''

        if direction == 'TB':
            sx, sy = ax + BW // 2, ay + BH      # source bottom-centre
            tx, ty = bx + BW // 2, by           # target top-centre
            if abs(sx - tx) < 4 and ty > sy:
                d = f'M{sx},{sy} L{tx},{ty-6}'
            elif ty > sy:
                my = sy + (ty - sy) // 2
                d = f'M{sx},{sy} V{my} H{tx} V{ty-6}'
            else:
                d = f'M{sx},{sy} V{sy+12} H{tx} V{ty-6}'
        else:
            ar_x, ar_y = ax + BW, ay + BH // 2
            al_x, al_y = bx, by + BH // 2
            ab_x, ab_y = ax + BW // 2, ay + BH
            bt_x, bt_y = bx + BW // 2, by
            if abs(ay - by) < 4 and bx > ax:
                d = f'M{ar_x},{ar_y} L{al_x-6},{al_y}'
            elif bx > ax:
                mx = ar_x + (al_x - ar_x) * 0.5
                d = (f'M{ar_x},{ar_y} H{mx:.0f} '
                     f'V{al_y:.0f} H{al_x-6:.0f}')
            else:
                d = (f'M{ab_x},{ab_y} V{ab_y+12:.0f} '
                     f'H{bt_x:.0f} V{bt_y+6:.0f}')

        parts.append(
            f'<path d="{d}" fill="none" stroke="{stroke}" '
            f'stroke-width="1.4" {da} marker-end="url(#{marker})" '
            f'stroke-linecap="round" stroke-linejoin="round" opacity="0.85"/>')

    for name, (bx, by) in coords.items():
        grp, fill, stroke, txt_col = groups[name]
        label = name.replace('_', ' ')
        if len(label) > 20:
            label = label[:19] + '…'
        le = label.replace('&', '&amp;').replace('<', '&lt;')
        data = rules[name]
        outs = '; '.join(data['outputs'][:3]) or '—'
        tip = (name + ': ' + outs[:140]).replace('"', '&quot;')
        parts.append(
            f'<g class="rbox" data-tip="{tip}">'
            f'<rect x="{bx}" y="{by}" width="{BW}" height="{BH}" '
            f'rx="{BR}" fill="{fill}" stroke="{stroke}" stroke-width="1.5"/>'
            f'<text x="{bx+BW//2}" y="{by+BH//2}" fill="{txt_col}" '
            f'font-family="\'Source Sans 3\',sans-serif" '
            f'font-size="11.5" font-weight="600" '
            f'text-anchor="middle" dominant-baseline="middle">'
            f'{le}</text></g>')

    svg_body = '\n'.join(parts)
    title_e = title.replace('&', '&amp;').replace('<', '&lt;')

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title_e}</title>
<style>
  @import url('https://fonts.googleapis.com/css2?family=Source+Sans+3:wght@400;600;700&display=swap');
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f5f6f8;font-family:'Source Sans 3',sans-serif;min-height:100vh}}
  h1{{font-size:1.25rem;font-weight:700;color:#1e2535;margin-bottom:4px;letter-spacing:-.01em}}
  p.sub{{font-size:.75rem;color:#7a8499;margin-bottom:22px;letter-spacing:.03em}}
  #main{{text-align:center;padding:20px 16px 48px}}
  .wrap{{background:#fff;border-radius:12px;box-shadow:0 2px 16px rgba(0,0,0,.08);
         padding:24px 20px;overflow-x:auto;display:inline-block;
         max-width:calc(100vw - 32px);text-align:left}}
  svg{{display:block}}
  .rbox{{cursor:default}}
  .rbox:hover rect{{filter:brightness(.93)}}
  #tip{{position:fixed;pointer-events:none;background:#1e2535;color:#e8ecf4;
        font-family:'Source Sans 3',sans-serif;font-size:12px;line-height:1.5;
        padding:8px 12px;border-radius:6px;max-width:280px;opacity:0;
        transition:opacity .1s;z-index:99;box-shadow:0 4px 12px rgba(0,0,0,.25)}}
  #tip.on{{opacity:1}}
  #tip strong{{display:block;color:#fff;font-size:12.5px;margin-bottom:3px}}
  #ctrl{{position:sticky;top:0;z-index:10;background:rgba(245,246,248,.96);
         backdrop-filter:blur(4px);border-bottom:1px solid #e2e8f0;
         padding:7px 16px;display:flex;align-items:center;gap:6px;flex-wrap:wrap}}
  .cbtn{{display:inline-flex;align-items:center;padding:4px 10px;
         border:1.5px solid #d0d6e4;border-radius:5px;background:#fff;
         font-size:.78rem;font-weight:600;color:#3a4460;cursor:pointer;
         font-family:inherit;transition:border-color .12s,color .12s}}
  .cbtn:hover{{border-color:#2563eb;color:#2563eb}}
  #zp{{font-size:.78rem;min-width:3.2em;text-align:center;color:#5a6480;font-family:inherit}}
  .csep{{width:1px;height:18px;background:#d0d6e4;margin:0 3px;flex-shrink:0}}
  .clbl{{font-size:.75rem;font-weight:600;color:#94a3b8;letter-spacing:.03em}}
</style>
</head>
<body>
<div id="ctrl">
  <span class="clbl">Zoom</span>
  <button class="cbtn" onclick="zBy(-0.2)" title="Zoom out">−</button>
  <span id="zp">100%</span>
  <button class="cbtn" onclick="zBy(0.2)" title="Zoom in">+</button>
  <button class="cbtn" onclick="zReset()" title="Reset zoom">↺</button>
  <div class="csep"></div>
  <button class="cbtn" onclick="dlSvg()">↓ SVG</button>
  <button class="cbtn" onclick="dlPng()">↓ PNG</button>
</div>
<div id="main">
<h1>{title_e}</h1>
<p class="sub">Auto-generated Snakemake workflow diagram</p>
<div class="wrap">
<svg id="diagram" xmlns="http://www.w3.org/2000/svg"
     width="{total_w}" height="{total_h}">
{svg_body}
</svg>
</div>
</div>
<div id="tip"></div>
<script>
const svg = document.getElementById('diagram');
const ow = +svg.getAttribute('width'), oh = +svg.getAttribute('height');
svg.setAttribute('viewBox', '0 0 ' + ow + ' ' + oh);
let z = 1;
function zBy(d){{ setZ(z + d); }}
function zReset(){{ setZ(1); }}
function setZ(v){{
  z = Math.max(0.1, Math.min(5, v));
  svg.setAttribute('width',  Math.round(ow * z));
  svg.setAttribute('height', Math.round(oh * z));
  document.getElementById('zp').textContent = Math.round(z * 100) + '%';
}}
function dlSvg(){{
  const cl = svg.cloneNode(true);
  cl.setAttribute('width', ow); cl.setAttribute('height', oh);
  const b = new Blob([new XMLSerializer().serializeToString(cl)], {{type:'image/svg+xml'}});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(b); a.download = 'workflow_diagram.svg';
  document.body.appendChild(a); a.click(); document.body.removeChild(a);
}}
function dlPng(){{
  const cl = svg.cloneNode(true);
  cl.setAttribute('width', ow); cl.setAttribute('height', oh);
  // Cross-origin web fonts (e.g. Google Fonts) used in an SVG that is drawn to
  // a canvas taint the canvas, making toBlob() return null.  Strip any
  // font-family attributes and replace with a safe local font before export.
  cl.querySelectorAll('text, tspan').forEach(el => {{
    el.setAttribute('font-family', 'system-ui, sans-serif');
  }});
  const url = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(cl)], {{type:'image/svg+xml'}}));
  const img = new Image();
  img.onload = () => {{
    const c = document.createElement('canvas');
    c.width = ow * 2; c.height = oh * 2;
    const ctx = c.getContext('2d');
    ctx.scale(2, 2); ctx.fillStyle = '#f5f6f8'; ctx.fillRect(0, 0, ow, oh);
    ctx.drawImage(img, 0, 0);
    URL.revokeObjectURL(url);
    c.toBlob(blob => {{
      if (!blob) return;
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob); a.download = 'workflow_diagram.png';
      document.body.appendChild(a); a.click(); document.body.removeChild(a);
    }});
  }};
  img.onerror = () => URL.revokeObjectURL(url);
  img.src = url;
}}
const tip = document.getElementById('tip');
document.querySelectorAll('.rbox').forEach(g => {{
  const t = g.dataset.tip || '';
  const [name, ...rest] = t.split(': ');
  g.addEventListener('mouseenter', () => {{
    tip.innerHTML = '<strong>' + name + '</strong>' + (rest.join(': ')||'');
    tip.classList.add('on');
  }});
  g.addEventListener('mousemove', e => {{
    tip.style.left = (e.clientX + 14) + 'px';
    tip.style.top  = (e.clientY - 40) + 'px';
  }});
  g.addEventListener('mouseleave', () => tip.classList.remove('on'));
}});
</script>
</body>
</html>"""


# ════════════════════════════════════════════════════════════════════════════
# 7. MERMAID / EXCALIDRAW BUILDER
# ════════════════════════════════════════════════════════════════════════════

def _mermaid_id(name: str) -> str:
    return re.sub(r'[^a-zA-Z0-9_]', '_', name)


def _build_mermaid_def(rules: dict, edges: list, groups: dict,
                       order: list, direction: str) -> str:
    dir_str = 'LR' if direction == 'LR' else 'TD'

    group_members: dict = defaultdict(list)
    for name in order:
        if name in rules:
            group_members[groups[name][0]].append(name)

    lines = [f'graph {dir_str}']
    for grp, members in group_members.items():
        grp_id    = re.sub(r'[^a-zA-Z0-9]', '_', grp)
        grp_label = grp.replace('"', "'")
        lines.append(f'    subgraph {grp_id}["{grp_label}"]')
        for name in members:
            nid   = _mermaid_id(name)
            label = name.replace('"', "'").replace('[', '(').replace(']', ')')
            lines.append(f'        {nid}["{label}"]')
        lines.append('    end')

    for a, b in edges:
        if a in rules and b in rules:
            lines.append(f'    {_mermaid_id(a)} --> {_mermaid_id(b)}')

    return '\n'.join(lines)


def _build_mermaid_html(mermaid_def: str, title: str) -> str:
    import json as _json
    title_e = title.replace('&', '&amp;').replace('<', '&lt;')
    mermaid_def_js = _json.dumps(mermaid_def)  # safe JS string literal
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>{title_e}</title>
<script src="https://cdn.jsdelivr.net/npm/mermaid@11/dist/mermaid.min.js"></script>
<link href="https://fonts.googleapis.com/css2?family=Caveat:wght@400;600;700&display=swap" rel="stylesheet">
<style>
  *, *::before, *::after {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    background: #fafaf8;
    font-family: 'Caveat', cursive;
    min-height: 100vh;
    display: flex;
    flex-direction: column;
    align-items: center;
    padding: 0 16px 48px;
  }}
  h1 {{
    font-family: 'Caveat', cursive;
    font-size: 2rem;
    font-weight: 700;
    color: #1e293b;
    margin: 20px 0 4px;
    text-align: center;
  }}
  p.sub {{
    font-size: 1rem;
    color: #7a8499;
    margin-bottom: 24px;
    text-align: center;
  }}
  .mermaid {{
    background: #fff;
    border: 2px solid #d0d4dc;
    border-radius: 14px;
    padding: 28px 24px;
    box-shadow: 4px 4px 0 #d0d4dc;
    overflow-x: auto;
    max-width: calc(100vw - 32px);
  }}
  #ctrl {{
    position: sticky; top: 0; z-index: 10;
    background: rgba(250,250,248,.96);
    backdrop-filter: blur(4px);
    border-bottom: 2px solid #e2e8f0;
    padding: 7px 16px;
    display: flex; align-items: center; gap: 6px; flex-wrap: wrap;
    width: 100%;
    margin-bottom: 20px;
  }}
  .cbtn {{
    display: inline-flex; align-items: center; padding: 3px 12px;
    border: 2px solid #333; border-radius: 5px; background: #fff;
    font-family: 'Caveat', cursive; font-size: 1.05rem; font-weight: 600;
    color: #333; cursor: pointer; box-shadow: 2px 2px 0 #333;
    transition: transform .1s, box-shadow .1s;
  }}
  .cbtn:hover {{ transform: translate(-1px,-1px); box-shadow: 3px 3px 0 #333; }}
  .cbtn:active {{ transform: translate(1px,1px); box-shadow: 1px 1px 0 #333; }}
  #zp {{ font-family:'Caveat',cursive; font-size:1rem; min-width:3.2em;
         text-align:center; color:#5a6480; font-weight:600; }}
  .csep {{ width:1px; height:18px; background:#d0d6e4; margin:0 3px; flex-shrink:0; }}
  .clbl {{ font-size:.85rem; font-weight:700; color:#94a3b8; letter-spacing:.03em; }}
</style>
</head>
<body>
<div id="ctrl">
  <span class="clbl">Zoom</span>
  <button class="cbtn" onclick="zBy(-0.2)" title="Zoom out">−</button>
  <span id="zp">100%</span>
  <button class="cbtn" onclick="zBy(0.2)" title="Zoom in">+</button>
  <button class="cbtn" onclick="zReset()" title="Reset zoom">↺</button>
  <div class="csep"></div>
  <button class="cbtn" onclick="dlSvg()">↓ SVG</button>
  <button class="cbtn" onclick="dlPng()">↓ PNG</button>
  <button class="cbtn" onclick="dlCode()">↓ Code</button>
</div>
<h1>{title_e}</h1>
<p class="sub">Auto-generated Snakemake workflow · Excalidraw style</p>
<div class="mermaid" id="mermaid-wrap">
%%{{init: {{'look': 'handDrawn', 'theme': 'default', 'themeVariables': {{'fontFamily': "'Caveat', cursive", 'fontSize': '16px'}}}}}}%%
{mermaid_def}
</div>
<script>
const _MERMAID_DEF = {mermaid_def_js};

mermaid.initialize({{
  startOnLoad: true,
  look: 'handDrawn',
  theme: 'default',
  themeVariables: {{ fontFamily: "'Caveat', cursive", fontSize: '16px' }}
}});

let z = 1;
const wrap = document.getElementById('mermaid-wrap');

function zBy(d) {{ setZ(z + d); }}
function zReset() {{ setZ(1); }}
function setZ(v) {{
  z = Math.max(0.1, Math.min(5, v));
  wrap.style.transform = 'scale(' + z + ')';
  wrap.style.transformOrigin = 'top center';
  wrap.style.marginBottom = Math.round((z - 1) * wrap.scrollHeight) + 'px';
  document.getElementById('zp').textContent = Math.round(z * 100) + '%';
}}

function _getSvgCloneWithFills() {{
  const svg = document.querySelector('.mermaid svg');
  if (!svg) return null;

  // Snapshot computed fills for native SVG text nodes BEFORE cloning.
  const fills = [];
  svg.querySelectorAll('text, tspan').forEach(el => {{
    const f = window.getComputedStyle(el).getPropertyValue('fill');
    fills.push((!f || f === 'none' || f === 'rgba(0, 0, 0, 0)') ? '#1a1a1a' : f);
  }});

  const clone = svg.cloneNode(true);
  clone.setAttribute('xmlns', 'http://www.w3.org/2000/svg');
  clone.setAttribute('xmlns:xlink', 'http://www.w3.org/1999/xlink');

  // Apply snapshotted fills to native SVG text elements.
  [...clone.querySelectorAll('text, tspan')].forEach((el, i) => {{
    if (fills[i] !== undefined) el.setAttribute('fill', fills[i]);
  }});

  // Mermaid 11 renders node labels inside <foreignObject> (HTML-in-SVG).
  // foreignObject does NOT render in standalone SVG files or when an SVG
  // is loaded via img.src for canvas drawing, which breaks both SVG and PNG
  // downloads.  Replace each one with a plain SVG <text> element so the
  // exported file is fully self-contained.
  clone.querySelectorAll('foreignObject').forEach(fo => {{
    const label = fo.textContent.trim();
    const fw = parseFloat(fo.getAttribute('width'))  || 100;
    const fh = parseFloat(fo.getAttribute('height')) || 30;
    const fx = parseFloat(fo.getAttribute('x'))      || 0;
    const fy = parseFloat(fo.getAttribute('y'))      || 0;
    const textEl = document.createElementNS('http://www.w3.org/2000/svg', 'text');
    textEl.setAttribute('x', String(fx + fw / 2));
    textEl.setAttribute('y', String(fy + fh / 2));
    textEl.setAttribute('text-anchor', 'middle');
    textEl.setAttribute('dominant-baseline', 'middle');
    textEl.setAttribute('fill', '#1a1a1a');
    textEl.setAttribute('font-size', '14');
    textEl.setAttribute('font-family', 'sans-serif');
    textEl.textContent = label;
    fo.parentNode.replaceChild(textEl, fo);
  }});

  return clone;
}}

function dlSvg() {{
  const clone = _getSvgCloneWithFills();
  if (!clone) return;
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(clone)], {{type: 'image/svg+xml'}}));
  a.download = 'workflow_diagram.svg';
  document.body.appendChild(a); a.click(); document.body.removeChild(a);
}}

function dlPng() {{
  const svg = document.querySelector('.mermaid svg');
  if (!svg) return;
  const clone = _getSvgCloneWithFills();
  if (!clone) return;
  // Mermaid embeds its CSS (including "font-family: 'Caveat', cursive") directly
  // inside the SVG <style> block.  Cross-origin web fonts in SVG-as-image taint
  // the canvas, causing toBlob() to return null.  Replace with safe local fonts.
  clone.querySelectorAll('style').forEach(s => {{
    s.textContent = s.textContent
      .replace(/"Caveat"/g, 'system-ui').replace(/'Caveat'/g, 'system-ui')
      .replace(/\bcursive\b/g, 'sans-serif');
  }});
  clone.querySelectorAll('[font-family]').forEach(el => {{
    const ff = el.getAttribute('font-family');
    if (ff.includes('Caveat') || ff.includes('cursive'))
      el.setAttribute('font-family', 'system-ui, sans-serif');
  }});
  const w = svg.viewBox.baseVal.width  || +svg.getAttribute('width')  || svg.getBoundingClientRect().width;
  const h = svg.viewBox.baseVal.height || +svg.getAttribute('height') || svg.getBoundingClientRect().height;
  clone.setAttribute('width',  w);
  clone.setAttribute('height', h);
  const url = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(clone)], {{type: 'image/svg+xml'}}));
  const img = new Image();
  img.onload = () => {{
    const canvas = document.createElement('canvas');
    canvas.width = w * 2; canvas.height = h * 2;
    const ctx = canvas.getContext('2d');
    ctx.scale(2, 2);
    ctx.fillStyle = '#fafaf8';
    ctx.fillRect(0, 0, w, h);
    ctx.drawImage(img, 0, 0);
    URL.revokeObjectURL(url);
    canvas.toBlob(blob => {{
      if (!blob) return;
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = 'workflow_diagram.png';
      document.body.appendChild(a); a.click(); document.body.removeChild(a);
    }});
  }};
  img.onerror = () => {{ URL.revokeObjectURL(url); }};
  img.src = url;
}}

function dlCode() {{
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([_MERMAID_DEF], {{type: 'text/plain'}}));
  a.download = 'workflow_diagram.mmd';
  document.body.appendChild(a); a.click(); document.body.removeChild(a);
}}

// After Mermaid renders, expose SVG as id="diagram" for outer frame zoom
// and notify parent to resize the iframe
setTimeout(() => {{
  const svg = document.querySelector('.mermaid svg');
  if (svg) svg.id = 'diagram';
  try {{
    window.parent.postMessage({{
      type: 'snakeviz-rendered',
      height: document.documentElement.scrollHeight
    }}, '*');
  }} catch(e) {{}}
}}, 800);
</script>
</body>
</html>"""


# ════════════════════════════════════════════════════════════════════════════
# 7b. INTERACTIVE EDITOR BUILDER
# ════════════════════════════════════════════════════════════════════════════

def _build_editor_data(rules: dict, edges: list, groups: dict, order: list,
                       title: str, direction: str) -> dict:
    names = [n for n in order if n in rules] + [n for n in rules if n not in order]
    grp_meta = {}
    nodes = []
    for n in names:
        grp, fill, stroke, txt = groups[n]
        grp_meta.setdefault(grp, {
            'fill': fill, 'stroke': stroke, 'text': txt,
            'bg': LANE_BG.get(grp, '#f5f6fa'),
        })
        d = rules[n]
        nodes.append({
            'id': n, 'name': n, 'group': grp,
            'fill': fill, 'stroke': stroke, 'text': txt,
            'inputs': list(d.get('inputs', [])),
            'outputs': list(d.get('outputs', [])),
            'shell': d.get('shell', ''),
        })
    eds = [{'from': a, 'to': b} for a, b in sorted(edges)
           if a in rules and b in rules]
    return {'title': title, 'direction': direction, 'groups': grp_meta,
            'nodes': nodes, 'edges': eds}


def _build_editor_html(data: dict) -> str:
    import json as _json
    title_e = (data.get('title') or 'Workflow').replace('&', '&amp;').replace('<', '&lt;')
    js = _json.dumps(data).replace('<', '\\u003c')
    return (EDITOR_TEMPLATE
            .replace('__TITLE__', title_e)
            .replace('__GRAPH_JSON__', js))


EDITOR_TEMPLATE = r'''<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>__TITLE__</title>
<style>
  @import url('https://fonts.googleapis.com/css2?family=Source+Sans+3:wght@400;600;700&display=swap');
  *{box-sizing:border-box;margin:0;padding:0}
  html,body{height:100%}
  body{background:#f5f6f8;font-family:'Source Sans 3',system-ui,sans-serif;color:#1e2535;
       display:flex;flex-direction:column;overflow:hidden}
  #ctrl{flex:none;background:rgba(245,246,248,.97);border-bottom:1px solid #e2e8f0;
        padding:6px 10px;display:flex;align-items:center;gap:5px;flex-wrap:wrap}
  .cbtn{display:inline-flex;align-items:center;gap:4px;padding:4px 9px;
        border:1.5px solid #d0d6e4;border-radius:5px;background:#fff;
        font-size:.78rem;font-weight:600;color:#3a4460;cursor:pointer;
        font-family:inherit;transition:border-color .12s,color .12s,background .12s;white-space:nowrap}
  .cbtn:hover:not(:disabled){border-color:#2563eb;color:#2563eb}
  .cbtn:disabled{opacity:.4;cursor:default}
  .cbtn.on{background:#eff6ff;border-color:#2563eb;color:#1d4ed8}
  #zp{font-size:.78rem;min-width:3.2em;text-align:center;color:#5a6480}
  .csep{width:1px;height:18px;background:#d0d6e4;margin:0 3px;flex-shrink:0}
  #title{font-weight:700;font-size:.95rem;margin-right:6px;outline:none;padding:2px 4px;border-radius:4px;
         max-width:260px;overflow:hidden;white-space:nowrap;text-overflow:ellipsis}
  #title:focus{background:#fff;box-shadow:0 0 0 2px #bfdbfe;text-overflow:clip}
  #work{flex:1;display:flex;min-height:0}
  #canvas{flex:1;position:relative;min-width:0;background:#fff;
          background-image:radial-gradient(#e3e7ef 1px,transparent 1px);background-size:20px 20px;
          touch-action:none;user-select:none;-webkit-user-select:none}
  #canvas.nogrid{background-image:none}
  #canvas.panning{cursor:grabbing}
  svg#diagram{position:absolute;inset:0;width:100%;height:100%;display:block}
  .node{cursor:move}
  .node rect.box{transition:filter .1s}
  .node:hover rect.box{filter:brightness(.95)}
  .node.sel rect.box{stroke:#2563eb!important;stroke-width:2.5!important}
  .port{opacity:0;cursor:crosshair;transition:opacity .1s}
  .node:hover .port,.node.sel .port{opacity:1}
  .port:hover{fill:#2563eb}
  .edge-hit{stroke:transparent;stroke-width:12;fill:none;cursor:pointer}
  .edge-hit:hover + .edge, .edge.sel{stroke:#2563eb!important;opacity:1!important;stroke-width:2.2}
  .lane-lbl{cursor:pointer}
  .lane-lbl:hover{text-decoration:underline}
  #panel{flex:none;width:270px;border-left:1px solid #e2e8f0;background:#fafbfc;
         overflow-y:auto;padding:12px 14px;font-size:.82rem}
  #panel.closed{display:none}
  #panel h3{font-size:.85rem;font-weight:700;margin-bottom:8px;color:#1e2535}
  #panel label{display:block;font-size:.72rem;font-weight:700;color:#64748b;letter-spacing:.03em;
               text-transform:uppercase;margin:10px 0 3px}
  #panel input[type=text],#panel textarea,#panel select{width:100%;padding:5px 7px;border:1.5px solid #d0d6e4;
               border-radius:5px;font-family:inherit;font-size:.82rem;background:#fff;color:#1e2535}
  #panel textarea{resize:vertical;min-height:52px;font-family:ui-monospace,Menlo,Consolas,monospace;font-size:.74rem}
  #panel input:focus,#panel textarea:focus{outline:none;border-color:#2563eb}
  #panel .row{display:flex;gap:6px;align-items:center;flex-wrap:wrap;margin-top:8px}
  #panel .muted{color:#7a8499}
  #panel .err{color:#dc2626;font-size:.74rem;margin-top:3px}
  #panel ul{margin:4px 0 0 16px}
  #panel kbd{font-family:inherit;font-size:.7rem;background:#fff;border:1px solid #d0d6e4;
             border-bottom-width:2px;border-radius:3px;padding:0 4px}
  #panel table{border-collapse:collapse;width:100%}
  #panel td{padding:2px 0;vertical-align:top}
  #panel td:first-child{white-space:nowrap;padding-right:8px}
  .danger:hover:not(:disabled){border-color:#dc2626!important;color:#dc2626!important}
  input[type=color]{width:34px;height:26px;border:1.5px solid #d0d6e4;border-radius:5px;padding:1px;background:#fff;cursor:pointer}
  #rename{position:absolute;display:none;z-index:5;font-family:inherit;font-weight:600;
          font-size:12px;text-align:center;border:2px solid #2563eb;border-radius:6px;
          padding:0 4px;outline:none;background:#fff}
  #tip{position:fixed;pointer-events:none;background:#1e2535;color:#e8ecf4;font-size:12px;
       line-height:1.45;padding:7px 11px;border-radius:6px;max-width:300px;opacity:0;
       transition:opacity .1s;z-index:99;box-shadow:0 4px 12px rgba(0,0,0,.25);word-break:break-all}
  #tip.on{opacity:1}
  #tip strong{display:block;color:#fff;font-size:12.5px;margin-bottom:2px;word-break:normal}
  #toast{position:absolute;left:50%;bottom:14px;transform:translateX(-50%);background:#1e2535;color:#fff;
         font-size:.78rem;padding:6px 12px;border-radius:6px;opacity:0;transition:opacity .2s;pointer-events:none}
  #toast.on{opacity:.92}
  body.embedded .embed-hide{display:none}
</style>
</head>
<body>
<div id="ctrl">
  <span id="title" class="embed-hide" contenteditable="true" spellcheck="false" title="Click to rename diagram">__TITLE__</span>
  <button class="cbtn" id="b-add" title="Add a rule (or double-click empty canvas)">＋ Rule</button>
  <button class="cbtn danger" id="b-del" title="Delete selection (Del)">✕ Delete</button>
  <div class="csep"></div>
  <button class="cbtn" id="b-undo" title="Undo (Ctrl+Z)">↶</button>
  <button class="cbtn" id="b-redo" title="Redo (Ctrl+Shift+Z)">↷</button>
  <div class="csep"></div>
  <button class="cbtn" id="b-layout" title="Re-run automatic layout">⟲ Auto-layout</button>
  <button class="cbtn" id="b-dir" title="Toggle layout direction">LR</button>
  <button class="cbtn on" id="b-lanes" title="Show group lanes">Lanes</button>
  <button class="cbtn on" id="b-snap" title="Snap to 10px grid">Snap</button>
  <button class="cbtn" id="b-curve" title="Curved edges">Curved</button>
  <div class="csep"></div>
  <button class="cbtn" id="b-zout" title="Zoom out">−</button>
  <span id="zp">100%</span>
  <button class="cbtn" id="b-zin" title="Zoom in">+</button>
  <button class="cbtn" id="b-fit" title="Fit to view (F)">⤢ Fit</button>
  <div class="csep"></div>
  <button class="cbtn embed-hide" id="b-svg">↓ SVG</button>
  <button class="cbtn embed-hide" id="b-png">↓ PNG</button>
  <button class="cbtn" id="b-json" title="Save graph as JSON">↓ JSON</button>
  <button class="cbtn" id="b-load" title="Load a graph JSON">↑ JSON</button>
  <button class="cbtn embed-hide" id="b-smk" title="Export a Snakefile skeleton from the edited graph">↓ Snakefile</button>
  <button class="cbtn embed-hide" id="b-html" title="Save this editable diagram as HTML">↓ HTML</button>
  <div class="csep"></div>
  <button class="cbtn on" id="b-panel" title="Toggle side panel">☰</button>
  <input type="file" id="f-load" accept=".json,application/json" style="display:none">
</div>
<div id="work">
  <div id="canvas">
    <svg id="diagram" xmlns="http://www.w3.org/2000/svg">
      <defs>
        <marker id="arr" markerWidth="7" markerHeight="7" refX="7" refY="3.5" orient="auto">
          <polygon points="0 0,7 3.5,0 7" fill="#8a96ad"/></marker>
        <marker id="arrd" markerWidth="7" markerHeight="7" refX="7" refY="3.5" orient="auto">
          <polygon points="0 0,7 3.5,0 7" fill="#b0a0d4"/></marker>
        <marker id="arrs" markerWidth="7" markerHeight="7" refX="7" refY="3.5" orient="auto">
          <polygon points="0 0,7 3.5,0 7" fill="#2563eb"/></marker>
      </defs>
      <g id="vp"><g id="g-lanes"></g><g id="g-edges"></g><g id="g-nodes"></g><g id="g-over"></g></g>
    </svg>
    <input id="rename" type="text" spellcheck="false">
    <div id="toast"></div>
  </div>
  <div id="panel"></div>
</div>
<div id="tip"></div>
<script id="graph-data" type="application/json">__GRAPH_JSON__</script>
<script>
'use strict';
const BW = 148, BH = 38, BR = 7, COL_GAP = 40, ROW_GAP = 16, LANE_PAD = 14, LANE_GAP = 12, LBL = 22;
const PALETTE = [
  ['#fff8e8','#c9960a','#6b4700','#fffcf2'], ['#edfaf4','#2fa868','#0e5532','#f2fdf7'],
  ['#fff4ee','#d4631a','#6b2800','#fff8f4'], ['#fff0f0','#d43535','#6b0000','#fff5f5'],
  ['#f8f0ff','#8b3fd4','#3a0070','#f8f2ff'], ['#edf6ff','#1a7fc4','#00305a','#f2f8ff'],
  ['#fff0f8','#c43580','#60003a','#fff4fc'], ['#f4fbec','#5a9e18','#244a00','#f4faee'],
  ['#f0f2f8','#5a6480','#1e2535','#f5f6fa']];
const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');

// ── State ────────────────────────────────────────────────────────────────
let S;                       // graph state {title,direction,groups,nodes,edges}
let sel = new Set();         // selected keys: 'n:<id>' / 'e:<idx>'
let view = {x: 0, y: 0, k: 1};
let opt = {lanes: true, snap: true, curve: false};
const undoStack = [], redoStack = [];
let seq = 1;

function loadData(d) {
  S = {
    title: d.title || 'Workflow',
    direction: d.direction === 'TB' ? 'TB' : 'LR',
    groups: d.groups || {},
    nodes: (d.nodes || []).map(n => Object.assign(
      {inputs: [], outputs: [], shell: '', group: 'Other'}, n,
      {id: String(n.id != null ? n.id : n.name), name: String(n.name != null ? n.name : n.id)})),
    edges: (d.edges || []).map(e => ({from: String(e.from), to: String(e.to)})),
  };
  if (d.view) view = Object.assign({x: 0, y: 0, k: 1}, d.view);
  if (d.options) opt = Object.assign(opt, d.options);
  S.nodes.forEach(n => ensureGroup(n.group, n));
  const ids = new Set(S.nodes.map(n => n.id));
  S.edges = S.edges.filter(e => ids.has(e.from) && ids.has(e.to) && e.from !== e.to);
  const needLayout = S.nodes.some(n => typeof n.x !== 'number' || typeof n.y !== 'number');
  sel.clear();
  if (needLayout) autoLayout();
  $('title').textContent = S.title;
  syncButtons();
  render();
  if (needLayout || !d.view) fit();
}
function serialize(withView = true) {
  const d = JSON.parse(JSON.stringify(S));
  if (withView) { d.view = view; d.options = opt; }
  return d;
}
function snapshot() { return JSON.stringify(S); }
function pushUndo(snap) {
  undoStack.push(snap || snapshot());
  if (undoStack.length > 200) undoStack.shift();
  redoStack.length = 0;
  syncButtons();
}
function undo() {
  if (!undoStack.length) return;
  redoStack.push(snapshot());
  S = JSON.parse(undoStack.pop());
  sel.clear(); render(); syncButtons();
}
function redo() {
  if (!redoStack.length) return;
  undoStack.push(snapshot());
  S = JSON.parse(redoStack.pop());
  sel.clear(); render(); syncButtons();
}
const nodeById = id => S.nodes.find(n => n.id === id);
function ensureGroup(g, n) {
  if (S.groups[g]) return S.groups[g];
  const used = Object.keys(S.groups).length;
  const p = n && n.fill ? [n.fill, n.stroke, n.text, lighten(n.fill)] : PALETTE[used % PALETTE.length];
  S.groups[g] = {fill: p[0], stroke: p[1], text: p[2], bg: p[3]};
  return S.groups[g];
}
function hex2rgb(h) { h = h.replace('#',''); if (h.length === 3) h = h.replace(/./g, c => c + c);
  return [0, 2, 4].map(i => parseInt(h.substr(i, 2), 16)); }
function rgb2hex(r) { return '#' + r.map(v => Math.max(0, Math.min(255, Math.round(v))).toString(16).padStart(2, '0')).join(''); }
function mix(h, t, f) { const a = hex2rgb(h), b = hex2rgb(t); return rgb2hex(a.map((v, i) => v + (b[i] - v) * f)); }
function lighten(h) { try { return mix(h, '#ffffff', 0.5); } catch (_) { return '#f5f6fa'; } }
function colorsFromStroke(c) {  // pick a full node colour set from one picked colour
  return {stroke: c, fill: mix(c, '#ffffff', 0.9), text: mix(c, '#000000', 0.55), bg: mix(c, '#ffffff', 0.95)};
}
function uniqueName(base) {
  base = (base || 'new_rule').replace(/[^A-Za-z0-9_]/g, '_').replace(/^(\d)/, '_$1') || 'rule';
  let n = base, i = 2;
  const taken = new Set(S.nodes.map(x => x.name));
  while (taken.has(n)) n = base + '_' + i++;
  return n;
}
function newId() { let id; do { id = 'node_' + (seq++); } while (nodeById(id)); return id; }

// ── Auto layout (longest-path layering, grouped lanes) ───────────────────
function autoLayout() {
  const N = S.nodes, idx = new Map(N.map((n, i) => [n.id, i]));
  const depth = new Map(N.map(n => [n.id, 0]));
  for (let it = 0; it < N.length + 2; it++) {
    let ch = false;
    for (const e of S.edges) {
      if (!depth.has(e.from) || !depth.has(e.to)) continue;
      if (depth.get(e.to) <= depth.get(e.from)) {
        if (depth.get(e.from) + 1 > N.length) continue;   // cycle guard
        depth.set(e.to, depth.get(e.from) + 1); ch = true;
      }
    }
    if (!ch) break;
  }
  const lanes = new Map();
  for (const n of N) { if (!lanes.has(n.group)) lanes.set(n.group, []); lanes.get(n.group).push(n); }
  const order = [...lanes.keys()].sort((a, b) =>
    Math.min(...lanes.get(a).map(n => depth.get(n.id))) - Math.min(...lanes.get(b).map(n => depth.get(n.id))) ||
    idx.get(lanes.get(a)[0].id) - idx.get(lanes.get(b)[0].id));
  const TB = S.direction === 'TB';
  let cur = 0;
  for (const g of order) {
    const cnt = {}, members = lanes.get(g).slice().sort((a, b) =>
      depth.get(a.id) - depth.get(b.id) || idx.get(a.id) - idx.get(b.id));
    let rows = 1;
    for (const n of members) {
      const c = depth.get(n.id), r = cnt[c] || 0; cnt[c] = r + 1; rows = Math.max(rows, r + 1);
      if (TB) { n.x = cur + LANE_PAD + r * (BW + COL_GAP); n.y = LBL + LANE_PAD + c * (BH + ROW_GAP + 26); }
      else    { n.x = LBL + LANE_PAD + c * (BW + COL_GAP); n.y = cur + LBL + LANE_PAD + r * (BH + ROW_GAP); }
    }
    cur += TB ? rows * (BW + COL_GAP) - COL_GAP + 2 * LANE_PAD + LANE_GAP
              : rows * (BH + ROW_GAP) - ROW_GAP + 2 * LANE_PAD + LBL + LANE_GAP;
  }
}

// ── Edge routing ─────────────────────────────────────────────────────────
function route(a, b) {
  const G = 14, TB = S.direction === 'TB';
  const gR = b.x - (a.x + BW), gL = a.x - (b.x + BW), gD = b.y - (a.y + BH), gU = a.y - (b.y + BH);
  const cands = TB ? [['D', gD], ['R', gR], ['L', gL], ['U', gU]] : [['R', gR], ['D', gD], ['U', gU], ['L', gL]];
  const pick = cands.find(c => c[1] >= G);
  const curve = opt.curve;
  if (!pick) {  // overlapping boxes → loop over the top
    const sx = a.x + BW, sy = a.y + BH / 2, tx = b.x, ty = b.y + BH / 2, top = Math.min(a.y, b.y) - 18;
    return `M${sx},${sy} H${sx + 12} V${top} H${tx - 12} V${ty} H${tx}`;
  }
  const s = pick[0];
  let p, q;
  if (s === 'R') { p = [a.x + BW, a.y + BH / 2]; q = [b.x, b.y + BH / 2]; }
  if (s === 'L') { p = [a.x, a.y + BH / 2]; q = [b.x + BW, b.y + BH / 2]; }
  if (s === 'D') { p = [a.x + BW / 2, a.y + BH]; q = [b.x + BW / 2, b.y]; }
  if (s === 'U') { p = [a.x + BW / 2, a.y]; q = [b.x + BW / 2, b.y + BH]; }
  const horiz = s === 'R' || s === 'L';
  if (curve) {
    const d = Math.max(24, Math.abs(horiz ? q[0] - p[0] : q[1] - p[1]) / 2), sg = (s === 'R' || s === 'D') ? 1 : -1;
    return horiz ? `M${p[0]},${p[1]} C${p[0] + sg * d},${p[1]} ${q[0] - sg * d},${q[1]} ${q[0]},${q[1]}`
                 : `M${p[0]},${p[1]} C${p[0]},${p[1] + sg * d} ${q[0]},${q[1] - sg * d} ${q[0]},${q[1]}`;
  }
  if (horiz) {
    if (Math.abs(p[1] - q[1]) < 1) return `M${p[0]},${p[1]} H${q[0]}`;
    const m = Math.round((p[0] + q[0]) / 2);
    return `M${p[0]},${p[1]} H${m} V${q[1]} H${q[0]}`;
  }
  if (Math.abs(p[0] - q[0]) < 1) return `M${p[0]},${p[1]} V${q[1]}`;
  const m = Math.round((p[1] + q[1]) / 2);
  return `M${p[0]},${p[1]} V${m} H${q[0]} V${q[1]}`;
}

// ── Rendering ────────────────────────────────────────────────────────────
function laneBoxes() {
  const m = new Map();
  for (const n of S.nodes) {
    const b = m.get(n.group) || {x0: 1e9, y0: 1e9, x1: -1e9, y1: -1e9};
    b.x0 = Math.min(b.x0, n.x); b.y0 = Math.min(b.y0, n.y);
    b.x1 = Math.max(b.x1, n.x + BW); b.y1 = Math.max(b.y1, n.y + BH);
    m.set(n.group, b);
  }
  return m;
}
function svgMarkup(exp) {
  const font = exp ? 'system-ui,-apple-system,Segoe UI,Helvetica,Arial,sans-serif' : "'Source Sans 3',system-ui,sans-serif";
  let lanes = '', edges = '', nodes = '';
  if (opt.lanes) {
    for (const [g, b] of laneBoxes()) {
      const gm = S.groups[g] || {}, x = b.x0 - LANE_PAD, y = b.y0 - LANE_PAD - LBL;
      lanes += `<rect x="${x}" y="${y}" width="${b.x1 - b.x0 + 2 * LANE_PAD}" height="${b.y1 - b.y0 + 2 * LANE_PAD + LBL}" ` +
        `rx="8" fill="${gm.bg || '#f5f6fa'}" stroke="#d0d6e8" stroke-width="1" ${exp ? '' : 'pointer-events="none"'}/>` +
        `<text ${exp ? '' : `class="lane-lbl" data-group="${esc(g)}"`} x="${x + 10}" y="${y + 15}" fill="#5a6480" font-family="${font}" ` +
        `font-size="11" font-weight="700" letter-spacing="0.04em">${esc(g)}</text>`;
    }
  }
  S.edges.forEach((e, i) => {
    const a = nodeById(e.from), b = nodeById(e.to);
    if (!a || !b) return;
    const dashed = a.group !== b.group, isSel = !exp && sel.has('e:' + i);
    const stroke = isSel ? '#2563eb' : dashed ? '#b0a0d4' : '#8a96ad';
    const mk = isSel ? 'arrs' : dashed ? 'arrd' : 'arr';
    const d = route(a, b);
    if (!exp) edges += `<path class="edge-hit" data-edge="${i}" d="${d}"/>`;
    edges += `<path ${exp ? '' : `class="edge${isSel ? ' sel' : ''}" pointer-events="none"`} d="${d}" fill="none" stroke="${stroke}" ` +
      `stroke-width="1.4" ${dashed ? 'stroke-dasharray="5,3"' : ''} marker-end="url(#${mk})" ` +
      `stroke-linecap="round" stroke-linejoin="round" opacity="0.9"/>`;
  });
  const TB = S.direction === 'TB';
  for (const n of S.nodes) {
    let label = n.name.replace(/_/g, ' ');
    if (label.length > 21) label = label.slice(0, 20) + '…';
    const isSel = !exp && sel.has('n:' + n.id);
    const px = TB ? BW / 2 : BW, py = TB ? BH : BH / 2;
    nodes += `<g class="node${isSel ? ' sel' : ''}" data-node="${esc(n.id)}" transform="translate(${n.x},${n.y})">` +
      `<rect class="box" width="${BW}" height="${BH}" rx="${BR}" fill="${n.fill}" stroke="${n.stroke}" stroke-width="1.5"/>` +
      `<text x="${BW / 2}" y="${BH / 2}" fill="${n.text}" font-family="${font}" font-size="11.5" font-weight="600" ` +
      `text-anchor="middle" dominant-baseline="central" pointer-events="none">${esc(label)}</text>` +
      (exp ? '' : `<circle class="port" data-port="${esc(n.id)}" cx="${px}" cy="${py}" r="5.5" fill="#fff" stroke="#2563eb" stroke-width="1.5"><title>Drag to connect</title></circle>`) +
      `</g>`;
  }
  return {lanes, edges, nodes};
}
function render() {
  const m = svgMarkup(false);
  $('g-lanes').innerHTML = m.lanes;
  $('g-edges').innerHTML = m.edges;
  $('g-nodes').innerHTML = m.nodes;
  applyView();
  renderPanel();
}
function applyView() {
  $('vp').setAttribute('transform', `translate(${view.x},${view.y}) scale(${view.k})`);
  $('zp').textContent = Math.round(view.k * 100) + '%';
}
function bbox() {
  if (!S.nodes.length) return {x: 0, y: 0, w: 400, h: 200};
  let x0 = 1e9, y0 = 1e9, x1 = -1e9, y1 = -1e9;
  for (const n of S.nodes) { x0 = Math.min(x0, n.x); y0 = Math.min(y0, n.y); x1 = Math.max(x1, n.x + BW); y1 = Math.max(y1, n.y + BH); }
  const pad = LANE_PAD + LBL + 30;  // room for lanes and loop-back edges
  return {x: x0 - pad, y: y0 - pad, w: x1 - x0 + 2 * pad, h: y1 - y0 + 2 * pad};
}
function fit() {
  const r = $('canvas').getBoundingClientRect(), b = bbox();
  if (!r.width || !r.height) return;
  const k = Math.min(1.2, Math.max(0.1, Math.min(r.width / b.w, r.height / b.h)));
  view = {k, x: (r.width - b.w * k) / 2 - b.x * k, y: (r.height - b.h * k) / 2 - b.y * k};
  applyView();
}
function zoomAt(f, cx, cy) {
  const r = $('canvas').getBoundingClientRect();
  if (cx == null) { cx = r.width / 2; cy = r.height / 2; }
  const k = Math.max(0.1, Math.min(5, view.k * f));
  view.x = cx - (cx - view.x) * (k / view.k);
  view.y = cy - (cy - view.y) * (k / view.k);
  view.k = k; applyView();
}
function toGraph(ev) {
  const r = $('canvas').getBoundingClientRect();
  return [(ev.clientX - r.left - view.x) / view.k, (ev.clientY - r.top - view.y) / view.k];
}
function syncButtons() {
  $('b-undo').disabled = !undoStack.length;
  $('b-redo').disabled = !redoStack.length;
  $('b-del').disabled = !sel.size;
  $('b-dir').textContent = S ? (S.direction === 'TB' ? 'TB' : 'LR') : 'LR';
  $('b-lanes').classList.toggle('on', opt.lanes);
  $('b-snap').classList.toggle('on', opt.snap);
  $('b-curve').classList.toggle('on', opt.curve);
  $('canvas').classList.toggle('nogrid', !opt.snap);
}
function toast(msg) {
  const t = $('toast'); t.textContent = msg; t.classList.add('on');
  clearTimeout(toast._t); toast._t = setTimeout(() => t.classList.remove('on'), 1800);
}

// ── Side panel ───────────────────────────────────────────────────────────
const selNodes = () => [...sel].filter(k => k[0] === 'n').map(k => nodeById(k.slice(2))).filter(Boolean);
const selEdges = () => [...sel].filter(k => k[0] === 'e').map(k => +k.slice(2)).filter(i => S.edges[i]);
function renderPanel() {
  syncButtons();
  const P = $('panel');
  if (P.contains(document.activeElement) && document.activeElement.matches('input,textarea,select')) return;
  const ns = selNodes(), es = selEdges();
  const groupOpts = `<datalist id="dl-groups">${Object.keys(S.groups).map(g => `<option value="${esc(g)}">`).join('')}</datalist>`;
  let h = '';
  if (ns.length === 1 && !es.length) {
    const n = ns[0];
    const ups = S.edges.filter(e => e.to === n.id).map(e => nodeById(e.from)).filter(Boolean);
    const downs = S.edges.filter(e => e.from === n.id).map(e => nodeById(e.to)).filter(Boolean);
    const link = x => `<a href="#" data-goto="${esc(x.id)}">${esc(x.name)}</a>`;
    h = `<h3>Rule</h3>
      <label>Name</label><input type="text" id="p-name" value="${esc(n.name)}"><div class="err" id="p-name-err"></div>
      <label>Group</label><input type="text" id="p-group" list="dl-groups" value="${esc(n.group)}">${groupOpts}
      <label>Colour</label><div class="row" style="margin-top:0"><input type="color" id="p-color" value="${n.stroke}">
        <button class="cbtn" id="p-color-grp" title="Apply this colour to every rule in the group">Apply to group</button></div>
      <label>Inputs <span class="muted" style="text-transform:none">(one per line)</span></label><textarea id="p-inputs">${esc(n.inputs.join('\n'))}</textarea>
      <label>Outputs <span class="muted" style="text-transform:none">(one per line)</span></label><textarea id="p-outputs">${esc(n.outputs.join('\n'))}</textarea>
      <label>Shell</label><textarea id="p-shell">${esc(n.shell)}</textarea>
      <label>Upstream</label><div>${ups.length ? ups.map(link).join(', ') : '<span class="muted">none</span>'}</div>
      <label>Downstream</label><div>${downs.length ? downs.map(link).join(', ') : '<span class="muted">none</span>'}</div>
      <div class="row" style="margin-top:14px"><button class="cbtn" id="p-dup">⧉ Duplicate</button><button class="cbtn danger" id="p-del">✕ Delete rule</button></div>`;
  } else if (es.length === 1 && !ns.length) {
    const e = S.edges[es[0]], a = nodeById(e.from), b = nodeById(e.to);
    h = `<h3>Connection</h3><p><b>${esc(a.name)}</b> → <b>${esc(b.name)}</b></p>
      <div class="row"><button class="cbtn" id="p-rev">⇄ Reverse</button><button class="cbtn danger" id="p-del">✕ Delete</button></div>`;
  } else if (sel.size) {
    h = `<h3>${ns.length} rule${ns.length !== 1 ? 's' : ''}${es.length ? `, ${es.length} connection${es.length !== 1 ? 's' : ''}` : ''} selected</h3>`;
    if (ns.length) h += `<label>Set group</label><input type="text" id="p-mgroup" list="dl-groups" placeholder="group name">${groupOpts}
      <label>Set colour</label><input type="color" id="p-mcolor" value="${ns[0].stroke}">
      <label>Arrange</label><div class="row" style="margin-top:0">
        <button class="cbtn" id="p-alh" title="Align on a row">⇹ Row</button>
        <button class="cbtn" id="p-alv" title="Align in a column">⇕ Column</button>
        <button class="cbtn" id="p-dist" title="Distribute evenly">⋯ Distribute</button></div>`;
    h += `<div class="row" style="margin-top:14px"><button class="cbtn danger" id="p-del">✕ Delete selection</button></div>`;
  } else {
    h = `<h3>${S.nodes.length} rules · ${S.edges.length} connections</h3>
      <p class="muted">Select a rule or connection to edit it.</p>
      <label>How to</label>
      <table>
        <tr><td>Move</td><td>drag a rule (snaps to grid)</td></tr>
        <tr><td>Select</td><td>click · <kbd>Shift</kbd>+click · <kbd>Shift</kbd>+drag box</td></tr>
        <tr><td>Group</td><td>click a lane title to select it</td></tr>
        <tr><td>Connect</td><td>drag from the ○ handle onto another rule</td></tr>
        <tr><td>Rename</td><td>double-click a rule</td></tr>
        <tr><td>Add</td><td>double-click empty canvas</td></tr>
        <tr><td>Pan</td><td>drag empty canvas</td></tr>
        <tr><td>Zoom</td><td>mouse wheel · <kbd>+</kbd>/<kbd>−</kbd> · <kbd>F</kbd> fit</td></tr>
        <tr><td>Delete</td><td><kbd>Del</kbd> / <kbd>⌫</kbd></td></tr>
        <tr><td>Nudge</td><td>arrow keys (<kbd>Shift</kbd> = 10×)</td></tr>
        <tr><td>Undo</td><td><kbd>Ctrl</kbd>+<kbd>Z</kbd> · redo <kbd>Ctrl</kbd>+<kbd>Shift</kbd>+<kbd>Z</kbd></td></tr>
        <tr><td>All</td><td><kbd>Ctrl</kbd>+<kbd>A</kbd></td></tr>
      </table>
      <label>Groups</label><ul>${Object.keys(S.groups).filter(g => S.nodes.some(n => n.group === g))
        .map(g => `<li><a href="#" data-selgroup="${esc(g)}">${esc(g)}</a> <span class="muted">(${S.nodes.filter(n => n.group === g).length})</span></li>`).join('')}</ul>`;
  }
  P.innerHTML = h;
  bindPanel();
}
function bindPanel() {
  const on = (id, ev, fn) => { const el = $(id); if (el) el.addEventListener(ev, fn); };
  const ns = selNodes();
  // single rule fields: snapshot once on focus, apply live on input
  let pre = null;
  const live = (id, apply) => {
    on(id, 'focus', () => { pre = snapshot(); });
    on(id, 'input', e => { apply(e.target.value); render(); });
    on(id, 'change', () => { if (pre && pre !== snapshot()) pushUndo(pre); pre = null; renderPanelLater(); });
  };
  if (ns.length === 1) {
    const n = ns[0];
    on('p-name', 'focus', () => { pre = snapshot(); });
    on('p-name', 'input', e => {
      const v = e.target.value.trim(), clash = S.nodes.some(x => x !== n && x.name === v);
      $('p-name-err').textContent = !v ? 'Name cannot be empty' : clash ? 'Another rule already has this name' : '';
      if (v && !clash) { n.name = v; render(); }
    });
    on('p-name', 'change', () => { if (pre && pre !== snapshot()) pushUndo(pre); pre = null; renderPanelLater(); });
    live('p-group', v => { v = v.trim(); if (!v) return; const g = ensureGroup(v); n.group = v; Object.assign(n, {fill: g.fill, stroke: g.stroke, text: g.text}); });
    live('p-color', v => Object.assign(n, colorsFromStroke(v), {bg: undefined}));
    live('p-inputs', v => { n.inputs = v.split('\n').map(s => s.trim()).filter(Boolean); });
    live('p-outputs', v => { n.outputs = v.split('\n').map(s => s.trim()).filter(Boolean); });
    live('p-shell', v => { n.shell = v; });
    on('p-color-grp', 'click', () => {
      pushUndo(); const c = colorsFromStroke(n.stroke);
      S.groups[n.group] = c;
      S.nodes.filter(x => x.group === n.group).forEach(x => Object.assign(x, {fill: c.fill, stroke: c.stroke, text: c.text}));
      render();
    });
    on('p-dup', 'click', duplicateSel);
  }
  if (ns.length > 1) {
    on('p-mgroup', 'change', e => {
      const v = e.target.value.trim(); if (!v) return;
      pushUndo(); const g = ensureGroup(v);
      ns.forEach(n => Object.assign(n, {group: v, fill: g.fill, stroke: g.stroke, text: g.text}));
      render();
    });
    on('p-mcolor', 'focus', () => { pre = snapshot(); });
    on('p-mcolor', 'input', e => { const c = colorsFromStroke(e.target.value); ns.forEach(n => Object.assign(n, {fill: c.fill, stroke: c.stroke, text: c.text})); render(); });
    on('p-mcolor', 'change', () => { if (pre) pushUndo(pre); pre = null; });
    on('p-alh', 'click', () => { pushUndo(); const y = Math.round(ns.reduce((s, n) => s + n.y, 0) / ns.length); ns.forEach(n => n.y = y); render(); });
    on('p-alv', 'click', () => { pushUndo(); const x = Math.round(ns.reduce((s, n) => s + n.x, 0) / ns.length); ns.forEach(n => n.x = x); render(); });
    on('p-dist', 'click', () => {
      pushUndo();
      const xs = ns.map(n => n.x), ys = ns.map(n => n.y);
      const horiz = Math.max(...xs) - Math.min(...xs) >= Math.max(...ys) - Math.min(...ys);
      const k = horiz ? 'x' : 'y', sorted = ns.slice().sort((a, b) => a[k] - b[k]);
      const lo = sorted[0][k], hi = sorted[sorted.length - 1][k];
      sorted.forEach((n, i) => n[k] = Math.round(lo + (hi - lo) * i / (sorted.length - 1 || 1)));
      render();
    });
  }
  on('p-rev', 'click', () => { const i = selEdges()[0]; pushUndo(); const e = S.edges[i]; [e.from, e.to] = [e.to, e.from]; render(); });
  on('p-del', 'click', deleteSel);
  $('panel').querySelectorAll('[data-goto]').forEach(a => a.addEventListener('click', ev => {
    ev.preventDefault(); sel = new Set(['n:' + a.dataset.goto]); render(); }));
  $('panel').querySelectorAll('[data-selgroup]').forEach(a => a.addEventListener('click', ev => {
    ev.preventDefault(); selectGroup(a.dataset.selgroup); }));
}
function renderPanelLater() { setTimeout(() => { if (!$('panel').contains(document.activeElement) ||
  !document.activeElement.matches('input,textarea,select')) renderPanel(); }, 0); }
function selectGroup(g) { sel = new Set(S.nodes.filter(n => n.group === g).map(n => 'n:' + n.id)); render(); }

// ── Editing operations ───────────────────────────────────────────────────
function addNode(x, y, rename = true) {
  pushUndo();
  const g = S.groups['Other'] ? 'Other' : (Object.keys(S.groups)[0] || 'Other'), gm = ensureGroup(g);
  const n = {id: newId(), name: uniqueName('new_rule'), group: g, fill: gm.fill, stroke: gm.stroke, text: gm.text,
             inputs: [], outputs: [], shell: ''};
  if (x == null) {
    const r = $('canvas').getBoundingClientRect();
    x = (r.width / 2 - view.x) / view.k - BW / 2; y = (r.height / 2 - view.y) / view.k - BH / 2;
  }
  n.x = snapV(x); n.y = snapV(y);
  S.nodes.push(n);
  sel = new Set(['n:' + n.id]);
  render();
  if (rename) startRename(n);
}
function deleteSel() {
  if (!sel.size) return;
  pushUndo();
  const dn = new Set(selNodes().map(n => n.id)), de = new Set(selEdges());
  S.edges = S.edges.filter((e, i) => !de.has(i) && !dn.has(e.from) && !dn.has(e.to));
  S.nodes = S.nodes.filter(n => !dn.has(n.id));
  sel.clear(); render();
}
function duplicateSel() {
  const ns = selNodes(); if (!ns.length) return;
  pushUndo();
  const map = new Map(), out = new Set();
  for (const n of ns) {
    const c = JSON.parse(JSON.stringify(n));
    c.id = newId(); c.name = uniqueName(n.name + '_copy'); c.x += 30; c.y += 30;
    S.nodes.push(c); map.set(n.id, c.id); out.add('n:' + c.id);
  }
  S.edges.filter(e => map.has(e.from) && map.has(e.to)).forEach(e => S.edges.push({from: map.get(e.from), to: map.get(e.to)}));
  sel = out; render();
}
function connect(a, b) {
  if (a === b || S.edges.some(e => e.from === a && e.to === b)) return false;
  pushUndo(); S.edges.push({from: a, to: b}); return true;
}
const snapV = v => opt.snap ? Math.round(v / 10) * 10 : Math.round(v);

// ── Inline rename ────────────────────────────────────────────────────────
let renaming = null;
function startRename(n) {
  const inp = $('rename');
  renaming = {n, pre: snapshot()};
  Object.assign(inp.style, {display: 'block', left: (n.x * view.k + view.x) + 'px', top: (n.y * view.k + view.y) + 'px',
    width: BW * view.k + 'px', height: BH * view.k + 'px', fontSize: Math.max(10, 12 * view.k) + 'px'});
  inp.value = n.name; inp.focus(); inp.select();
}
function endRename(commit) {
  if (!renaming) return;
  const inp = $('rename'), {n, pre} = renaming, v = inp.value.trim();
  renaming = null; inp.style.display = 'none';
  if (commit && v && v !== n.name) {
    if (S.nodes.some(x => x !== n && x.name === v)) { toast('A rule named "' + v + '" already exists'); return; }
    undoStack.push(pre); redoStack.length = 0; n.name = v;
  }
  render();
}
$('rename').addEventListener('keydown', e => { e.stopPropagation();
  if (e.key === 'Enter') endRename(true); if (e.key === 'Escape') endRename(false); });
$('rename').addEventListener('blur', () => endRename(true));

// ── Pointer interaction ──────────────────────────────────────────────────
let drag = null;
const canvas = $('canvas'), tip = $('tip');
canvas.addEventListener('pointerdown', ev => {
  if (ev.button !== 0 && ev.button !== 1) return;
  if (renaming) endRename(true);
  const t = ev.target, [gx, gy] = toGraph(ev);
  const port = t.closest && t.closest('[data-port]'), nodeEl = t.closest && t.closest('[data-node]');
  const edgeEl = t.closest && t.closest('[data-edge]'), laneEl = t.closest && t.closest('[data-group]');
  hideTip();
  if (ev.button === 1) { drag = {type: 'pan', sx: ev.clientX, sy: ev.clientY, vx: view.x, vy: view.y}; canvas.classList.add('panning'); }
  else if (port) {
    const n = nodeById(port.dataset.port);
    drag = {type: 'link', from: n.id, sx: +port.getAttribute('cx') + n.x, sy: +port.getAttribute('cy') + n.y};
  } else if (nodeEl) {
    const id = nodeEl.dataset.node, key = 'n:' + id;
    if (ev.shiftKey || ev.ctrlKey || ev.metaKey) { sel.has(key) ? sel.delete(key) : sel.add(key); render(); if (!sel.has(key)) return; }
    else if (!sel.has(key)) { sel = new Set([key]); render(); }
    const moving = selNodes();
    drag = {type: 'move', gx, gy, pre: snapshot(), moved: false, anchor: nodeById(id),
            start: new Map(moving.map(n => [n.id, [n.x, n.y]]))};
  } else if (edgeEl) {
    const key = 'e:' + edgeEl.dataset.edge;
    if (ev.shiftKey || ev.ctrlKey || ev.metaKey) sel.has(key) ? sel.delete(key) : sel.add(key);
    else sel = new Set([key]);
    render(); return;
  } else if (laneEl) {
    if (ev.shiftKey) S.nodes.filter(n => n.group === laneEl.dataset.group).forEach(n => sel.add('n:' + n.id));
    else selectGroup(laneEl.dataset.group);
    render();
    const moving = selNodes();
    drag = {type: 'move', gx, gy, pre: snapshot(), moved: false, anchor: moving[0],
            start: new Map(moving.map(n => [n.id, [n.x, n.y]]))};
  } else if (ev.shiftKey) {
    drag = {type: 'box', gx, gy, base: new Set(sel)};
  } else {
    drag = {type: 'pan', sx: ev.clientX, sy: ev.clientY, vx: view.x, vy: view.y, clear: true};
    canvas.classList.add('panning');
  }
  canvas.setPointerCapture(ev.pointerId);
});
canvas.addEventListener('pointermove', ev => {
  if (!drag) { maybeTip(ev); return; }
  const [gx, gy] = toGraph(ev);
  if (drag.type === 'pan') {
    if (Math.abs(ev.clientX - drag.sx) + Math.abs(ev.clientY - drag.sy) > 3) drag.clear = false;
    view.x = drag.vx + ev.clientX - drag.sx; view.y = drag.vy + ev.clientY - drag.sy; applyView();
  } else if (drag.type === 'move') {
    let dx = gx - drag.gx, dy = gy - drag.gy;
    if (!drag.moved && Math.abs(dx) + Math.abs(dy) < 3 / view.k) return;
    drag.moved = true;
    const a = drag.start.get(drag.anchor.id);
    dx = snapV(a[0] + dx) - a[0]; dy = snapV(a[1] + dy) - a[1];
    for (const [id, [x, y]] of drag.start) { const n = nodeById(id); n.x = x + dx; n.y = y + dy; }
    const m = svgMarkup(false);
    $('g-lanes').innerHTML = m.lanes; $('g-edges').innerHTML = m.edges; $('g-nodes').innerHTML = m.nodes;
  } else if (drag.type === 'link') {
    const hover = document.elementFromPoint(ev.clientX, ev.clientY), tgt = hover && hover.closest('[data-node]');
    const tn = tgt && nodeById(tgt.dataset.node);
    let ex = gx, ey = gy;
    if (tn && tn.id !== drag.from) { ex = tn.x + BW / 2; ey = tn.y + BH / 2; }
    $('g-over').innerHTML = `<path d="M${drag.sx},${drag.sy} L${ex},${ey}" stroke="#2563eb" stroke-width="1.6" stroke-dasharray="4,3" fill="none" marker-end="url(#arrs)" pointer-events="none"/>` +
      (tn && tn.id !== drag.from ? `<rect x="${tn.x - 3}" y="${tn.y - 3}" width="${BW + 6}" height="${BH + 6}" rx="9" fill="none" stroke="#2563eb" stroke-width="2" pointer-events="none"/>` : '');
  } else if (drag.type === 'box') {
    const x0 = Math.min(gx, drag.gx), y0 = Math.min(gy, drag.gy), x1 = Math.max(gx, drag.gx), y1 = Math.max(gy, drag.gy);
    $('g-over').innerHTML = `<rect x="${x0}" y="${y0}" width="${x1 - x0}" height="${y1 - y0}" fill="rgba(37,99,235,.08)" stroke="#2563eb" stroke-width="${1 / view.k}" stroke-dasharray="4,3" pointer-events="none"/>`;
    sel = new Set(drag.base);
    S.nodes.forEach(n => { if (n.x < x1 && n.x + BW > x0 && n.y < y1 && n.y + BH > y0) sel.add('n:' + n.id); });
    $('g-nodes').innerHTML = svgMarkup(false).nodes;
  }
});
function endDrag(ev) {
  if (!drag) return;
  const d = drag; drag = null;
  canvas.classList.remove('panning');
  $('g-over').innerHTML = '';
  if (d.type === 'pan' && d.clear && sel.size) { sel.clear(); render(); }
  else if (d.type === 'move' && d.moved) { pushUndo(d.pre); render(); }
  else if (d.type === 'link' && ev) {
    const hover = document.elementFromPoint(ev.clientX, ev.clientY), tgt = hover && hover.closest('[data-node]');
    if (tgt) { if (connect(d.from, tgt.dataset.node)) { sel = new Set(['e:' + (S.edges.length - 1)]); render(); } }
    else {  // dropped on empty canvas → create a new downstream rule there
      const [gx, gy] = toGraph(ev);
      addNode(gx - BW / 2, gy - BH / 2, false);
      const nn = S.nodes[S.nodes.length - 1];
      S.edges.push({from: d.from, to: nn.id});
      render(); startRename(nn);
    }
  } else if (d.type === 'box') renderPanel();
}
canvas.addEventListener('pointerup', endDrag);
canvas.addEventListener('pointercancel', () => endDrag(null));
canvas.addEventListener('dblclick', ev => {
  // Hit-test geometrically: the first click re-renders, so ev.target may be stale.
  const [gx, gy] = toGraph(ev);
  const hit = S.nodes.slice().reverse().find(n => gx >= n.x && gx <= n.x + BW && gy >= n.y && gy <= n.y + BH);
  if (hit) { startRename(hit); return; }
  const under = document.elementFromPoint(ev.clientX, ev.clientY);
  if (under && under.closest('[data-edge],[data-group]')) return;
  addNode(gx - BW / 2, gy - BH / 2);
});
canvas.addEventListener('wheel', ev => {
  ev.preventDefault();
  const r = canvas.getBoundingClientRect();
  zoomAt(Math.exp(-ev.deltaY * (ev.deltaMode ? 0.05 : 0.0015)), ev.clientX - r.left, ev.clientY - r.top);
}, {passive: false});
canvas.addEventListener('pointerleave', hideTip);
function maybeTip(ev) {
  const el = ev.target.closest && ev.target.closest('[data-node]');
  if (!el) { hideTip(); return; }
  const n = nodeById(el.dataset.node); if (!n) return;
  const outs = n.outputs.slice(0, 3).join('<br>') || '—';
  tip.innerHTML = `<strong>${esc(n.name)}</strong><span style="opacity:.7">${esc(n.group)}</span><br>${outs.split('<br>').map(esc).join('<br>')}`;
  tip.style.left = Math.min(ev.clientX + 14, innerWidth - 310) + 'px'; tip.style.top = (ev.clientY + 16) + 'px';
  tip.classList.add('on');
}
function hideTip() { tip.classList.remove('on'); }

// ── Keyboard ─────────────────────────────────────────────────────────────
document.addEventListener('keydown', e => {
  const typing = e.target.matches && e.target.matches('input,textarea,select,[contenteditable="true"]');
  const mod = e.ctrlKey || e.metaKey;
  if (mod && e.key.toLowerCase() === 'z' && !typing) { e.preventDefault(); e.shiftKey ? redo() : undo(); return; }
  if (mod && e.key.toLowerCase() === 'y' && !typing) { e.preventDefault(); redo(); return; }
  if (typing) return;
  if (mod && e.key.toLowerCase() === 'a') { e.preventDefault(); sel = new Set(S.nodes.map(n => 'n:' + n.id)); render(); return; }
  if (mod && e.key.toLowerCase() === 'd') { e.preventDefault(); duplicateSel(); return; }
  if (e.key === 'Delete' || e.key === 'Backspace') { e.preventDefault(); deleteSel(); return; }
  if (e.key === 'Escape') { sel.clear(); render(); return; }
  if (e.key === 'F2' || e.key === 'Enter') { const ns = selNodes(); if (ns.length === 1) { e.preventDefault(); startRename(ns[0]); } return; }
  if (e.key === 'f' || e.key === 'F') { fit(); return; }
  if (e.key === '+' || e.key === '=') { zoomAt(1.2); return; }
  if (e.key === '-' || e.key === '_') { zoomAt(1 / 1.2); return; }
  const arrows = {ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1]};
  if (arrows[e.key] && selNodes().length) {
    e.preventDefault();
    const step = e.shiftKey ? 10 : (opt.snap ? 10 : 1), [dx, dy] = arrows[e.key];
    const now = Date.now();
    if (!keydown_t || now - keydown_t > 600) pushUndo();   // one undo step per burst
    keydown_t = now;
    selNodes().forEach(n => { n.x += dx * step; n.y += dy * step; });
    render();
  }
});
let keydown_t = 0;

// ── Toolbar ──────────────────────────────────────────────────────────────
const btn = (id, fn) => $(id).addEventListener('click', fn);
btn('b-add', () => addNode());
btn('b-del', deleteSel);
btn('b-undo', undo);
btn('b-redo', redo);
btn('b-layout', () => { pushUndo(); autoLayout(); render(); fit(); });
btn('b-dir', () => { pushUndo(); S.direction = S.direction === 'TB' ? 'LR' : 'TB'; autoLayout(); render(); fit(); });
btn('b-lanes', () => { opt.lanes = !opt.lanes; render(); });
btn('b-snap', () => { opt.snap = !opt.snap; syncButtons(); });
btn('b-curve', () => { opt.curve = !opt.curve; render(); });
btn('b-zin', () => zoomAt(1.2));
btn('b-zout', () => zoomAt(1 / 1.2));
btn('b-fit', fit);
btn('b-panel', () => { $('panel').classList.toggle('closed'); $('b-panel').classList.toggle('on'); });
btn('b-svg', dlSvg);
btn('b-png', dlPng);
btn('b-json', () => download(new Blob([JSON.stringify(serialize(), null, 2)], {type: 'application/json'}), fileBase() + '.json'));
btn('b-load', () => $('f-load').click());
btn('b-smk', dlCode);
btn('b-html', () => download(new Blob([getHtml()], {type: 'text/html'}), fileBase() + '.html'));
$('f-load').addEventListener('change', async e => {
  const f = e.target.files[0]; if (!f) return;
  try { const d = JSON.parse(await f.text()); pushUndo(); loadData(d); toast('Loaded ' + f.name); }
  catch (err) { toast('Could not load JSON: ' + err.message); }
  e.target.value = '';
});
$('title').addEventListener('focus', () => { $('title')._pre = snapshot(); });
$('title').addEventListener('keydown', e => { if (e.key === 'Enter') { e.preventDefault(); $('title').blur(); } });
$('title').addEventListener('blur', () => {
  const v = $('title').textContent.trim() || 'Workflow';
  if (v !== S.title) { pushUndo($('title')._pre); S.title = v; document.title = v; }
  $('title').textContent = S.title;
});

// ── Export ───────────────────────────────────────────────────────────────
function fileBase() { return (S.title || 'workflow').trim().replace(/[^A-Za-z0-9_.-]+/g, '_') || 'workflow'; }
function download(blob, name) {
  const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name;
  document.body.appendChild(a); a.click(); document.body.removeChild(a);
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}
function exportSvgString() {
  const b = bbox(), m = svgMarkup(true), TH = 34;
  const font = 'system-ui,-apple-system,Segoe UI,Helvetica,Arial,sans-serif';
  return `<svg xmlns="http://www.w3.org/2000/svg" width="${Math.ceil(b.w)}" height="${Math.ceil(b.h + TH)}" ` +
    `viewBox="${b.x} ${b.y - TH} ${Math.ceil(b.w)} ${Math.ceil(b.h + TH)}">` +
    `<rect x="${b.x}" y="${b.y - TH}" width="100%" height="100%" fill="#ffffff"/>` +
    `<defs><marker id="arr" markerWidth="7" markerHeight="7" refX="7" refY="3.5" orient="auto"><polygon points="0 0,7 3.5,0 7" fill="#8a96ad"/></marker>` +
    `<marker id="arrd" markerWidth="7" markerHeight="7" refX="7" refY="3.5" orient="auto"><polygon points="0 0,7 3.5,0 7" fill="#b0a0d4"/></marker></defs>` +
    `<text x="${b.x + b.w / 2}" y="${b.y - TH + 22}" text-anchor="middle" font-family="${font}" font-size="16" font-weight="700" fill="#1e2535">${esc(S.title)}</text>` +
    m.lanes + m.edges + m.nodes + `</svg>`;
}
function dlSvg() { download(new Blob([exportSvgString()], {type: 'image/svg+xml'}), fileBase() + '.svg'); }
function dlPng() {
  const s = exportSvgString(), w = +s.match(/width="(\d+)"/)[1], h = +s.match(/height="(\d+)"/)[1];
  const url = URL.createObjectURL(new Blob([s], {type: 'image/svg+xml'})), img = new Image();
  img.onload = () => {
    const c = document.createElement('canvas'), sc = 2;
    c.width = w * sc; c.height = h * sc;
    const ctx = c.getContext('2d'); ctx.scale(sc, sc); ctx.fillStyle = '#fff'; ctx.fillRect(0, 0, w, h);
    ctx.drawImage(img, 0, 0, w, h); URL.revokeObjectURL(url);
    c.toBlob(b => b && download(b, fileBase() + '.png'));
  };
  img.onerror = () => { URL.revokeObjectURL(url); toast('PNG export failed'); };
  img.src = url;
}
function pyStr(s) { return '"' + String(s).replace(/\\/g, '\\\\').replace(/"/g, '\\"') + '"'; }
function snakefileText() {
  const ident = n => n.name.replace(/[^A-Za-z0-9_]/g, '_').replace(/^(\d)/, '_$1');
  const used = new Map(); const id = new Map();
  for (const n of S.nodes) { let b = ident(n) || 'rule', v = b, i = 2; while (used.has(v)) v = b + '_' + i++; used.set(v, 1); id.set(n.id, v); }
  const outs = n => n.outputs.length ? n.outputs : [`results/${id.get(n.id)}.done`];
  const sinks = S.nodes.filter(n => !S.edges.some(e => e.from === n.id));
  let t = `# Snakefile skeleton exported from the Snakemake Pipeline Visualizer\n# Title: ${S.title}\n` +
          `# Rule wiring follows the edited diagram; review paths and commands before running.\n\n`;
  t += `rule all:\n    input:\n` + sinks.map(n => `        rules.${id.get(n.id)}.output,`).join('\n') + '\n\n';
  const ordered = S.nodes.slice().sort((a, b) => (a.x + a.y * 0.001) - (b.x + b.y * 0.001));
  for (const n of ordered) {
    const ups = S.edges.filter(e => e.to === n.id).map(e => nodeById(e.from)).filter(Boolean);
    t += `# group: ${n.group}\nrule ${id.get(n.id)}:\n`;
    const inLines = ups.map(u => `rules.${id.get(u.id)}.output,`);
    if (!ups.length) n.inputs.forEach(p => inLines.push(pyStr(p) + ','));
    if (inLines.length) t += `    input:\n` + inLines.map(l => '        ' + l).join('\n') + '\n';
    t += `    output:\n` + outs(n).map(p => '        ' + pyStr(p) + ',').join('\n') + '\n';
    let sh = (n.shell || '').trim();
    if (!sh) sh = '"touch {output}"';
    else if (!/^(["']|r["']|f["'])/.test(sh)) sh = pyStr(sh);
    t += `    shell:\n        ${sh.replace(/\n/g, '\n        ')}\n\n`;
  }
  return t;
}
function dlCode() { download(new Blob([snakefileText()], {type: 'application/octet-stream'}), 'Snakefile'); }
function getHtml() {
  const d = JSON.stringify(serialize()).replace(/</g, '\\u003c');
  const clone = document.documentElement.cloneNode(true);
  clone.querySelector('#graph-data').textContent = d;
  clone.querySelector('#title').textContent = S.title;
  clone.querySelector('title').textContent = S.title;
  ['#g-lanes', '#g-edges', '#g-nodes', '#g-over', '#panel'].forEach(q => clone.querySelector(q).innerHTML = '');
  clone.querySelector('#tip').className = '';
  return '<!DOCTYPE html>\n' + clone.outerHTML;
}
// API for the host page (index.html delegates to these)
window.zBy = d => zoomAt(d > 0 ? 1 + d : 1 / (1 - d));
window.zReset = fit;
window.dlSvg = dlSvg; window.dlPng = dlPng; window.dlCode = dlCode; window.getHtml = getHtml;

// ── Boot ─────────────────────────────────────────────────────────────────
(function boot() {
  const embedded = window.self !== window.top;
  if (embedded) { document.body.style.height = '680px'; document.body.classList.add('embedded'); }
  let raw = {};
  try { raw = JSON.parse($('graph-data').textContent); } catch (_) {}
  loadData(raw);
  loadData._fitted = !!raw.view;
  new ResizeObserver(() => { if (!loadData._fitted && S.nodes.length) { fit(); loadData._fitted = true; } }).observe(canvas);
  if (embedded) try { window.parent.postMessage({type: 'snakeviz-rendered', height: 680}, '*'); } catch (_) {}
})();
</script>
</body>
</html>
'''


# ════════════════════════════════════════════════════════════════════════════
# 8. PUBLIC API (called from JavaScript via Pyodide)
# ════════════════════════════════════════════════════════════════════════════

_last_node_count = 0
_last_edge_count = 0


def visualize_string(content: str, title: str = 'Workflow',
                     direction: str = 'LR') -> str:
    """
    Main entry point for browser / Pyodide use.
    Takes raw Snakefile text, returns a complete standalone HTML string.
    direction: 'LR' (left-to-right, default) or 'TB' (top-to-bottom).
    """
    global _last_node_count, _last_edge_count

    if not title:
        title = 'Workflow'
    if direction not in ('LR', 'TB'):
        direction = 'LR'

    rules, order = parse_rules_from_string(content)
    if len(rules) < 2:
        rules, order = synthesise_from_string(content)
    if not rules:
        raise ValueError(
            "No rules or output paths found. "
            "Please check that this is a valid Snakefile."
        )

    edges  = infer_edges(rules, order)
    groups = {n: classify(n, rules[n].get('shell', '')) for n in rules}
    pos    = topo_layout(rules, edges, order)

    _last_node_count = len(rules)
    _last_edge_count = len(edges)

    return build_html(rules, edges, pos, title, groups, direction)


def visualize_mermaid_string(content: str, title: str = 'Workflow',
                             direction: str = 'LR') -> str:
    """
    Like visualize_string but returns a Mermaid.js / Excalidraw-styled HTML.
    """
    global _last_node_count, _last_edge_count

    if not title:
        title = 'Workflow'
    if direction not in ('LR', 'TB'):
        direction = 'LR'

    rules, order = parse_rules_from_string(content)
    if len(rules) < 2:
        rules, order = synthesise_from_string(content)
    if not rules:
        raise ValueError(
            "No rules or output paths found. "
            "Please check that this is a valid Snakefile."
        )

    edges  = infer_edges(rules, order)
    groups = {n: classify(n, rules[n].get('shell', '')) for n in rules}

    _last_node_count = len(rules)
    _last_edge_count = len(edges)

    mermaid_def = _build_mermaid_def(rules, edges, groups, order, direction)
    return _build_mermaid_html(mermaid_def, title)


def visualize_editor_string(content: str, title: str = 'Workflow',
                            direction: str = 'LR') -> str:
    """
    Like visualize_string but returns an interactive, editable diagram:
    draggable nodes, add / rename / delete rules, draw / delete connections,
    undo / redo, auto-layout, and SVG / PNG / JSON / Snakefile export.
    """
    global _last_node_count, _last_edge_count

    if not title:
        title = 'Workflow'
    if direction not in ('LR', 'TB'):
        direction = 'LR'

    rules, order = parse_rules_from_string(content)
    if len(rules) < 2:
        rules, order = synthesise_from_string(content)
    if not rules:
        raise ValueError(
            "No rules or output paths found. "
            "Please check that this is a valid Snakefile."
        )

    edges  = infer_edges(rules, order)
    groups = {n: classify(n, rules[n].get('shell', '')) for n in rules}

    _last_node_count = len(rules)
    _last_edge_count = len(edges)

    data = _build_editor_data(rules, edges, groups, order, title, direction)
    return _build_editor_html(data)
