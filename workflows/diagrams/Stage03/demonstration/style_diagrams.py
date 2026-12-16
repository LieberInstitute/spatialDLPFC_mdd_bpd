#!/usr/bin/env python3
"""Style a converted Nextflow DAG and draw a matching, explicitly simplified overview."""
import argparse
import html
import re
import xml.etree.ElementTree as ET
from pathlib import Path

GROUPS = {
    'reference': ('Reference and gene metadata', '#0f766e'),
    'aggregate': ('Pseudobulk creation', '#c76a10'),
    'normalize': ('Normalization and PCA', '#2563eb'),
    'enrichment': ('Marker enrichment', '#7c3aed'),
    'comparison': ('Reference comparisons', '#475569'),
}
# Explicit names avoid nf-metro's automatic process-name abbreviation.
SPECS = {
    'STAGE02_MBV_SPE_INPUT': ('Stage02 annotated MBv SPE', 'reference', False),
    'SUBSET_STAGE02_SPE': ('Subset Stage02 SPE (test only)', 'aggregate', False),
    'CREATE_SZBD_CONTROL_PSEUDOBULK': ('SZBD control pseudobulk', 'reference', False),
    'FILTER_SZBD_CONTROL_GENES': ('SZBD edgeR gene filter', 'reference', False),
    'IMPORT_SZBD_GENE_FILTER': ('Import SZBD gene filter', 'reference', False),
    'UPDATE_PSEUDOBULK_ROWDATA': ('Update MBv gene metadata', 'reference', False),
    'UPDATE_SZBD_PSEUDOBULK_ROWDATA': ('Update SZBD gene metadata', 'reference', False),
    'EXPORT_PSEUDOBULK_ROWDATA': ('TMP rowData CSV export', 'reference', False),
    'PREPARE_PSEUDOBULK': ('Prepare annotation runs', 'aggregate', False),
    'CREATE_PSEUDOBULK': ('MBv count aggregation', 'aggregate', False),
    'NORMALIZE_QC_PSEUDOBULK': ('Normalize, QC and SVG PCA', 'normalize', False),
    'FILTER_NORMALIZE_QC_PSEUDOBULK': ('Filter, renormalize and PCA', 'normalize', False),
    'MARKER_GENE_ENRICHMENT': ('Fit marker enrichment models', 'enrichment', False),
    'FORMAT_MARKER_ENRICHMENT': ('Format enrichment and top markers', 'enrichment', False),
    'PLOT_UNFILTERED_PSEUDOBULK': ('Unfiltered QC / PCA plots', 'normalize', True),
    'PLOT_FILTERED_PSEUDOBULK': ('Filtered QC / PCA plots', 'normalize', True),
    'PLOT_ANNOTATION_PROPORTIONS_PER_SAMPLE': ('Per-sample annotation proportions', 'aggregate', True),
    'PLOT_ANNOTATION_PROPORTIONS_DX_SEX': ('Dx / sex annotation proportions', 'normalize', True),
    'PLOT_ENRICHMENT_VOLCANO': ('Enrichment volcano plots', 'enrichment', True),
    'PLOT_ENRICHMENT_SPATIAL_REGISTRATION': ('MBv spatial registration', 'comparison', True),
    'PLOT_ENRICHMENT_COMPARE_SN_SRT': ('Compare SZBD to spatialDLPFC', 'comparison', True),
}


def detailed(source, target, title, mode):
    text = source.read_text()
    nodes = re.findall(r'^\s*(\w+)\(\[.*?\]\)', text, re.M)
    edges = re.findall(r'^\s*(\w+)\s+-->\|[^|]+\|\s+(\w+)', text, re.M)
    unknown = [node for node in nodes if node.upper() not in SPECS]
    if unknown:
        raise ValueError(f'Add descriptive labels/groups for these new processes: {unknown}')
    if not nodes or not edges:
        raise ValueError('Expected nf-metro converted process nodes and edges')
    # Demonstration view only: omit the temporary export and its terminal edge.
    if mode == 'reference':
        nodes = [n for n in nodes if n.upper() != 'EXPORT_PSEUDOBULK_ROWDATA']
        edges = [(a, b) for a, b in edges if a in nodes and b in nodes]
    # The converter collapses the mixed MBv/SZBD junction and incorrectly
    # assigns the MBv-only proportions task an SZBD input.
    edges = [(a, b) for a, b in edges if not (
        a.upper() == 'UPDATE_SZBD_PSEUDOBULK_ROWDATA' and
        b.upper() == 'PLOT_ANNOTATION_PROPORTIONS_PER_SAMPLE')]
    # Explicit external input, rather than an analysis process.
    nodes.insert(0, 'stage02_mbv_spe_input')
    edges.append(('stage02_mbv_spe_input', 'update_pseudobulk_rowdata'))
    # Separate terminal plot tracks so an unrelated station is not drawn
    # along the enrichment path.
    plot_tracks = {n: f'plot_{i}' for i, n in enumerate(nodes) if SPECS[n.upper()][2]}
    # Keep one routing line for dense exact DAGs. nf-metro's multi-line section
    # router cannot reliably handle all cross-stage dependencies; station colors
    # are applied to the rendered SVG without changing or dropping any edges.
    lines = [f'%%metro title: {title}', '%%metro style: nfcore', '%%metro mode: light',
             '%%metro legend: none', '%%metro line_order: span',
             '%%metro line: dependencies | Dependencies | #94a3b8', '', 'graph LR',
             '    subgraph pipeline [Process dependencies]']
    for node, track in plot_tracks.items():
        lines.insert(6, f'%%metro line: {track} | {SPECS[node.upper()][0]} | #94a3b8')
    for node in nodes:
        lines.append(f'        {node}([{SPECS[node.upper()][0]}])')
    for src, dst in edges:
        lines.append(f'        {src} -->|{plot_tracks.get(dst, "dependencies")}| {dst}')
    lines.append('    end')
    for node in nodes:
        lines.append(f'%%metro process: {node} | ^{node.upper()}$')
        _, group, plot = SPECS[node.upper()]
        lines.append(f'%% Stage03 station group: {node} | {group} | plotting={plot}')
    target.write_text('\n'.join(lines) + '\n')
    return {n.upper() for n in nodes}


def overview(prefix, mode, title, processes):
    """One shared layout/data model produces both the overview SVG and Mermaid source."""
    published = mode == 'published'
    synapse = mode == 'reference'
    # Each row retains the same position in every mode. These are analysis groups,
    # not an assertion of runtime order or every Nextflow dependency.
    rows = [
        ('Resolve the SZBD expression filter', 'reference',
         'Rebuild derives the shared edgeR filter from the protected SZBD control reference' if synapse else
         'Import the GEO filter; use the completed rebuild CSV only when the column is absent',
         [
            ('SZBD pseudobulk', 'Donor x annotation', ['CREATE_SZBD_CONTROL_PSEUDOBULK']),
            ('SZBD edgeR filter', 'Sample AND annotation', ['FILTER_SZBD_CONTROL_GENES']),
            ('Update gene metadata', 'MBv SPE + SZBD pseudobulk', ['UPDATE_PSEUDOBULK_ROWDATA', 'UPDATE_SZBD_PSEUDOBULK_ROWDATA']),
         ] if synapse else [
            ('Import SZBD filter', 'GEO; temporary CSV fallback', ['IMPORT_SZBD_GENE_FILTER']),
            ('Update MBv rowData', 'SZBD.filtered_genes membership', ['UPDATE_PSEUDOBULK_ROWDATA']),
         ], 'Shared gene metadata' if synapse else 'Protected SZBD branch skipped'),
        ('Create annotation-specific pseudobulks', 'aggregate',
         'Domain-SP, Domain-CT, smoothed + low UMI, and Domain-CT without low UMI; SZBD joins when available' if synapse else
         'Domain-SP, Domain-CT, smoothed + low UMI, and Domain-CT without low UMI; no SZBD object is added', [
            ('Prepare MBv annotations', 'SPE / cluster CSV; select / exclude labels', ['PREPARE_PSEUDOBULK']),
            ('Aggregate counts', 'sample_id x annotation; retain nobs', ['CREATE_PSEUDOBULK']),
         ], 'MBv sample proportions'),
        ('Unfiltered normalization and PCA', 'normalize',
         'SVGs come from object rowData; Domain-SP retains the historical group=NULL edgeR behavior', [
            ('Expression filtering, QC, TMM logCPM and SVG PCA',
             '(sample AND annotation) OR SZBD gene set; save the post-PCA RNG state', ['NORMALIZE_QC_PSEUDOBULK']),
         ], 'QC / PCA / silhouette plots'),
        ('Filter pseudobulk groups and recompute PCA', 'normalize',
         'Smoothed + low UMI stops at unfiltered QC; Domain-CT without low UMI uses detected > 7000', [
            ('Detected-gene filtering, renormalization and SVG PCA',
             'Per-run / label thresholds; restore RNG state; retain the existing gene set', ['FILTER_NORMALIZE_QC_PSEUDOBULK']),
         ], 'Filtered QC / PCA plots'),
        ('Marker enrichment and comparisons', 'enrichment',
         'Domain-CT without low UMI stops before enrichment and proportions; reference plots require SZBD results', [
            ('Fit marker models', 'Cluster vs rest; shared correlation', ['MARKER_GENE_ENRICHMENT']),
            ('Format markers', 'eBayes, global BH and top markers', ['FORMAT_MARKER_ENRICHMENT']),
         ], 'Volcano / registration plots'),
    ]
    for _, _, _, cards, _ in rows:
        for _, _, required in cards:
            if not set(required) <= processes:
                raise ValueError(f'Overview does not match current DAG: {required}')
    width, height = 1280, 1270
    esc = html.escape
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
           f'<title id="title">{esc(title)} — overview</title>',
           '<desc id="desc">Analysis groups and final outputs. Plotting branches are summarized. Independent tasks may run concurrently; consult the detailed DAG for exact dependencies.</desc>',
           '<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0 0 L8 4 L0 8" fill="#94a3b8"/></marker></defs>',
           '<rect width="100%" height="100%" fill="white"/>',
           '<style>text{font-family:Inter,Arial,Helvetica,sans-serif;fill:#0f172a}.title{font-size:29px;font-weight:700}.sub{font-size:14px;fill:#475569}.heading{font-size:18px;font-weight:700}.label{font-size:16px;font-weight:600}.note{font-size:13px;fill:#475569}</style>',
           f'<text x="40" y="49" class="title">{esc(title)}</text>',
           '<text x="40" y="79" class="sub">Analysis overview · groups are aligned across modes · independent tasks may run concurrently</text>']
    mmd = [f'%% {title} — simplified overview; group order is not every runtime dependency.', 'flowchart TB']
    for index, (heading, group, note, cards, plots) in enumerate(rows):
        y = 110 + index * 174
        color = GROUPS[group][1]
        out += [f'<rect x="30" y="{y}" width="1220" height="158" rx="12" fill="#f8fafc" stroke="#e2e8f0"/>',
                f'<rect x="30" y="{y+13}" width="5" height="32" rx="2" fill="{color}"/>',
                f'<text x="49" y="{y+31}" class="heading">{esc(heading)}</text>',
                f'<text x="49" y="{y+53}" class="note">{esc(note)}</text>']
        # Four fixed data-card columns plus a distinct gray plotting/status column.
        n = len(cards)
        card_width = 208 if n == 4 else ((884-34)/3 if n == 3 else (430 if n == 2 else 884))
        ids = []
        mmd += [f'    subgraph section{index}["{heading}"]', '        direction LR']
        for j, (label, subtitle, required) in enumerate(cards):
            x = 49 + j * (card_width + 17)
            out += [f'<rect x="{x}" y="{y+70}" width="{card_width}" height="65" rx="8" fill="white" stroke="{color}" stroke-width="1.5"/>',
                    f'<text x="{x+13}" y="{y+96}" class="label">{esc(label)}</text>',
                    f'<text x="{x+13}" y="{y+119}" class="note">{esc(subtitle)}</text>']
            if j:
                out.append(f'<path d="M{x-16} {y+102} H{x-2}" stroke="#94a3b8" marker-end="url(#arrow)"/>')
            node = f's{index}_{j}'; ids.append(node)
            mmd.append(f'        {node}["{label}<br/>{subtitle}"]:::{group}')
        mmd += ['        ' + ' --> '.join(ids), '    end'] if len(ids) > 1 else ['    end']
        out += [f'<rect x="959" y="{y+70}" width="270" height="65" rx="8" fill="#f1f5f9" stroke="#cbd5e1" stroke-dasharray="4 3"/>',
                f'<text x="974" y="{y+96}" class="label" style="fill:#64748b">{esc("Plots / status")}</text>',
                f'<text x="974" y="{y+119}" class="note">{esc(plots)}</text>']
    y = 1000
    out += [f'<text x="40" y="{y}" class="heading">Published outputs</text>',
            f'<text x="40" y="{y+23}" class="note">Each selected run publishes its own objects; plots and enrichment outputs follow separate branches</text>']
    outputs = [('Raw pseudobulks', 'Counts + rowData + nobs'), ('Normalized / filtered', 'QC, SVG PCs and RNG state'), ('Marker enrichment', 'Fits, tables and top genes'), ('Plots / source notes', 'QC, markers and registration')]
    mmd += ['    subgraph outputs["Published outputs"]', '        direction LR']
    for j, (label, subtitle) in enumerate(outputs):
        x = 40 + j * 305
        out += [f'<rect x="{x}" y="{y+43}" width="285" height="73" rx="8" fill="#f1f5f9" stroke="#94a3b8"/>',
                f'<text x="{x+15}" y="{y+71}" class="label">{esc(label)}</text>',
                f'<text x="{x+15}" y="{y+96}" class="note">{esc(subtitle)}</text>']
        mmd.append(f'        output{j}["{label}<br/>{subtitle}"]:::final')
    mmd.append('    end')
    mmd.append('    %% Invisible links align groups; they are not runtime dependencies.')
    for index in range(4):
        mmd.append(f'    section{index} ~~~ section{index+1}')
    mmd.append('    section4 ~~~ outputs')
    for group, (_, color) in GROUPS.items():
        mmd.append(f'    classDef {group} fill:#ffffff,stroke:{color},stroke-width:2px,color:#0f172a')
    out += ['<text x="40" y="1165" class="note">Overview summarizes analysis groups; the detailed map shows process dependencies; the TMP export is omitted.</text>',
            '<text x="40" y="1188" class="note">Test profile optionally subsets the Stage02 SPE first; imported routes share the same MBv downstream processes.</text>',
            '<text x="40" y="1211" class="note">Domain-CT without low UMI: exclude only smoothed PRECAST low UMI spots; include unfiltered and filtered QC / PCA.</text>',
            '<text x="40" y="1234" class="note">Annotation proportions use standard Domain-SP / Domain-CT only; no-low-UMI objects are GRN / eQTL inputs.</text>', '</svg>']
    Path(str(prefix) + '.overview.svg').write_text('\n'.join(out) + '\n')
    Path(str(prefix) + '.overview.mmd').write_text('\n'.join(mmd) + '\n')


def decorate_svg(path):
    """Color full-label stations, keeping the dependency geometry untouched."""
    namespace = 'http://www.w3.org/2000/svg'
    ET.register_namespace('', namespace)
    tree = ET.parse(path)
    root = tree.getroot()
    labels = {spec[0]: spec for spec in SPECS.values()}
    # nf-metro emits a separate outlined copy behind each label.
    for parent in root.iter():
        for child in list(parent):
            if 'nf-metro-label-halo' in child.attrib.get('class', '').split():
                parent.remove(child)
    background = ET.Element(f'{{{namespace}}}rect', {'width':'100%', 'height':'100%', 'fill':'#ffffff'})
    root.insert(0, background)
    for element in root.iter():
        if element.tag.endswith('text'):
            element.set('font-family', 'Inter,Arial,Helvetica,sans-serif')
            element.set('stroke', 'none')
            element.attrib.pop('stroke-width', None)
            element.attrib.pop('stroke-linejoin', None)
        station = element.attrib.get('data-station-id', '').upper()
        if station in SPECS and element.tag.endswith('text'):
            _, group, plot = SPECS[station]
            element.set('fill', '#64748b' if plot else GROUPS[group][1])
        if station in SPECS and not element.tag.endswith('text'):
            _, group, plot = SPECS[station]
            element.set('stroke', '#94a3b8' if plot else GROUPS[group][1])
            element.set('stroke-width', '2.5')
            element.set('fill', '#f1f5f9' if plot else '#ffffff')
        if element.tag.endswith('text') and element.text in labels:
            _, group, plot = labels[element.text]
            element.set('fill', '#64748b' if plot else GROUPS[group][1])
    # Distinguish the upstream SPE input from executable process stations.
    for element in root.iter():
        if element.attrib.get('data-station-id', '').upper() == 'STAGE02_MBV_SPE_INPUT':
            if element.tag.endswith('text'):
                element.set('fill', '#1e40af')
                element.set('font-weight', '700')
            else:
                element.set('fill', '#dbeafe')
                element.set('stroke', '#1e40af')
                element.set('stroke-dasharray', '4 2')
    view = [float(x) for x in root.attrib['viewBox'].split()]
    old_height = view[3]
    view[3] += 155
    root.set('viewBox', ' '.join(f'{x:g}' for x in view))
    root.set('height', f'{view[3]:g}')
    legend = ET.SubElement(root, f'{{{namespace}}}g', {'id': 'stage03-group-legend'})
    entries = [(label, color) for label, color in GROUPS.values()] + [('Plotting', '#94a3b8')]
    # Wide enough for every existing detailed map; two rows retain readable text.
    for index, (label, color) in enumerate(entries):
        x = 28 + (index % 3) * 300
        y = old_height + 20 + (index // 3) * 24
        ET.SubElement(legend, f'{{{namespace}}}circle', {'cx':str(x), 'cy':str(y), 'r':'4', 'fill':color})
        text = ET.SubElement(legend, f'{{{namespace}}}text', {'x':str(x+12), 'y':str(y+4), 'fill':'#334155', 'font-size':'12', 'font-family':'Inter,Arial,Helvetica,sans-serif'})
        text.text = label
    for index, note in enumerate([
        'Domain-CT no low UMI: exclude smoothed PRECAST low UMI; detected > 7000; unfiltered + filtered QC / PCA.',
        'No-low-UMI run stops before proportions / enrichment. Smoothed + low UMI stops before filtering.',
        'Blue input station: Stage02 annotated MBv SPE. Other stations are shared processes. TMP export omitted.',
    ]):
        text = ET.SubElement(legend, f'{{{namespace}}}text', {'x':'24', 'y':str(old_height+82+index*21), 'fill':'#475569', 'font-size':'12'})
        text.text = note
    tree.write(path, encoding='unicode', xml_declaration=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('converted', type=Path)
    parser.add_argument('prefix', type=Path)
    parser.add_argument('--mode', choices=['published', 'reference', 'no_reference'], required=True)
    parser.add_argument('--title', required=True)
    parser.add_argument('--svg', type=Path, help='Decorate an already rendered detailed SVG')
    args = parser.parse_args()
    if args.svg:
        decorate_svg(args.svg)
        return
    processes = detailed(args.converted, Path(str(args.prefix) + '.mmd'), args.title, args.mode)
    overview(args.prefix, args.mode, args.title, processes)

if __name__ == '__main__':
    main()
