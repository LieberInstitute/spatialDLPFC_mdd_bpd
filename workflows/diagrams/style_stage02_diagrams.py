#!/usr/bin/env python3
"""Style a converted Nextflow DAG and draw a matching, explicitly simplified overview."""
import argparse
import html
import re
import xml.etree.ElementTree as ET
from pathlib import Path

GROUPS = {
    'qc': ('QC and normalization', '#2563eb'),
    'svg': ('Spatial gene selection', '#7c3aed'),
    'precast': ('PRECAST spatial domains', '#c76a10'),
    'seurat': ('Seurat cell-type labels', '#0f766e'),
    'final': ('Gene metadata and final SPE', '#475569'),
}
# Explicit names avoid nf-metro's automatic process-name abbreviation.
SPECS = {
    'CREATE_COLOR_PALETTES': ('Color palettes', 'qc', True),
    'MAD_OUTLIER_DETECTION': ('MAD outliers', 'qc', False),
    'REVIEW_EDGES_OUTLIER_AREAS': ('Review outlier plots', 'qc', True),
    'SPOTSWEEPER': ('SpotSweeper', 'qc', False),
    'QC_PLOTS': ('QC plots', 'qc', True),
    'ACTUALIZE_QC_FILTERS': ('Apply QC filters', 'qc', False),
    'NORMALIZATION': ('Normalize counts', 'qc', False),
    'NNSVG_PREP': ('Prepare samples', 'svg', False),
    'NNSVG_PER_SAMPLE': ('nnSVG per sample', 'svg', False),
    'ASSEMBLE_NNSVG_REPORT': ('Assemble nnSVG report', 'svg', False),
    'COMPILE_SVGS': ('Compile SVGs', 'svg', False),
    'PLOT_NNSVG_SELECTION': ('SVG diagnostic plots', 'svg', True),
    'PREP_PRECAST': ('Prepare PRECAST', 'precast', False),
    'RUN_PRECAST': ('Fit PRECAST', 'precast', False),
    'COMPILE_PRECAST_CLUSTERS': ('Compile clusters', 'precast', False),
    'ANNOT_PRECAST': ('Annotate clusters', 'precast', False),
    'COLLECT_PRECAST_ANNOTATIONS': ('Collect annotations', 'precast', False),
    'SMOOTH_PRECAST': ('Smooth clusters', 'precast', False),
    'UPDATE_DOMAIN_SP': ('Set Domain-SP', 'precast', False),
    'FILTER_MBV_GENES': ('edgeR gene filter', 'precast', False),
    'PLOT_PRECAST_ANNOTATION': ('PRECAST annotation plots', 'precast', True),
    'DOMAIN_SP_EXAMPLE': ('Domain-SP example', 'precast', True),
    'PROCESS_SZBD_H5AD': ('Read SZBD H5AD', 'seurat', False),
    'PROCESS_SZBD_CONTROL': ('Process control nuclei', 'seurat', False),
    'PROCESS_SZBD_BIPOLAR': ('Process bipolar nuclei', 'seurat', False),
    'FIND_SZBD_BIPOLAR_ANCHORS': ('Bipolar anchors', 'seurat', False),
    'TRANSFER_SZBD_BIPOLAR': ('Transfer bipolar labels', 'seurat', False),
    'PROCESS_MBV_SEURAT': ('Process MBv spots', 'seurat', False),
    'FIND_MBV_ANCHORS': ('MBv anchors', 'seurat', False),
    'TRANSFER_MBV': ('Transfer MBv labels', 'seurat', False),
    'EVALUATE_MBV_TRANSFER': ('Evaluate Domain-CT', 'seurat', False),
    'PLOT_SZBD_CONTROL': ('Control UMAP', 'seurat', True),
    'VALIDATE_SZBD_BIPOLAR_TRANSFER': ('Bipolar validation', 'seurat', True),
    'DOMAIN_CT_PLOTS': ('Domain-CT examples', 'seurat', True),
    'COMPARE_DOMAIN_SP_CT': ('Compare SP and CT', 'seurat', True),
    'PSEUDOBULK_GENE_FILTER': ('Calculate Stage03 gene filter', 'final', False),
    'IMPORT_PSEUDOBULK_GENE_FILTER': ('Import Stage03 gene filter', 'final', False),
    'IMPORT_PUBLISHED_ANNOTATIONS': ('Import GEO annotations', 'final', False),
    'UPDATE_DOMAIN_LABELS': ('Update final SPE', 'final', False),
    'PLOT_SAMUI_SPOTS': ('Samui spot plots', 'final', True),
    'PLOT_DOMAIN_SPOTS': ('Small spot plots', 'final', True),
    'PLOT_DOMAIN_OUTLINE_FILL': ('Outline and fill plots', 'final', True),
    'PLOT_DOMAIN_MARKER_DOTPLOT': ('Marker gene dotplots', 'final', True),
}

def detailed(source, target, title):
    text = source.read_text()
    nodes = re.findall(r'^\s*(\w+)\(\[.*?\]\)', text, re.M)
    edges = re.findall(r'^\s*(\w+)\s+-->\|[^|]+\|\s+(\w+)', text, re.M)
    unknown = [node for node in nodes if node.upper() not in SPECS]
    if unknown:
        raise ValueError(f'Add descriptive labels/groups for these new processes: {unknown}')
    if not nodes or not edges:
        raise ValueError('Expected nf-metro converted process nodes and edges')
    # Keep one routing line for dense exact DAGs. nf-metro's multi-line section
    # router cannot reliably handle all cross-stage dependencies; station colors
    # are applied to the rendered SVG without changing or dropping any edges.
    lines = [f'%%metro title: {title}', '%%metro style: nfcore', '%%metro mode: light',
             '%%metro legend: none', '%%metro line_order: span',
             '%%metro line: dependencies | Dependencies | #94a3b8', '', 'graph LR',
             '    subgraph pipeline [Process dependencies]']
    for node in nodes:
        lines.append(f'        {node}([{SPECS[node.upper()][0]}])')
    for src, dst in edges:
        lines.append(f'        {src} -->|dependencies| {dst}')
    lines.append('    end')
    for node in nodes:
        lines.append(f'%%metro process: {node} | ^{node.upper()}$')
        _, group, plot = SPECS[node.upper()]
        lines.append(f'%% Stage02 station group: {node} | {group} | plotting={plot}')
    target.write_text('\n'.join(lines) + '\n')
    return {n.upper() for n in nodes}


def overview(prefix, mode, title, processes):
    """One shared layout/data model produces both the overview SVG and Mermaid source."""
    published = mode == 'published'
    synapse = mode == 'reference'
    # Each row retains the same position in every mode. These are analysis groups,
    # not an assertion of runtime order or every Nextflow dependency.
    rows = [
        ('QC and normalization', 'qc', 'Shared preprocessing in every mode', [
            ('MAD outliers', 'Spot-level QC', ['MAD_OUTLIER_DETECTION']),
            ('SpotSweeper', 'Edges and local outliers', ['SPOTSWEEPER']),
            ('Apply QC', 'Published or generated QC', ['ACTUALIZE_QC_FILTERS']),
            ('Normalize', 'QC-retained counts', ['NORMALIZATION']),
        ], 'QC / review plots'),
        ('Spatial gene selection', 'svg', 'Historical membership is imported in published mode' if published else 'Per-sample jobs run in parallel',
         [('Published SVGs', 'Imported from GEO features', ['IMPORT_PUBLISHED_ANNOTATIONS'])] if published else [
            ('Prepare samples', 'Realized per-sample SPEs', ['NNSVG_PREP']),
            ('Run nnSVG', 'One task per sample', ['NNSVG_PER_SAMPLE']),
            ('Assemble report', 'Sample-level run metrics', ['ASSEMBLE_NNSVG_REPORT']),
            ('Compile SVGs', 'Selected gene set', ['COMPILE_SVGS']),
         ], 'nnSVG skipped' if published else 'SVG diagnostic plots'),
        ('Spatial domains', 'precast', 'PRECAST is skipped' if published else 'Rebuilt clusters produce Domain-SP labels',
         [('Import Domain-SP', 'Published observations', ['IMPORT_PUBLISHED_ANNOTATIONS'])] if published else [
            ('Fit PRECAST', 'Spatial clustering', ['PREP_PRECAST', 'RUN_PRECAST']),
            ('Annotate clusters', 'Marker gene scores', ['ANNOT_PRECAST', 'COLLECT_PRECAST_ANNOTATIONS']),
            ('Smooth labels', 'Spatial neighborhoods', ['SMOOTH_PRECAST']),
            ('Set Domain-SP', 'Validate annotation', ['UPDATE_DOMAIN_SP']),
         ], 'PRECAST skipped' if published else 'PRECAST / Domain-SP plots'),
        ('Cell-type domains', 'seurat', 'Reference preparation and Seurat branches run concurrently where possible' if synapse else 'Seurat processing is skipped; Domain-CT labels come from GEO',
         [
            ('Prepare reference', 'SZBD control + bipolar', ['PROCESS_SZBD_H5AD']),
            ('Process Seurat', 'Control / bipolar / MBv', ['PROCESS_SZBD_CONTROL', 'PROCESS_SZBD_BIPOLAR', 'PROCESS_MBV_SEURAT']),
            ('Anchors + transfer', 'Bipolar and MBv labels', ['FIND_SZBD_BIPOLAR_ANCHORS', 'TRANSFER_SZBD_BIPOLAR', 'FIND_MBV_ANCHORS', 'TRANSFER_MBV']),
            ('Set Domain-CT', 'Evaluate MBv predictions', ['EVALUATE_MBV_TRANSFER']),
         ] if synapse else [('Import Domain-CT', 'Published observations', ['IMPORT_PUBLISHED_ANNOTATIONS'] if published else ['UPDATE_DOMAIN_LABELS'])],
         'UMAP / transfer comparisons' if synapse else 'No prediction-score plots'),
        ('Pseudobulk gene membership', 'final', 'Independent of label transfer; saved in comprehensive rowData', [
            ('Calculate Stage03 gene filter', 'SZBD >0.5% OR MBv >0.1%', ['PSEUDOBULK_GENE_FILTER']) if synapse else
            ('Import Stage03 gene filter', 'GEO features or completed rebuild CSV', ['IMPORT_PUBLISHED_ANNOTATIONS'] if published else ['IMPORT_PSEUDOBULK_GENE_FILTER']),
            ('Update final SPE', 'Copy gene filter + domain labels', ['UPDATE_DOMAIN_LABELS']),
         ], 'TRUE / FALSE membership'),
    ]
    for _, _, _, cards, _ in rows:
        for _, _, required in cards:
            if not set(required) <= processes:
                raise ValueError(f'Overview does not match current DAG: {required}')
    width, height = 1280, 1215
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
        card_width = 208 if n == 4 else (430 if n == 2 else 884)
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
            f'<text x="40" y="{y+23}" class="note">Final SPE is ready for the Stage03 pseudobulk entry point</text>']
    outputs = [('Annotated SPE', 'Domain-SP + Domain-CT factors'), ('rowData CSV', 'SVGs + pseudobulk gene filter'), ('colData CSV', 'Spot annotations + QC'), ('Plots', 'Shared + available diagnostics')]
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
    out += ['<text x="40" y="1165" class="note">Overview summarizes analysis groups; the detailed map preserves all converted process dependencies.</text>',
            '<text x="40" y="1188" class="note">Reference: optional downloaded SZBDMulti-Seq H5AD · gene-filter fallback: GEO or completed rebuild rowData CSV</text>', '</svg>']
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
        if station in SPECS and not element.tag.endswith('text'):
            _, group, plot = SPECS[station]
            element.set('stroke', '#94a3b8' if plot else GROUPS[group][1])
            element.set('stroke-width', '2.5')
            element.set('fill', '#f1f5f9' if plot else '#ffffff')
        if element.tag.endswith('text') and element.text in labels:
            _, group, plot = labels[element.text]
            element.set('fill', '#64748b' if plot else GROUPS[group][1])
    view = [float(x) for x in root.attrib['viewBox'].split()]
    old_height = view[3]
    view[3] += 82
    root.set('viewBox', ' '.join(f'{x:g}' for x in view))
    root.set('height', f'{view[3]:g}')
    legend = ET.SubElement(root, f'{{{namespace}}}g', {'id': 'stage02-group-legend'})
    entries = [(label, color) for label, color in GROUPS.values()] + [('Plotting', '#94a3b8')]
    # Wide enough for every existing detailed map; two rows retain readable text.
    for index, (label, color) in enumerate(entries):
        x = 28 + (index % 3) * 300
        y = old_height + 20 + (index // 3) * 24
        ET.SubElement(legend, f'{{{namespace}}}circle', {'cx':str(x), 'cy':str(y), 'r':'4', 'fill':color})
        text = ET.SubElement(legend, f'{{{namespace}}}text', {'x':str(x+12), 'y':str(y+4), 'fill':'#334155', 'font-size':'12', 'font-family':'Inter,Arial,Helvetica,sans-serif'})
        text.text = label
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
    processes = detailed(args.converted, Path(str(args.prefix) + '.mmd'), args.title)
    overview(args.prefix, args.mode, args.title, processes)

if __name__ == '__main__':
    main()
