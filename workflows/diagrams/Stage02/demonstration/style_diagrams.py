#!/usr/bin/env python3
"""Presentation-only Stage02 analysis paths, rather than the exhaustive file DAG."""
import argparse
import re
import xml.etree.ElementTree as ET
from pathlib import Path

GROUPS = {
    'input': ('Input artifacts', '#1e40af'),
    'qc': ('QC and normalization', '#2563eb'),
    'svg': ('Spatial gene selection', '#7c3aed'),
    'precast': ('PRECAST / Domain-SP', '#c76a10'),
    'seurat': ('Seurat / Domain-CT', '#0f766e'),
    'final': ('Final annotated SPE', '#475569'),
}
# Each grouped station lists its underlying process names for validation.
STATIONS = {
    'stage01': ('Stage01 MBv SPE', 'input', []),
    'qc': ('Spot QC and filter selection', 'qc', ['MAD_OUTLIER_DETECTION','SPOTSWEEPER','ACTUALIZE_QC_FILTERS']),
    'norm': ('Normalize counts', 'qc', ['NORMALIZATION']),
    'svg': ('nnSVG and SVG compilation', 'svg', ['NNSVG_PREP','NNSVG_PER_SAMPLE','ASSEMBLE_NNSVG_REPORT','COMPILE_SVGS']),
    'precast': ('Prepare and fit PRECAST', 'precast', ['PREP_PRECAST','RUN_PRECAST','COMPILE_PRECAST_CLUSTERS']),
    'domain_sp': ('Annotate and smooth Domain-SP', 'precast', ['ANNOT_PRECAST','COLLECT_PRECAST_ANNOTATIONS','SMOOTH_PRECAST','UPDATE_DOMAIN_SP']),
    'mbv_genes': ('PRECAST-derived MBv gene filter', 'precast', ['FILTER_MBV_GENES']),
    'synapse': ('Protected SZBD H5AD', 'input', []),
    'h5ad': ('Prepare SZBD reference data', 'seurat', ['PROCESS_SZBD_H5AD']),
    'control': ('Process SZBD control reference', 'seurat', ['PROCESS_SZBD_CONTROL']),
    'mbv_query': ('Process MBv Seurat query', 'seurat', ['PROCESS_MBV_SEURAT']),
    'anchors': ('Find control-to-MBv anchors', 'seurat', ['FIND_MBV_ANCHORS']),
    'transfer': ('Transfer labels using PRECAST embeddings', 'seurat', ['TRANSFER_MBV']),
    'domain_ct': ('Evaluate and assign Domain-CT', 'seurat', ['EVALUATE_MBV_TRANSFER']),
    'final_spe': ('Update final MBv SPE', 'final', ['UPDATE_DOMAIN_LABELS']),
    'qc_plots': ('QC plots', 'plot', ['REVIEW_EDGES_OUTLIER_AREAS','QC_PLOTS']),
    'svg_plots': ('SVG diagnostic plots', 'plot', ['PLOT_NNSVG_SELECTION']),
    'sp_plots': ('PRECAST / Domain-SP plots', 'plot', ['PLOT_PRECAST_ANNOTATION','DOMAIN_SP_EXAMPLE']),
    'bipolar': ('Process bipolar query and transfer labels', 'seurat', ['PROCESS_SZBD_BIPOLAR','FIND_SZBD_BIPOLAR_ANCHORS','TRANSFER_SZBD_BIPOLAR']),
    'validation': ('Bipolar transfer validation', 'plot', ['VALIDATE_SZBD_BIPOLAR_TRANSFER']),
    'control_plot': ('Control UMAP', 'plot', ['PLOT_SZBD_CONTROL']),
    'ct_plots': ('Domain-CT plots and SP / CT comparisons', 'plot', ['DOMAIN_CT_PLOTS','COMPARE_DOMAIN_SP_CT']),
    'final_plots': ('Final domain spot plots and marker dotplots', 'plot', ['PLOT_SAMUI_SPOTS','PLOT_DOMAIN_SPOTS','PLOT_DOMAIN_OUTLINE_FILL','PLOT_DOMAIN_MARKER_DOTPLOT']),
}
# Retain the main analytical paths; omit secondary assay, palette, gene-list,
# metadata and model-file edges. Lines are conceptual paths, not execution gates.
EDGES = [
    ('stage01','qc','analysis'),('qc','norm','analysis'),('norm','svg','analysis'),
    ('svg','precast','analysis'),('precast','domain_sp','analysis'),
    ('precast','mbv_genes','seurat_inputs'),
    ('synapse','h5ad','reference'),('h5ad','control','reference'),
    ('mbv_genes','control','seurat_inputs'),('mbv_genes','mbv_query','query'),
    ('control','anchors','transfer'),('mbv_query','anchors','query'),
    ('anchors','transfer','transfer'),('transfer','domain_ct','transfer'),
    ('domain_sp','domain_ct','domain_labels'),('domain_ct','final_spe','domain_labels'),
    ('control','bipolar','bipolar'),('bipolar','validation','validation'),
    ('control','control_plot','control_plot'),('qc','qc_plots','qc_plots'),
    ('svg','svg_plots','svg_plots'),('domain_sp','sp_plots','sp_plots'),
    ('domain_ct','ct_plots','ct_plots'),('final_spe','final_plots','final_plots'),
]

def write_source(target):
    entry = Path(__file__).resolve().parents[3] / 'Stage02_QC-annotation.nf'
    workflow = entry.read_text()
    for label, group, processes in STATIONS.values():
        for process in processes:
            if not re.search(r'\b'+process+r'\s*\(', workflow):
                raise ValueError(f'Station {label} refers to missing process {process}')
    edges = [(a, b, 'plot_'+b if STATIONS[b][1]=='plot' and b!='ct_plots' else
              'reference' if track=='reference' else 'analysis') for a,b,track in EDGES]
    tracks = dict.fromkeys(track for _, _, track in edges)
    lines = ['%%metro title: Stage02: rebuild with Synapse reference (demonstration)',
             '%%metro style: nfcore','%%metro mode: light','%%metro legend: none','%%metro line_order: definition']
    for track in tracks:
        color = '#0f766e' if track=='reference' else '#94a3b8'
        lines.append(f'%%metro line: {track} | {track.replace("_", " ")} | {color}')
    lines += ['', 'graph LR','    subgraph pipeline [Analysis paths - grouped steps]']
    for node, (label, _, _) in STATIONS.items():
        lines.append(f'        {node}([{label}])')
    for src, dst, track in edges:
        lines.append(f'        {src} -->|{track}| {dst}')
    lines.append('    end')
    target.write_text('\n'.join(lines)+'\n')

def decorate(path):
    ns='http://www.w3.org/2000/svg'; ET.register_namespace('',ns)
    tree=ET.parse(path); root=tree.getroot()
    for parent in root.iter():
        for child in list(parent):
            if 'nf-metro-label-halo' in child.attrib.get('class','').split(): parent.remove(child)
    root.insert(0,ET.Element(f'{{{ns}}}rect',{'width':'100%','height':'100%','fill':'white'}))
    for e in root.iter():
        station=e.attrib.get('data-station-id')
        if e.tag.endswith('text'):
            e.set('font-family','Inter,Arial,Helvetica,sans-serif');e.set('stroke','none')
        if station not in STATIONS: continue
        group=STATIONS[station][1];color='#94a3b8' if group=='plot' else GROUPS[group][1]
        if e.tag.endswith('text'): e.set('fill','#64748b' if group=='plot' else color)
        else:
            e.set('stroke',color);e.set('stroke-width','2.5');e.set('fill','#dbeafe' if group=='input' else '#f1f5f9' if group=='plot' else 'white')
            if group=='input': e.set('stroke-dasharray','4 2')
    # Keep the independent reference input beside its consumer, avoiding a
    # long track through the MBv gene-filter station. Rounded elbows match
    # the router's ordinary horizontal/vertical branches.
    stations={e.attrib.get('data-node-id'):e for e in root.iter() if e.attrib.get('data-node-id')}
    cx=float(stations['control'].attrib['data-node-cx'])
    cy=float(stations['control'].attrib['data-node-cy'])
    ry=max(float(e.attrib['data-node-cy']) for e in stations.values())+65
    positions={'synapse':(cx-440,ry), 'h5ad':(cx-180,ry)}
    old={n:(float(stations[n].attrib['data-node-cx']),float(stations[n].attrib['data-node-cy'])) for n in positions}
    for n,(x,y) in positions.items():
        ox,oy=old[n];stations[n].set('transform',f'translate({x-ox} {y-oy})')
        for e in root.iter():
            if e.tag.endswith('text') and e.attrib.get('data-station-id')==n:
                for child in list(e): e.remove(child)
                e.text=STATIONS[n][0]
                e.set('x',str(x));e.set('y',str(y-18));e.set('dominant-baseline','auto')
    paths=[e for e in root.iter() if e.tag.endswith('path') and e.attrib.get('data-line-id')=='reference']
    if len(paths)!=2: raise ValueError('Expected two SZBD input track segments')
    for curve in paths: curve.set('fill','none')
    paths[0].set('d',f'M{cx-440},{ry} L{cx-180},{ry}')
    direction = 1 if cy>ry else -1
    paths[1].set('d',f'M{cx-180},{ry} L{cx-70},{ry} Q{cx-60},{ry} {cx-60},{ry+direction*10} '
                     f'L{cx-60},{cy-direction*10} Q{cx-60},{cy} {cx-50},{cy} L{cx},{cy}')
    # Include the relocated reference lane in the section background.
    for e in root.iter():
        if e.tag.endswith('rect') and e.attrib.get('width','').replace('.','',1).isdigit():
            if float(e.attrib['width'])>1500 and float(e.attrib.get('height','0'))>100:
                e.set('height',str(max(float(e.attrib['height']),ry+30-float(e.attrib.get('y','0')))))
    view=list(map(float,root.attrib['viewBox'].split())); h=view[3];view[3]+=125
    root.set('viewBox',' '.join(map(str,view)));root.set('height',str(view[3]))
    legend=ET.SubElement(root,f'{{{ns}}}g')
    for i,(label,color) in enumerate(list(GROUPS.values())+[('Plots / validation','#94a3b8')]):
        x=28+(i%4)*280;y=h+20+(i//4)*24
        ET.SubElement(legend,f'{{{ns}}}circle',{'cx':str(x),'cy':str(y),'r':'4','fill':color})
        t=ET.SubElement(legend,f'{{{ns}}}text',{'x':str(x+12),'y':str(y+4),'font-size':'12','fill':'#334155'});t.text=label
    notes=['Analysis overview: stations group related processes; secondary file dependencies and palette wiring are omitted.',
           'Control reference also supports bipolar validation. MBv transfer uses PRECAST embeddings; final SPE retains Domain-SP, Domain-CT and SVGs.']
    for i,note in enumerate(notes):
        t=ET.SubElement(legend,f'{{{ns}}}text',{'x':'24','y':str(h+82+i*20),'font-size':'12','fill':'#475569'});t.text=note
    for text in legend.iter(f'{{{ns}}}text'):
        text.set('font-family','Inter,Arial,Helvetica,sans-serif')
    tree.write(path,encoding='unicode',xml_declaration=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('path',type=Path);parser.add_argument('--svg',action='store_true');args=parser.parse_args()
    decorate(args.path) if args.svg else write_source(args.path)
