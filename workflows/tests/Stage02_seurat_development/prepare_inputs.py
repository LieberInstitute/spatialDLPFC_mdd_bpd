#!/usr/bin/env python3
"""Copy fixed downstream inputs on JHPCE; never overwrite an existing snapshot."""
import argparse
import hashlib
import json
import shutil
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--stage02-dir', type=Path, required=True)
parser.add_argument('--normalization-work-dir', type=Path, required=True,
                    help='NORMALIZATION task workdir, to preserve its pre-annotation SPE')
parser.add_argument('--h5ad-work-dir', type=Path, required=True,
                    help='PROCESS_SZBD_H5AD workdir, including original observations CSV')
parser.add_argument('--palettes', type=Path, required=True)
parser.add_argument('--image', type=Path, required=True)
parser.add_argument('--n-samples', type=int, default=119)
args = parser.parse_args()
base = Path(__file__).resolve().parent
inputs = base / 'inputs'
if inputs.exists():
    parser.error('inputs already exists; refusing to replace frozen files')

def single(directory, pattern):
    matches = list(directory.glob(pattern))
    if len(matches) != 1:
        parser.error(f'Expected one match for {directory / pattern}; found {len(matches)}')
    return matches[0]

sources = [args.normalization_work_dir / f'spe_n{args.n_samples}_postQC_norm_{suffix}'
           for suffix in ('assays.h5', 'se.rds')]
sources += [single(args.stage02_dir, 'rowData_*.csv'),
            args.stage02_dir / 'nnSVG-eval_geneList.rds',
            args.stage02_dir / 'colData_clusters.csv',
            args.stage02_dir / 'PRECAST/srt_precast_k-9_n1663.Rdata',
            args.palettes, args.image]
sources += [args.h5ad_work_dir / name for name in (
    'seurat_SZBDMultiseq_qc-filtered_control.Rdata',
    'seurat_SZBDMultiseq_qc-filtered_bipolar.Rdata',
    'SZBDMultiseq_control-BD_filtered_features.csv',
    'SZBDMultiseq_control-BD_filtered_observations.csv')]
for source in sources:
    if not source.is_file():
        parser.error(f'Missing input: {source}')
if args.palettes.name != 'colorPalettes.rds':
    parser.error('The palettes input must be named colorPalettes.rds')
if len({p.name for p in sources}) != len(sources):
    parser.error('Input basenames collide')
# Copies follow Nextflow staging symlinks. No hardlinks to mutable publication files.
staging = base / 'inputs.incomplete'
staging.mkdir()
records = []
for source in sources:
    target = staging / source.name
    print(f'Copying {source}', flush=True)
    shutil.copy2(source, target)
    digest = hashlib.sha256()
    with target.open('rb') as stream:
        for block in iter(lambda: stream.read(8 * 1024 * 1024), b''):
            digest.update(block)
    records.append({'file':target.name, 'source':str(source.resolve()),
                    'bytes':target.stat().st_size, 'sha256':digest.hexdigest()})
(staging / 'manifest.json').write_text(json.dumps(records, indent=2) + '\n')
staging.rename(inputs)
print('Frozen inputs ready. Original publication files can now change independently.')
