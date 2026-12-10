#!/usr/bin/env python3
"""Create the frozen JHPCE publication inputs used by the local test configs."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shutil
import stat
import uuid

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('repo', type=Path, help='JHPCE revision checkout')
parser.add_argument('--mbv-transfer', action='store_true', help='Snapshot the control reference and PRECAST integration for MBv transfer')
args = parser.parse_args()
repo = args.repo.resolve()
parent = repo / 'workflows/tests/inputs'
target = parent / ('mbv-transfer-baseline-20261210' if args.mbv_transfer else 'publication-baseline-20261210')
if target.exists():
    raise SystemExit(f'Refusing to replace existing snapshot: {target}')
source = repo / 'processed-data/Stage02_QC-annotation'
files = [
    ('spe_n119_postQC_norm_assays.h5', 'normalized-spe/spe_n119_postQC_norm_assays.h5'),
    ('spe_n119_postQC_norm_se.rds', 'normalized-spe/spe_n119_postQC_norm_se.rds'),
    ('rowData_GRCh38.csv', 'rowData_GRCh38.csv'),
    ('colData_clusters.csv', 'colData_clusters.csv'),
    ('Seurat/SZBDMultiseq_control-BD_filtered_features.csv', 'SZBDMultiseq_control-BD_filtered_features.csv'),
    ('nnSVG-eval_geneList.rds', 'nnSVG-eval_geneList.rds'),
]
if args.mbv_transfer:
    files = [
        ('Seurat/seurat_SZBDMultiseq_qc-filtered-SCT-processed_control.Rdata',
         'seurat_SZBDMultiseq_qc-filtered-SCT-processed_control.Rdata'),
        ('PRECAST/srt_precast_k-9_n1663.Rdata', 'srt_precast_k-9_n1663.Rdata'),
    ]
else:
    with (repo / 'workflows/tests/R_image_compatibility/samples.csv').open() as handle:
        for row in csv.DictReader(handle):
            sample = row['sample_id']
            for folder, suffix in [('per-sample_spe', '.Rdata'), ('per-sample_svgs', '_nnSVG-results.csv')]:
                rel = f'{folder}/{sample}{suffix}'
                files.append((rel, rel))
for rel, _ in files:
    if not (source / rel).is_file():
        raise SystemExit(f'Missing source input: {source / rel}')

building = target.with_name(target.name + '.building-' + uuid.uuid4().hex[:8])
building.mkdir(parents=True)
def checksum(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()

with (building / 'manifest.tsv').open('w') as handle:
    writer = csv.writer(handle, delimiter='\t')
    writer.writerow(['snapshot_file', 'source', 'bytes', 'source_mtime_ns', 'sha256'])
    for rel, out_rel in files:
        src = source / rel
        dst = building / out_rel
        before = src.stat()
        dst.parent.mkdir(parents=True, exist_ok=True)
        print(f'Copying {src} -> {out_rel}', flush=True)
        # Bound dirty NFS page-cache writes as well as Python buffer memory.
        # A single optimized copy syscall can exceed a small Slurm cgroup limit.
        with src.open('rb') as reader, dst.open('wb') as output:
            pending = 0
            for block in iter(lambda: reader.read(8 * 1024 * 1024), b''):
                output.write(block)
                pending += len(block)
                if pending >= 64 * 1024 * 1024:
                    output.flush()
                    os.fsync(output.fileno())
                    pending = 0
            output.flush()
            os.fsync(output.fileno())
        shutil.copystat(src, dst)
        source_hash = checksum(src)
        dest_hash = checksum(dst)
        after = src.stat()
        if (before.st_size, before.st_mtime_ns, before.st_ino) != (after.st_size, after.st_mtime_ns, after.st_ino):
            raise RuntimeError(f'Source changed during snapshot: {src}')
        if source_hash != dest_hash or os.path.samefile(src, dst):
            raise RuntimeError(f'Snapshot is not an independent matching copy: {src}')
        dst.chmod(stat.S_IMODE(dst.stat().st_mode) & ~0o222)
        writer.writerow([out_rel, str(src), after.st_size, after.st_mtime_ns, dest_hash])
        handle.flush()
        print(f'Verified {out_rel}: {dest_hash}', flush=True)
# Publish the directory only after every input copy and checksum has succeeded.
building.rename(target)
print(f'Snapshot complete: {target} ({len(files)} independently copied files)', flush=True)
