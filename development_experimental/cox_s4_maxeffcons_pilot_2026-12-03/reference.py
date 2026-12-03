"""Verify the provided transfer and retain only the focal manifest and missing inputs."""
import hashlib
import json
from pathlib import Path
import sys
from zipfile import ZipFile

archive, out = map(Path, sys.argv[1:])
out.mkdir(parents=True, exist_ok=True)
digest = lambda b: hashlib.sha256(b).hexdigest()
payload = 'manuscript/_payloads/fs_maxeffCons_fb_mr_m1_h10_knoise0_n500_combined_1_500.rds'
driver = 'analysis/simulations/gbsg/resampling_comparisons/m1_source/fs_t1_t2_m1_h10_knoise0_n500_combine_1_500.qmd'
local = Path('quarto/simulations/gbsg_020/results') / Path(payload).name
with ZipFile(archive) as z:
    assert z.testzip() is None and len(z.namelist()) == len(set(z.namelist()))
    meta = json.loads(z.read('MANIFEST.json'))
    expected = set(meta['generated_files'])
    for line in meta['entries']:
        name = line['original_relative_path']
        assert name not in expected
        expected.add(name)
        data = z.read(name)
        assert len(data) == line['size_bytes'] and digest(data) == line['sha256']
        assert line['source_repository_commit'] == meta['source_commit']
    assert set(z.namelist()) == expected
    data = z.read(payload)
    assert hashlib.md5(data).hexdigest() == 'e81bc970dc9ed12d5b6eb721f633a123'
    assert data == local.read_bytes()
    record = {'archive_sha256':digest(archive.read_bytes()), 'manifest_sha256':digest(z.read('MANIFEST.json')),
              'source_commit':meta['source_commit'],'verified_manifest_entries':len(meta['entries']),
              'verified_zip_members':len(expected),'august_payload_md5':hashlib.md5(data).hexdigest(),
              'identical_existing_forestsearch_copy':str(local),'revised_reference_md5_prefix':'3eac501b',
              'focal_entries':[e for e in meta['entries'] if e['original_relative_path'] in (driver,payload)]}
    assert len(record['focal_entries'])==2
    (out/'reference_identity.json').write_text(json.dumps(record,indent=2)+'\n')
    print(json.dumps(record,indent=2))
