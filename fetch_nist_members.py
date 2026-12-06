"""Fetch the three specified original ZIP members via HTTPS ranges.
Requires curl, and writes a sparse ZIP suitable ONLY for the selected members.
"""
import pathlib, re, subprocess, zipfile
base=pathlib.Path('.')
url='https://nist-oar-cache.s3.amazonaws.com/prd/gen1/mds2-3402/Microscopy/EBSD/all_stitched_ang_files.zip'
archive_size=6833452564
segments=[('zip_tail',archive_size-131072,archive_size-1)]
for line in (base/'ranges.tsv').read_text().splitlines():
 n,a,b=line.split()
 segments.append((n+'.range',int(a),int(b)))
with (base/'index_only.zip').open('wb') as out:
 out.truncate(archive_size)
 for n,a,b in segments:
  p=base/n
  proc=subprocess.run(['curl','-fLsS','--max-time','180','-r',f'{a}-{b}','-D','-','-o',str(p),url],check=True,capture_output=True,text=True)
  match=re.search(fr'content-range:\s*bytes\s+{a}-{b}/{archive_size}',proc.stdout,re.I)
  if not match or p.stat().st_size!=b-a+1:
   raise RuntimeError(f'Unexpected HTTP range for {n}')
  out.seek(a)
  with p.open('rb') as src:
   while chunk:=src.read(1024*1024):out.write(chunk)
  p.unlink()
with zipfile.ZipFile(base/'index_only.zip') as z:
 for name,_,_ in segments[1:]:
  with z.open('all_stitched_ang_files/'+name.removesuffix('.range')) as f:
   while f.read(1024*1024):pass # zipfile verifies CRC for each complete member.
