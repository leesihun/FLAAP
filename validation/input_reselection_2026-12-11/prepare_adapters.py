"""Prepare auditable import adapters; never alter upstream models or physical coefficients."""
from pathlib import Path
import hashlib,json,re,sys
BASE=Path(__file__).resolve().parent
derived=BASE/'derived';derived.mkdir(exist_ok=True)
cfgdir=BASE/'configs';cfgdir.mkdir(exist_ok=True)
src=BASE/'sources/dc3_loadskernel/doc/tutorials/DC3_model/fem/NastranSOL103/SOL103_M3.bdf'
changes=[];lines=[]
for line in src.read_text(encoding='utf-8').splitlines():
    if line.startswith('HDF5OUT'):
        changes.append({'operation':'remove_output_directive','line':line,'reason':'HDF5OUT only requests Nastran HDF5 output; it defines no stiffness, mass, boundary condition or load.'})
        continue
    m=re.match(r"\s*include\s+['\"]([^'\"]+)['\"]",line,re.I)
    if m:
        dep=(src.parent/m[1]).resolve();assert dep.is_file(),dep
        replacement="INCLUDE '"+dep.as_posix()+"'"
        changes.append({'operation':'resolve_include','original':line,'replacement':replacement})
        lines.append(replacement)
    else:lines.append(line)
target=derived/'DC3_M3_structure.bdf';target.write_text('\n'.join(lines)+'\n',encoding='utf-8')
assert sum(c['operation']=='remove_output_directive'for c in changes)==1
manifest={'source':str(src.relative_to(BASE)),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'derived':str(target.relative_to(BASE)),'derived_sha256':hashlib.sha256(target.read_bytes()).hexdigest(),'changes':changes,'physical_parameter_changes':[]}
(derived/'DC3_M3_adapter.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf-8')
cases=[
 ('DC3-M3-modal',target,8,True),
 ('BAH-plane-modal',BASE/'sources/nastran_public/models/aero/bah_plane/bah_plane.bdf',8,True),
 ('NACA0012-modal',BASE/'sources/nastran_public/models/aero/2_mode_flutter/0012_flutter.bdf',2,False),
]
for name,p,nm,rigid in cases:
    content=f'''% Public input import check, not a completed flutter/gust/maneuver validation.
model modal
mode analysis
title {name}: public input structural modes
structure nastran
structure_file {p.as_posix()}
units si
nmodes {nm}
rigid_modes {str(rigid).lower()}
unsupported_cards error
output_dir {(BASE/'runs'/name).as_posix()}
'''
    (cfgdir/f'config_{name}.txt').write_text(content,encoding='utf-8')
print('Prepared 3 structural import configs; DC3 has only an output-card/path adapter.')
