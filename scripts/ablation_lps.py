"""Ablation of the v2 LPS changes (18 Nov 2026): switch ONE change back to v1 and rerun the full-resolution tracker.
usage: ablation_lps.py YEAR CHANGE [full|t42]   CHANGE in {novortex, oldlink, nosubgrid, nobounds, nodedup, level}
  nodedup = keep every local vorticity maximum (TRACK keeps all maxima per object [Hodges 1994 sec 4]); the
  5-deg strongest-only rule is from Vishnu et al. 2020.
output: data/lps_compare/lps_hb_abl_<CHANGE>[_t42]_<YEAR>.csv"""
import sys, importlib.util
R = '/scratch/deleted_monthly/sagar/code_files/MOAAP/moaap_india'
sys.path.insert(0, R)
from moaap_india import lps_hb as L
spec = importlib.util.spec_from_file_location('v1', f'{R}/moaap_india/lps_hb_v1_2026-11-18.py')
V1 = importlib.util.module_from_spec(spec); spec.loader.exec_module(V1)
Y, CH = sys.argv[1], sys.argv[2]
VAR = sys.argv[3] if len(sys.argv) > 3 else 'full'
if CH == 'novortex':
    orig = L._closed
    L._closed = lambda *a, vortex=None, **k: orig(*a, **k) is not False
elif CH == 'oldlink':
    L.stitch = V1.stitch
elif CH == 'nosubgrid':
    L._refine = lambda z, i, j, lat, lon: (float(lat[i]), float(lon[j]), float(z[i, j]))
elif CH == 'level':
    L.CONTOUR_MODE = 'level'
elif CH == 'nodedup':
    L.DEDUP_DEG = 0.0
elif CH == 'nobounds':
    L.CATS = [('deep depression', 10.0, None, 13.5, None), ('depression', 4.0, None, 8.5, None), ('low', 2.0, None, None, None)]
else:
    sys.exit('unknown change')
code = open(f'{R}/scripts/run_lps_hb.py').read()
if VAR == 't42':   # load T42 vorticity but write to the ablation file name
    code = code.replace("if variant == 't42':", "if variant.endswith('t42'):")
sys.argv = ['run_lps_hb.py', Y, '--variant', f'abl_{CH}' + ('_t42' if VAR == 't42' else '')]
exec(code)
