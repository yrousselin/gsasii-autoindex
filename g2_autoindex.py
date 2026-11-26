#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
g2_autoindex.py (v6) - Unit-cell search (indexing) with several methods, from a GSAS-II project (.gpx)

Methods to choose from (--methods option, or a question asked at start):
  c  conograph   : the Conograph program (external executable, MIT licence), all crystal systems, very robust
  d  dichotomy   : Python rewrite of the DICVOL principle (dichotomy over volume shells)
  t  treor       : Python rewrite of the TREOR principle (trial-and-error on the low-angle lines)
  g  gsas        : native GSAS-II engine (GSASIIindex, SVD-Index type) - slow, especially for triclinic
The "dichotomy" and "treor" engines cover cubic to monoclinic (not triclinic). They are not the
original DICVOL / TREOR programs, but rewrites of their principle.

The script reads the peaks of the project (Index Peak List if it is filled, otherwise Peak List), runs
the chosen methods in parallel, refines each candidate cell on the peaks, recomputes M20 / F20 in the
same way for all, compares the methods, then asks which cells to send to GSAS-II (written to a COPY
of the project, in its "Unit Cells List").

Usage:
    python g2_autoindex.py project.gpx                        (asks for the methods)
    python g2_autoindex.py project.gpx --methods c,d,t        (all but GSAS-II)
    python g2_autoindex.py project.gpx --methods c --maxpeaks 25

Dependencies: numpy, scipy. GSAS-II is only needed for the "gsas" method and to write the cells
into the project.
Tip: peaks fitted in GSAS-II (Peak List > Peak fitting) give more accurate cells than peaks that
were only picked.
"""
import argparse, contextlib, io, json, multiprocessing, os, pickle, re, shutil, subprocess, sys, tempfile, time
import numpy as np

# --------------------------------------------------------------------------
# 1. Reading the .gpx (without importing GSAS-II)
# --------------------------------------------------------------------------
class _Stub(object):
    def __init__(self, *a, **k): pass
    def __setstate__(self, s): self.__dict__['state'] = s

_SAFE = ('numpy', 'builtins', 'collections', 'copyreg', '_codecs')
_BAD = ('eval', 'exec', 'open', '__import__', 'getattr', 'compile', 'system')

class _Unpickler(pickle.Unpickler):
    """Only instantiates numpy objects / basic types; everything else becomes an inert object."""
    def find_class(self, module, name):
        if module.split('.')[0] in _SAFE and name not in _BAD:
            return pickle.Unpickler.find_class(self, module, name)
        return type(str(name), (_Stub,), {})

def read_gpx(path):
    recs = []
    with open(path, 'rb') as f:
        while True:
            try:
                recs.append(_Unpickler(f, encoding='latin-1').load())
            except EOFError:
                break
    hists, phases = [], []
    for rec in recs:
        name = rec[0][0]
        if name.startswith('PWDR'):
            sub = dict((s[0], s[1]) for s in rec[1:])
            data = rec[0][1][1]
            hists.append(dict(name=name, x=np.array(data[0], float), y=np.array(data[1], float),
                              limits=sub.get('Limits'), inst=sub['Instrument Parameters'][0],
                              peaks=sub.get('Peak List', {}), ipeaks=sub.get('Index Peak List', [[], []])))
        elif name == 'Phases':
            for s in rec[1:]:
                g = s[1]['General']
                phases.append(dict(name=s[0], sg=g['SGData']['SpGrp'], cell=[float(v) for v in g['Cell'][1:8]]))
    return hists, phases

def inst_val(inst, key, default=None):
    v = inst.get(key)
    return default if v is None else v[1]

def get_wavelength(inst):
    lam = inst_val(inst, 'Lam')
    if lam is None:
        lam = inst_val(inst, 'Lam1')
    if lam is None:
        raise ValueError("Wavelength not found in the instrument parameters")
    return float(lam)

def fwhm_from_inst(inst, tth):
    """Full width at half maximum (deg) from the GSAS-II U,V,W,X,Y (centidegrees)."""
    th = np.radians(np.asarray(tth, float) / 2.)
    U, V, W = [float(inst_val(inst, k, 0.)) for k in 'UVW']
    X, Y = [float(inst_val(inst, k, 0.)) for k in 'XY']
    sig2 = np.maximum(U * np.tan(th) ** 2 + V * np.tan(th) + W, 0.5)      # centideg^2
    fg = np.sqrt(8. * np.log(2.) * sig2)
    fl = np.maximum(X / np.cos(th) + Y * np.tan(th), 0.)
    f = (fg ** 5 + 2.69269 * fg ** 4 * fl + 2.42843 * fg ** 3 * fl ** 2 + 4.47163 * fg ** 2 * fl ** 3
         + 0.07842 * fg * fl ** 4 + fl ** 5) ** 0.2
    return np.clip(f / 100., 0.02, 1.0)

def get_peaks(hist):
    """Returns (2theta, intensity, origin). The Index Peak List is preferred if it contains used peaks."""
    ip = hist['ipeaks'][0] if hist['ipeaks'] else []
    rows = [p for p in ip if len(p) > 2 and p[2]]
    if len(rows) >= 5:
        return np.array([p[0] for p in rows], float), np.array([p[1] for p in rows], float), 'Index Peak List'
    pk = hist['peaks'].get('peaks', []) if isinstance(hist['peaks'], dict) else hist['peaks']
    if len(pk) < 5:
        raise ValueError("Fewer than 5 peaks in the project: run a peak search in GSAS-II first")
    return np.array([p[0] for p in pk], float), np.array([p[2] for p in pk], float), 'Peak List'

# --------------------------------------------------------------------------
# 2. Crystallographic tools: calculated positions, M20, F20
# --------------------------------------------------------------------------
def cell_to_recip_metric(cell):
    a, b, c, al, be, ga = cell[:6]
    ca, cb, cg = [np.cos(np.radians(v)) for v in (al, be, ga)]
    G = np.array([[a * a, a * b * cg, a * c * cb], [a * b * cg, b * b, b * c * ca], [a * c * cb, b * c * ca, c * c]])
    return np.linalg.inv(G), np.sqrt(abs(np.linalg.det(G)))

_CENT = {'P': lambda h, k, l: np.ones(h.shape, bool),
         'I': lambda h, k, l: (h + k + l) % 2 == 0,
         'F': lambda h, k, l: ((h + k) % 2 == 0) & ((k + l) % 2 == 0),
         'A': lambda h, k, l: (k + l) % 2 == 0,
         'B': lambda h, k, l: (h + l) % 2 == 0,
         'C': lambda h, k, l: (h + k) % 2 == 0,
         'R': lambda h, k, l: (-h + k + l) % 3 == 0}

def calc_q(cell, qmax, cent='P'):
    """Sorted list of the distinct Q = 1/d^2 values (within 1e-7) up to qmax."""
    Gs, vol = cell_to_recip_metric(cell)
    a, b, c = cell[:3]
    dmin = 1. / np.sqrt(qmax)
    hm, km, lm = [int(np.ceil(v / dmin)) + 1 for v in (a, b, c)]
    h, k, l = np.meshgrid(np.arange(0, hm + 1), np.arange(-km, km + 1), np.arange(-lm, lm + 1), indexing='ij')
    h, k, l = h.ravel(), k.ravel(), l.ravel()
    keep = (h > 0) | ((h == 0) & (k > 0)) | ((h == 0) & (k == 0) & (l > 0))
    keep &= _CENT.get(cent, _CENT['P'])(h, k, l)
    h, k, l = h[keep], k[keep], l[keep]
    q = (Gs[0, 0] * h * h + Gs[1, 1] * k * k + Gs[2, 2] * l * l
         + 2 * (Gs[0, 1] * h * k + Gs[0, 2] * h * l + Gs[1, 2] * k * l))
    q = np.sort(q[q <= qmax * 1.0001])
    if len(q) == 0:
        return q, vol
    uniq = q[np.concatenate(([True], np.diff(q) > 1e-7 * max(q[-1], 1e-9)))]
    return uniq, vol

def unindexed_peaks(cell, cent, tth_obs, lam, zero=0., tol_deg=0.05):
    """Observed positions (2theta) with no calculated line within tol_deg."""
    tth = np.sort(np.asarray(tth_obs, float))
    qmax = (2. * np.sin(np.radians(tth[-1] / 2.)) / lam) ** 2 * 1.03
    qc, _ = calc_q(cell, qmax, cent)
    tc = 2. * np.degrees(np.arcsin(np.clip(lam * np.sqrt(qc) / 2., 0, 1))) + zero
    i = np.clip(np.searchsorted(tc, tth), 1, len(tc) - 1)
    d = np.minimum(np.abs(tth - tc[i - 1]), np.abs(tth - tc[i]))
    return [(float(t), float(x)) for t, x in zip(tth, d) if x > tol_deg]

def figures_of_merit(cell, cent, tth_obs, lam, zero=0., nfom=20, tol_deg=0.05):
    """M20 (de Wolff), F20 (Smith & Snyder), number of unindexed peaks among the first nfom."""
    tth = np.sort(np.asarray(tth_obs, float))[:nfom] - zero
    n = len(tth)
    qobs = (2. * np.sin(np.radians(tth / 2.)) / lam) ** 2
    qmax = qobs[-1]
    qc, vol = calc_q(cell, qmax * 1.02, cent)
    if len(qc) == 0:
        return dict(M=0., F=0., nunidx=n, ncalc=0, vol=vol, d2th=9.)
    idx = np.clip(np.searchsorted(qc, qobs), 1, len(qc) - 1) if len(qc) > 1 else np.zeros(n, int)
    lo = qc[np.clip(idx - 1, 0, len(qc) - 1)]; hi = qc[np.clip(idx, 0, len(qc) - 1)]
    qnear = np.where(np.abs(qobs - lo) < np.abs(qobs - hi), lo, hi)
    tthc = 2. * np.degrees(np.arcsin(np.clip(lam * np.sqrt(qnear) / 2., 0, 1)))
    d2 = np.abs(tth - tthc)
    nunidx = int(np.sum(d2 > tol_deg))
    ncalc = max(int(np.sum(qc <= qmax * (1 + 1e-9))), 1)
    dq = np.mean(np.abs(qobs - qnear))
    M = qmax / (2. * max(dq, 1e-12) * ncalc)
    F = n / (max(np.mean(d2), 1e-6) * ncalc)
    return dict(M=M, F=F, nunidx=nunidx, ncalc=ncalc, vol=vol, d2th=float(np.mean(d2)))

# --------------------------------------------------------------------------
# 3. Conograph engine
# --------------------------------------------------------------------------
_CONO_BRAVAIS = [  # (name in the XML, crystal system, centring, output tag)
    ('Cubic(F)', 'cubic', 'F'), ('Cubic(I)', 'cubic', 'I'), ('Cubic(P)', 'cubic', 'P'),
    ('Hexagonal', 'hexagonal', 'P'), ('Rhombohedral', 'rhombohedral', 'R'),
    ('Tetragonal(I)', 'tetragonal', 'I'), ('Tetragonal(P)', 'tetragonal', 'P'),
    ('Orthorhombic(F)', 'orthorhombic', 'F'), ('Orthorhombic(I)', 'orthorhombic', 'I'),
    ('Orthorhombic(C)', 'orthorhombic', 'C'), ('Orthorhombic(P)', 'orthorhombic', 'P'),
    ('Monoclinic(C)', 'monoclinic', 'C'), ('Monoclinic(P)', 'monoclinic', 'P'),
    ('Triclinic', 'triclinic', 'P')]

def find_conograph(user=None):
    cands = [user] if user else []
    cands += [os.environ.get('CONOGRAPH'), shutil.which('Conograph'), shutil.which('Conograph.exe'),
              os.path.expanduser('~/ProjectPowderConograph/Conograph/src/Conograph'),
              os.path.expanduser('~/ProjectPowderConograph/Conograph/src/Conograph.exe'),
              shutil.which('Conograph CUI.exe'),                                   # Windows version of Z-Code
              r'C:\Program Files (x86)\Conograph\Conograph CUI.exe',
              r'C:\Program Files\Conograph\Conograph CUI.exe']
    for c in cands:
        if c and os.path.isfile(os.path.expanduser(c)) and os.access(os.path.expanduser(c), os.X_OK):
            return os.path.abspath(os.path.expanduser(c))
    return None

def write_conograph_inputs(wd, hist, tth, inten, fwhm, lam, zero, search, npeaks, nthreads):
    with open(os.path.join(wd, 'cntl.inp.xml'), 'w', newline='\n') as f:
        f.write("<ZCodeParameters>\n  <ConographInputFile>\n"
                "    <ControlParamFile> g2.inp.xml </ControlParamFile>\n"
                "    <PeakDataFile> g2_pks.histogramIgor </PeakDataFile>\n"
                "    <OutputFile> output/g2.index.xml </OutputFile>\n"
                "  </ConographInputFile>\n</ZCodeParameters>\n")
    os.makedirs(os.path.join(wd, 'output'), exist_ok=True)
    outflags = ''.join('    <Output%s> 1 </Output%s>\n' % (t, t) for t in (
        'Triclinic', 'MonoclinicP', 'MonoclinicB', 'OrthorhombicP', 'OrthorhombicC', 'OrthorhombicI',
        'OrthorhombicF', 'TetragonalP', 'TetragonalI', 'Rhombohedral', 'Hexagonal', 'CubicP', 'CubicI', 'CubicF'))
    with open(os.path.join(wd, 'g2.inp.xml'), 'w', newline='\n', encoding='utf-8') as f:
        f.write('<?xml version="1.0" encoding="UTF-8" ?>\n<ZCodeParameters>\n  <ConographParameters>\n'
                '    <IsAngleDispersion> 1 </IsAngleDispersion>\n'
                '    <ConversionParameters>       </ConversionParameters>\n'
                '    <ZeroPointShiftParameter> %.5f </ZeroPointShiftParameter>\n'
                '    <WaveLength> %.6f </WaveLength>\n'
                '    <SearchLevel> %d </SearchLevel>\n'
                '    <MaxNumberOfPeaks> %s </MaxNumberOfPeaks>\n'
                '    <CriticalValueForLinearSum> 1.0 </CriticalValueForLinearSum>\n'
                '    <MinPrimitiveUnitCellVolume> AUTO </MinPrimitiveUnitCellVolume>\n'
                '    <MaxPrimitiveUnitCellVolume> AUTO </MaxPrimitiveUnitCellVolume>\n'
                '    <MaxNumberOfTwoDimTopographs> AUTO </MaxNumberOfTwoDimTopographs>\n'
                '    <MaxNumberOfLatticeCandidates> AUTO </MaxNumberOfLatticeCandidates>\n'
                '%s'
                '    <Resolution> 0.03 </Resolution>\n'
                '    <MaxNumberOfPeaksForFOM> 20 </MaxNumberOfPeaksForFOM>\n'
                '    <MinFOM> 3.0 </MinFOM>\n'
                '    <MaxNumberOfMillerIndicesInRange> AUTO </MaxNumberOfMillerIndicesInRange>\n'
                '    <MinNumberOfMillerIndicesInRange> AUTO </MinNumberOfMillerIndicesInRange>\n'
                '    <MaxUnitCellEdgeABC> 1000.0 </MaxUnitCellEdgeABC>\n'
                '    <MinUnitCellEdgeABC> 0.0 </MinUnitCellEdgeABC>\n'
                '    <NumberOfThreadsToUse> %s </NumberOfThreadsToUse>\n'
                '    <AxisForRhombohedralSymmetry> Hexagonal </AxisForRhombohedralSymmetry>\n'
                '    <AxisForMonoclinicSymmetry> B </AxisForMonoclinicSymmetry>\n'
                '    <ThresholdOnNormM> 1.9 </ThresholdOnNormM>\n'
                '    <ThresholdOnRevM> 1.0 </ThresholdOnRevM>\n'
                '    <MinDistanceBetweenLatticePoints> 2.0 </MinDistanceBetweenLatticePoints>\n'
                '  </ConographParameters>\n</ZCodeParameters>\n'
                % (zero, lam, 1 if search == 'regular' else 0, ('%d' % npeaks) if npeaks else 'AUTO',
                   outflags, nthreads))
    x, y = hist['x'], hist['y']
    # Same format as the files written by PeakSearch (4 columns, LF line endings, numbers with a dot):
    # this is what every Conograph version reads, including the older Windows version (2020).
    with open(os.path.join(wd, 'g2_pks.histogramIgor'), 'w', newline='\n', encoding='ascii') as f:
        f.write('IGOR\nWAVES/O wave0, wave1, sqrt_of_wave1, smth_wave1\nBEGIN\n')
        for a, b in zip(x, y):
            b = float(b)
            f.write('%10.5f %15.6E %15.6E %15.6E\n' % (float(a), b, np.sqrt(max(b, 1.)), b))
        f.write('END\nWAVES/O peak, peakpos, height, FWHM, Flag\nBEGIN\n')
        for i, (t, h, w) in enumerate(zip(tth, inten, fwhm)):
            f.write('%5d %15.6E %15.6E %15.6E %4d\n' % (i + 1, t, max(h, 1.), w, 1))
        f.write('END\n')

_NUM = r'[-+]?\d+\.?\d*(?:[eE][-+]?\d+)?'
_SYS = dict((n, (s, c)) for n, s, c in _CONO_BRAVAIS)

def parse_conograph_xml(path):
    """Extract all the candidate cells from the Conograph *.index.xml file."""
    txt = open(path, errors='replace').read()
    cands, seen = [], set()
    for num, blk in re.findall(r'<LatticeCandidate number="\s*(\d+)\s*">(.*?)</LatticeCandidate>', txt, flags=re.S):
        if num in seen:
            continue
        seen.add(num)
        def tag(t):
            m = re.search(r'<%s\b[^>]*>(.*?)</%s>' % (t, t), blk, flags=re.S)
            return m.group(1).strip() if m else None
        def num1(t):
            v = tag(t)
            return float(re.findall(_NUM, v)[0]) if v else float('nan')
        cell = tag('OptimizedLatticeParameters') or tag('ReducedLatticeParameters')
        vals = [float(v) for v in re.findall(_NUM, cell or '')][:6]
        if len(vals) < 6:
            continue
        brav = tag('CrystalSystem') or 'Triclinic'
        system, cent = _SYS.get(brav, ('triclinic', 'P'))
        cands.append(dict(engine='Conograph', label=num, cell=vals, bravais=brav, system=system, cent=cent,
                          M_cono=num1('FigureOfMeritWolff'), Mrev=num1('ReversedFigureOfMeritWolff'),
                          Msym=num1('SymmetricFigureOfMeritWolff')))
    return cands

def run_conograph(exe, hist, tth, inten, lam, zero=0., search='quick', npeaks=None, nthreads='MAX',
                  timeout=900, keep=None, verbose=True):
    wd = keep or tempfile.mkdtemp(prefix='g2cono_')
    os.makedirs(wd, exist_ok=True)
    fw = fwhm_from_inst(hist['inst'], tth)
    write_conograph_inputs(wd, hist, tth, inten, fw, lam, zero, search, npeaks, nthreads)
    t0 = time.time()
    try:
        # "quit" is essential: without it the program loops and fills the disk
        p = subprocess.run([exe], cwd=wd, input='quit\n' * 3, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, universal_newlines=True, timeout=timeout)
        log = p.stdout[-4000:]
    except subprocess.TimeoutExpired:
        log = 'Conograph stopped after %d s (timeout)' % timeout
    dt = time.time() - t0
    try:
        os.remove(os.path.join(wd, 'LOG_CONOGRAPH.txt'))
    except OSError:
        pass
    out = os.path.join(wd, 'output', 'g2.index.xml')
    if not os.path.isfile(out):
        raise RuntimeError("Conograph produced no result (work files kept in %s).\n%s" % (wd, log))
    return out, dt, wd

# --------------------------------------------------------------------------
# 3b. Native GSAS-II engine (GSASIIindex.DoIndexPeaks), one process per Bravais lattice
# --------------------------------------------------------------------------
_G2_BRAVAIS = [  # order imposed by GSAS-II: (name, crystal system, centring, relative max. time)
    ('Cubic-F', 'cubic', 'F', 0.2), ('Cubic-I', 'cubic', 'I', 0.2), ('Cubic-P', 'cubic', 'P', 0.2),
    ('Trigonal-R', 'rhombohedral', 'R', 0.3), ('Hexagonal-P', 'hexagonal', 'P', 0.3),
    ('Tetragonal-I', 'tetragonal', 'I', 0.3), ('Tetragonal-P', 'tetragonal', 'P', 0.3),
    ('Orthorhombic-F', 'orthorhombic', 'F', 0.4), ('Orthorhombic-I', 'orthorhombic', 'I', 0.4),
    ('Orthorhombic-A', 'orthorhombic', 'A', 0.4), ('Orthorhombic-B', 'orthorhombic', 'B', 0.4),
    ('Orthorhombic-C', 'orthorhombic', 'C', 0.4), ('Orthorhombic-P', 'orthorhombic', 'P', 0.4),
    ('Monoclinic-I', 'monoclinic', 'I', 0.7), ('Monoclinic-A', 'monoclinic', 'A', 0.7),
    ('Monoclinic-C', 'monoclinic', 'C', 0.7), ('Monoclinic-P', 'monoclinic', 'P', 0.7),
    ('Triclinic', 'triclinic', 'P', 1.0)]

def find_gsas2(user=None):
    """Return the folder to add to sys.path to import GSAS-II, or None."""
    cands = [user, os.environ.get('GSAS2DIR')]
    for base in ('~/g2main', '~/gsas2main', '~/gsas2full', '~/g2full', '~/GSAS-II', '~/gsas2'):
        cands += [os.path.join(base, 'GSAS-II'), base]
    cands.append(os.path.join(os.path.dirname(os.path.dirname(sys.executable)), 'GSAS-II'))
    for c in cands:
        if not c:
            continue
        c = os.path.abspath(os.path.expanduser(c))
        if os.path.isfile(os.path.join(c, 'GSASII', 'GSASIIindex.py')):
            return c                                  # recent version: GSASII package
        if os.path.isfile(os.path.join(c, 'GSASIIindex.py')):
            return c                                  # older layout: flat modules
    return None

def _import_g2index(g2dir):
    if g2dir and g2dir not in sys.path:
        sys.path.insert(0, g2dir)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        try:
            from GSASII import GSASIIindex as G2indx
        except ImportError:
            import GSASIIindex as G2indx
    return G2indx

def _native_worker(args):
    """Search for ONE Bravais lattice. Runs in rounds and stops as soon as a good cell comes out."""
    g2dir, ibrav, tth, inten, lam, zero, tmax = args
    t0 = time.time()
    try:
        G2indx = _import_g2index(g2dir)
    except Exception as e:
        return ibrav, [], 0., 'import failed: %s' % e
    cells = []
    peaks = [[float(t), float(i), True, False, 0, 0, 0,
              lam / (2. * np.sin(np.radians((t - zero) / 2.))), 0.] for t, i in zip(tth, inten)]
    bravais = [i == ibrav for i in range(18)]
    try:
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            ok, dmin, cc = G2indx.DoIndexPeaks(peaks, [0, zero, 4, 25.0], bravais, None, timeout=tmax)
    except Exception as e:
        return ibrav, cells, time.time() - t0, 'error: %s' % e
    # X20 (c[1]) = number of unindexed peaks among the first 20: cells leaving too many are discarded
    cells = [[float(v) for v in c[:10]] for c in (cc if ok else []) if c[1] <= 3]
    cells.sort(key=lambda c: -c[0])
    return ibrav, cells[:8], time.time() - t0, ''

# --------------------------------------------------------------------------
# 3c. Python engines: dichotomy (DICVOL principle) and trial-and-error (TREOR principle)
#     These are rewrites of the principle of these methods, not the original programs.
#     Crystal systems covered: cubic, tetragonal, hexagonal/trigonal, orthorhombic, monoclinic.
#     (Triclinic is left to Conograph: too slow in pure Python.)
# --------------------------------------------------------------------------
# In each crystal system, Q = 1/d^2 is LINEAR in a few parameters p:
#   cubic        Q = (h2+k2+l2) A
#   tetragonal    Q = (h2+k2) A + l2 C
#   hexagonal      Q = (h2+hk+k2) A + l2 C            (A = 4/(3a2))
#   orthorhombic Q = h2 A + k2 B + l2 C
#   monoclinic   Q = h2 A + k2 B + l2 C + hl D      (D = 2 a* c* cos(beta*), unique axis b)
_PY_SYSTEMS = ['cubic', 'tetragonal', 'hexagonal', 'orthorhombic', 'monoclinic']
_SYS_NPAR = {'cubic': 1, 'tetragonal': 2, 'hexagonal': 2, 'orthorhombic': 3, 'monoclinic': 4}
_SYS_MULT = {'cubic': 48., 'tetragonal': 16., 'hexagonal': 24., 'orthorhombic': 8., 'monoclinic': 4.}
_COSB_MAX = 0.75          # beta between 90 and ~131 degrees
_CENT_OPTIONS = {'cubic': 'PIF', 'tetragonal': 'PI', 'hexagonal': 'PR', 'orthorhombic': 'PCABIF',
                 'monoclinic': 'PCAI'}

def coef_matrix(system, hm):
    """Distinct rows of Q coefficients for all hkl up to index hm."""
    r = np.arange(0, hm + 1)
    if system == 'monoclinic':
        h, k, l = [v.ravel() for v in np.meshgrid(r, r, np.arange(-hm, hm + 1), indexing='ij')]
        C = np.stack([h * h, k * k, l * l, h * l], 1)
    else:
        h, k, l = [v.ravel() for v in np.meshgrid(r, r, r, indexing='ij')]
        if system == 'cubic':
            C = (h * h + k * k + l * l).reshape(-1, 1)
        elif system == 'tetragonal':
            C = np.stack([h * h + k * k, l * l], 1)
        elif system == 'hexagonal':
            C = np.stack([h * h + h * k + k * k, l * l], 1)
        else:
            C = np.stack([h * h, k * k, l * l], 1)
    C = np.unique(C, axis=0)
    return C[np.abs(C).sum(1) > 0].astype(float)

def params_to_cells(system, P):
    """Linear parameters (N x n) -> cells (N x 6)."""
    P = np.atleast_2d(np.asarray(P, float))
    N = len(P)
    out = np.empty((N, 6)); out[:, 3:] = 90.
    if system == 'cubic':
        out[:, 0] = out[:, 1] = out[:, 2] = 1. / np.sqrt(P[:, 0])
    elif system == 'tetragonal':
        out[:, 0] = out[:, 1] = 1. / np.sqrt(P[:, 0]); out[:, 2] = 1. / np.sqrt(P[:, 1])
    elif system == 'hexagonal':
        out[:, 0] = out[:, 1] = 2. / np.sqrt(3. * P[:, 0]); out[:, 2] = 1. / np.sqrt(P[:, 1]); out[:, 5] = 120.
    elif system == 'orthorhombic':
        out[:, :3] = 1. / np.sqrt(P[:, :3])
    else:
        A, B, C, D = P.T
        cb = np.clip(D / (2. * np.sqrt(A * C)), -0.999, 0.999)       # cos(beta*)
        sb = np.sqrt(1. - cb * cb)
        out[:, 0] = 1. / (np.sqrt(A) * sb); out[:, 1] = 1. / np.sqrt(B); out[:, 2] = 1. / (np.sqrt(C) * sb)
        out[:, 4] = 180. - np.degrees(np.arccos(cb))
    return out

def params_volume(system, P):
    P = np.atleast_2d(P)
    if system == 'cubic':
        return P[:, 0] ** -1.5
    if system == 'tetragonal':
        return 1. / (P[:, 0] * np.sqrt(P[:, 1]))
    if system == 'hexagonal':
        return 2. / (np.sqrt(3.) * P[:, 0] * np.sqrt(P[:, 1]))
    if system == 'orthorhombic':
        return 1. / np.sqrt(P[:, 0] * P[:, 1] * P[:, 2])
    return 1. / np.sqrt(np.maximum(P[:, 1] * (P[:, 0] * P[:, 2] - P[:, 3] ** 2 / 4.), 1e-30))

def eval_params(P, C, qobs, eps, max_bytes=6e7):
    """For each parameter set: number of observed lines indexed (within eps), mean Q deviation,
    number of calculated lines up to the last observed line."""
    P = np.atleast_2d(P)
    N, K, M = len(P), len(qobs), len(C)
    nidx = np.zeros(N, int); dq = np.zeros(N); ncalc = np.zeros(N, int)
    step = max(1, int(max_bytes / (8. * M * K)))
    for s in range(0, N, step):
        Q = P[s:s + step] @ C.T
        d = np.abs(Q[:, :, None] - qobs[None, None, :]).min(1)
        nidx[s:s + step] = (d <= eps).sum(1)
        dq[s:s + step] = np.minimum(d, 3. * eps).mean(1)
        ncalc[s:s + step] = (Q <= qobs[-1] + eps[-1]).sum(1)
    return nidx, dq, ncalc

def _prep_obs(tth, lam, zero, nlines, tol_deg):
    t = np.sort(np.asarray(tth, float))[:nlines] - zero
    th = np.radians(t / 2.)
    qobs = (2. * np.sin(th) / lam) ** 2
    eps = 2. * np.sin(2. * th) / lam ** 2 * np.radians(tol_deg)       # dQ for an error of tol_deg on 2theta
    return qobs, eps

def _vmax_system(system, qobs, vmax_user):
    """Largest sensible volume: at most ~4 times more calculated lines than observed lines."""
    est = 4. * len(qobs) * _SYS_MULT[system] / (4.19 * qobs[-1] ** 1.5)
    return min(vmax_user, est)

def _top_candidates(system, P, C, qobs, eps, nimp, engine, nkeep=12, relax=1.):
    if len(P) == 0:
        return []
    # group nearly identical solutions
    key = np.round(np.log(np.maximum(np.abs(P), 1e-12)) / 0.004).astype(np.int64)
    _, iu = np.unique(key, axis=0, return_index=True)
    P = P[iu]
    # relax > 1: the centre of a dichotomy box is not refined yet, so a larger deviation is accepted
    nidx, dq, ncalc = eval_params(P, C, qobs, eps * relax)
    ok = nidx >= len(qobs) - nimp
    P, dq, ncalc = P[ok], dq[ok], ncalc[ok]
    if len(P) == 0:
        return []
    m20 = qobs[-1] / (2. * np.maximum(dq, 1e-9) * np.maximum(ncalc, 1))
    o = np.argsort(-m20)[:nkeep]
    cells = params_to_cells(system, P[o])
    return [dict(engine=engine, label='', cell=[float(v) for v in c], system=system, cent='P', bravais='',
                 m20v=float(m)) for c, m in zip(cells, m20[o])]

# Early stop (DICVOL default behaviour): as soon as an engine has a good solution in a crystal system,
# its running searches in lower-symmetry systems are stopped.
_SYS_LEVEL = {'cubic': 0, 'hexagonal': 1, 'tetragonal': 1, 'orthorhombic': 2, 'monoclinic': 3}
_ENG_SLOT = {'dichotomie': 0, 'treor': 1}
_STOP = None

def _init_pool(shared):
    global _STOP
    _STOP = shared

def _should_stop(engine, system):
    if _STOP is None:
        return False
    v = _STOP[_ENG_SLOT[engine]]
    return v > 0 and (v - 1) < _SYS_LEVEL[system]

def _signal_found(engine, system):
    if _STOP is None:
        return
    k, lev = _ENG_SLOT[engine], _SYS_LEVEL[system] + 1
    with _STOP.get_lock():
        if _STOP[k] == 0 or lev < _STOP[k]:
            _STOP[k] = lev

_STOP_MSG = 'stopped: solution already found in a higher symmetry'

# ---------------- trial-and-error (TREOR principle) ----------------
def _trial_rows(system):
    """Small indices tried for the basis lines."""
    if system == 'cubic':
        return coef_matrix(system, 4)[:24]
    if system in ('tetragonal', 'hexagonal'):
        C = coef_matrix(system, 4)
        return C[(C[:, 0] <= 13) & (C[:, 1] <= 16)]
    if system == 'orthorhombic':
        return coef_matrix(system, 2)
    r = np.arange(0, 3)
    h, k, l = [v.ravel() for v in np.meshgrid(r, r, np.arange(-2, 3), indexing='ij')]
    m = (h + k + np.abs(l) <= 3) & (h + k + np.abs(l) > 0) & ~((h == 0) & (l < 0))
    return np.unique(np.stack([h * h, k * k, l * l, h * l], 1)[m], axis=0).astype(float)

def treor_system(system, tth, lam, zero, opt):
    """Trial-and-error: small hkl are assigned to a few low-angle lines, the cell is derived from them
    (linear system), and the cells that index all lines (except nimp) are kept."""
    import itertools
    t0 = time.time()
    n = _SYS_NPAR[system]
    qobs, eps = _prep_obs(tth, lam, zero, opt['nlines'], opt['tol'])
    if len(qobs) < n + 3:
        return [], 0., 'too few lines'
    amax, amin = opt['amax'], 2.0
    hm = int(min(10, np.ceil(amax * np.sqrt(qobs[-1])) + 1))
    C = coef_matrix(system, hm)
    pmin = max(1. / amax ** 2, qobs[-1] / hm ** 2); pmax = 1. / amin ** 2
    if system == 'hexagonal':
        pmin_a, pmax_a = pmin * 4. / 3., pmax * 4. / 3.
    vmax = _vmax_system(system, qobs, opt['vmax'])
    T = _trial_rows(system)
    nb = {1: 4, 2: 5, 3: 6, 4: 6}[n]
    nb = min(nb, len(qobs))
    idx = np.indices((len(T),) * n).reshape(n, -1).T
    mats = T[idx]                                        # (T^n, n, n)
    good = np.abs(np.linalg.det(mats)) > 0.5
    mats = mats[good]
    sols = []
    msg = ''
    for combo in itertools.combinations(range(nb), n):
        if time.time() - t0 > opt['budget']:
            msg = 'interrupted (time budget)'
            break
        if opt.get('early') and _should_stop('treor', system):
            msg = _STOP_MSG
            break
        qb = qobs[list(combo)]
        p = np.linalg.solve(mats, np.broadcast_to(qb, (len(mats), n))[..., None])[..., 0]
        if system == 'monoclinic':
            p[:, 3] = np.abs(p[:, 3])
            swap = p[:, 0] > p[:, 2]
            p[swap, 0], p[swap, 2] = p[swap, 2].copy(), p[swap, 0].copy()
            ok = (np.all(p[:, :3] >= pmin, 1) & np.all(p[:, :3] <= pmax, 1)
                  & (p[:, 3] <= 2. * _COSB_MAX * np.sqrt(np.abs(p[:, 0] * p[:, 2]))))
        elif system == 'hexagonal':
            ok = (p[:, 0] >= pmin_a) & (p[:, 0] <= pmax_a) & (p[:, 1] >= pmin) & (p[:, 1] <= pmax)
        else:
            if system == 'orthorhombic':
                p = np.sort(p, axis=1)
            ok = np.all(p >= pmin, 1) & np.all(p <= pmax, 1)
        p = p[ok & np.all(np.isfinite(p), 1)]
        if len(p) == 0:
            continue
        p = p[params_volume(system, p) <= vmax]
        if len(p) == 0:
            continue
        key = np.round(np.log(np.maximum(p, 1e-12)) / 0.002).astype(np.int64)
        _, iu = np.unique(key, axis=0, return_index=True)
        p = p[iu]
        nidx, dq, ncalc = eval_params(p, C, qobs, eps)
        keep = nidx >= len(qobs) - opt['nimp']
        if keep.any():
            sols.append(p[keep])
    P = np.concatenate(sols) if sols else np.zeros((0, n))
    return _top_candidates(system, P, C, qobs, eps, opt['nimp'], 'Trial-and-error'), time.time() - t0, msg

# ---------------- dichotomy (DICVOL principle) ----------------
def _box_volume_bounds(system, lo, hi):
    if system == 'monoclinic':
        vmin = 1. / np.sqrt(hi[:, 1] * np.maximum(hi[:, 0] * hi[:, 2] - lo[:, 3] ** 2 / 4., 1e-30))
        vmax = 1. / np.sqrt(lo[:, 1] * np.maximum(lo[:, 0] * lo[:, 2] - hi[:, 3] ** 2 / 4., 1e-30))
        return vmin, vmax
    return params_volume(system, hi), params_volume(system, lo)

def _box_valid(system, lo, hi):
    if system == 'orthorhombic':                       # order A <= B <= C (a >= b >= c)
        return (lo[:, 0] <= hi[:, 1]) & (lo[:, 1] <= hi[:, 2])
    if system == 'monoclinic':                         # A <= C and beta* allowed
        return (lo[:, 0] <= hi[:, 2]) & (lo[:, 3] <= 2. * _COSB_MAX * np.sqrt(hi[:, 0] * hi[:, 2]))
    return np.ones(len(lo), bool)

def _box_test(lo, hi, Cp, Cn, qlo, qhi, nimp, max_bytes=8e7):
    """A box is kept if every observed line falls in the [Qmin, Qmax] interval of at least one hkl."""
    N, M = len(lo), len(Cp)
    keep = np.zeros(N, bool)
    step = max(1, int(max_bytes / (16. * M)))
    for s in range(0, N, step):
        l, h = lo[s:s + step], hi[s:s + step]
        Qmin = l @ Cp.T + h @ Cn.T
        Qmax = h @ Cp.T + l @ Cn.T
        alive = np.arange(len(l)); miss = np.zeros(len(l), int)
        for i in range(len(qlo)):
            ok = ((Qmin <= qhi[i]) & (Qmax >= qlo[i])).any(1)
            miss[alive[~ok]] += 1
            sel = miss[alive] <= nimp
            if not sel.all():
                alive, Qmin, Qmax = alive[sel], Qmin[sel], Qmax[sel]
            if len(alive) == 0:
                break
        keep[s + alive] = True
    return keep

def _split(lo, hi):
    n = lo.shape[1]
    mid = 0.5 * (lo + hi)
    L, H = [], []
    for bits in range(2 ** n):
        b = np.array([(bits >> j) & 1 for j in range(n)], bool)
        L.append(np.where(b, mid, lo)); H.append(np.where(b, hi, mid))
    return np.concatenate(L), np.concatenate(H)

def dicho_system(system, tth, lam, zero, opt):
    """Dichotomy: the parameter space is split into boxes; any box in which an observed line cannot be
    indexed by any hkl is discarded, the others are halved, and so on.
    Search by shells of increasing volume: stops at the first shell that contains solutions."""
    t0 = time.time()
    n = _SYS_NPAR[system]
    qobs, eps = _prep_obs(tth, lam, zero, opt['nlines'], opt['tol'])
    if len(qobs) < n + 3:
        return [], 0., 'too few lines'
    amax, amin = opt['amax'], 2.0
    hm = int(min(10, np.ceil(amax * np.sqrt(qobs[-1])) + 1))
    C = coef_matrix(system, hm)
    Cp, Cn = np.maximum(C, 0.), np.minimum(C, 0.)
    qlo, qhi = qobs - eps, qobs + eps
    pmin = max(1. / amax ** 2, qobs[-1] / hm ** 2); pmax = 1. / amin ** 2
    vmax = _vmax_system(system, qobs, opt['vmax'])
    ratio = 1.30
    n0 = int(np.ceil(np.log(pmax / pmin) / np.log(ratio)))
    e = pmin * (pmax / pmin) ** (np.arange(n0 + 1) / float(n0))
    nlev = 7
    # initial boxes
    if system == 'cubic':
        lo, hi = e[:-1, None], e[1:, None]
    elif system in ('tetragonal', 'hexagonal'):
        f = 4. / 3. if system == 'hexagonal' else 1.
        i, j = [v.ravel() for v in np.meshgrid(np.arange(n0), np.arange(n0), indexing='ij')]
        lo = np.stack([f * e[i], e[j]], 1); hi = np.stack([f * e[i + 1], e[j + 1]], 1)
    else:
        i, j, k = [v.ravel() for v in np.meshgrid(np.arange(n0), np.arange(n0), np.arange(n0), indexing='ij')]
        lo = np.stack([e[i], e[j], e[k]], 1); hi = np.stack([e[i + 1], e[j + 1], e[k + 1]], 1)
        if system == 'monoclinic':
            m = lo[:, 0] <= hi[:, 2]
            lo, hi = lo[m], hi[m]
            nd = 4
            dmax = 2. * _COSB_MAX * np.sqrt(hi[:, 0] * hi[:, 2])
            L, H = [], []
            for q in range(nd):
                L.append(np.column_stack([lo, dmax * q / nd])); H.append(np.column_stack([hi, dmax * (q + 1) / nd]))
            lo, hi = np.concatenate(L), np.concatenate(H)
    m = _box_valid(system, lo, hi)
    lo, hi = lo[m], hi[m]
    bvmin, bvmax = _box_volume_bounds(system, lo, hi)
    shells = vmax * np.array([0., 0.08, 0.16, 0.28, 0.42, 0.60, 0.80, 1.0])
    msg, found = '', []
    nimp = opt['nimp']
    for s in range(len(shells) - 1):
        v1, v2 = shells[s], shells[s + 1]
        m = (bvmax >= v1) & (bvmin <= v2)
        stack = [(lo[m], hi[m], 0)]
        centers = []
        while stack:
            if time.time() - t0 > opt['budget']:
                msg = 'interrupted (time budget), volume explored < %.0f A3' % v1
                stack = []
                break
            if opt.get('early') and _should_stop('dichotomie', system):
                msg = _STOP_MSG
                stack = []
                break
            l, h, lev = stack.pop()
            if len(l) == 0:
                continue
            if len(l) > 20000:                           # processed in batches (memory)
                stack.append((l[20000:], h[20000:], lev))
                l, h = l[:20000], h[:20000]
            k = _box_valid(system, l, h)
            a, b = _box_volume_bounds(system, l, h)
            k &= (b >= v1) & (a <= v2)
            l, h = l[k], h[k]
            if len(l) == 0:
                continue
            k = _box_test(l, h, Cp, Cn, qlo, qhi, nimp)
            l, h = l[k], h[k]
            if len(l) == 0:
                continue
            if lev >= nlev:
                centers.append(0.5 * (l + h))
            else:
                l2, h2 = _split(l, h)
                stack.append((l2, h2, lev + 1))
        if centers:
            found = np.concatenate(centers)
            break
        if msg:
            break
    P = found if len(found) else np.zeros((0, n))
    if system == 'monoclinic' and len(P):
        P = P[P[:, 3] < 2. * 0.999 * np.sqrt(P[:, 0] * P[:, 2])]
    return _top_candidates(system, P, C, qobs, eps, nimp, 'Dichotomy', relax=3.), time.time() - t0, msg

def mono_standard(cell):
    """Reduce the (a, c) plane of a monoclinic cell: a and c as short as possible, beta >= 90, a <= c."""
    a, b, c, be = cell[0], cell[1], cell[2], np.radians(cell[4])
    u = np.array([a, 0.]); v = np.array([c * np.cos(be), c * np.sin(be)])
    for _ in range(50):
        if u @ u > v @ v:
            u, v = v, u
        m = np.round((u @ v) / (u @ u))
        if m == 0:
            break
        v = v - m * u
    if u @ v > 0:
        v = -v
    lu, lv = np.sqrt(u @ u), np.sqrt(v @ v)
    beta = np.degrees(np.arccos(np.clip((u @ v) / (lu * lv), -1, 1)))
    return [float(lu), float(b), float(lv), 90., float(beta), 90.]

def assign_centering(c, tth, lam, zero):
    """The Python engines look for a P cell. It is refined (cell + zero), then a centred lattice is tested:
    if it indexes all lines as well, it gives fewer calculated lines, hence a better M20."""
    system = c['system']
    cell = list(c['cell'])
    if system == 'monoclinic':
        cell = mono_standard(cell)
    elif system == 'orthorhombic':                     # display convention: a <= b <= c
        cell = sorted(cell[:3]) + [90., 90., 90.]
    z = zero
    try:
        cell, z, _ = refine_cell(cell, system, 'P', tth, lam, zero)
    except Exception:
        pass
    best, bm, bn = 'P', None, None
    for cent in _CENT_OPTIONS.get(system, 'P'):
        try:
            f = figures_of_merit(cell, cent, tth, lam, z, 20)
            fa = figures_of_merit(cell, cent, tth, lam, z, len(tth))
        except Exception:
            continue
        if cent == 'P':
            bm, bn = f['M'], fa['nunidx']
        elif bm is not None and fa['nunidx'] <= bn and f['M'] > bm * 1.05:
            best, bm = cent, f['M']
    if system == 'monoclinic' and best == 'A':         # convention: C rather than A (swap a and c)
        cell = [cell[2], cell[1], cell[0], 90., cell[4], 90.]; best = 'C'
    if system == 'hexagonal' and best == 'R':
        system = 'rhombohedral'
    names = dict(((sy, ce), nm) for nm, sy, ce, _ in _G2_BRAVAIS)
    return dict(c, cell=[float(v) for v in cell], cent=best, system=system,
                bravais=names.get((system, best), system))

def _py_worker(args):
    """One task = one Python engine on one crystal system (run in a separate process).
    Successive passes while nothing is found: strict, then one unindexed line allowed,
    then a wider angular tolerance (zero error, inaccurate peaks)."""
    engine, system, tth, lam, zero, opt = args
    fn = dicho_system if engine == 'dichotomie' else treor_system
    tth = np.asarray(tth, float)
    cands, dt, msg, note = [], 0., '', ''
    # stages: each stage groups one or two variants (nimp = unindexed lines allowed, tolerance factor)
    stages = [[(0, 1.)], [(0, 1.7), (1, 1.)], [(1, 1.7)]]
    try:
        for stage in stages:
            notes = []
            for nimp, ftol in stage:
                left = opt['budget'] - dt
                if left < 2.:
                    msg = msg or 'interrupted (time budget)'
                    break
                o = dict(opt, nimp=nimp, tol=opt['tol'] * ftol, budget=left)
                cc, d, m = fn(system, tth, lam, zero, o)
                dt += d
                msg = msg or m
                if cc:
                    cands += cc
                    if ftol > 1.:
                        notes.append('tolerance %.3f deg' % o['tol'])
                    if nimp:
                        notes.append('1 unindexed line allowed')
                if m:
                    break
            if cands or msg:
                note = ('found with ' + ' / '.join(notes)) if notes else ''
                break
        if cands and max(c['m20v'] for c in cands) >= 10.:
            _signal_found(engine, system)
    except Exception as e:
        return engine, system, [], dt, 'error: %s' % e
    return engine, system, cands, dt, msg or note

# --------------------------------------------------------------------------
# 4. Cell refinement on the peaks, comparison, ranking
# --------------------------------------------------------------------------
def _pack(cell, system):
    a, b, c, al, be, ga = cell[:6]
    if system == 'cubic': return [a]
    if system in ('tetragonal', 'hexagonal', 'rhombohedral'): return [a, c]
    if system == 'orthorhombic': return [a, b, c]
    if system == 'monoclinic': return [a, b, c, be]
    return [a, b, c, al, be, ga]

def _unpack(p, system):
    if system == 'cubic': return [p[0], p[0], p[0], 90., 90., 90.]
    if system == 'tetragonal': return [p[0], p[0], p[1], 90., 90., 90.]
    if system in ('hexagonal', 'rhombohedral'): return [p[0], p[0], p[1], 90., 90., 120.]
    if system == 'orthorhombic': return [p[0], p[1], p[2], 90., 90., 90.]
    if system == 'monoclinic': return [p[0], p[1], p[2], 90., p[3], 90.]
    return list(p[:6])

def refine_cell(cell, system, cent, tth_obs, lam, zero0=0., tol_deg=0.06, refine_zero=True):
    """Least squares on 2theta (cell + zero), using only the peaks indexed within tol_deg."""
    try:
        from scipy.optimize import least_squares
    except ImportError:
        return list(cell[:6]), zero0, 0
    tth = np.sort(np.asarray(tth_obs, float))
    qmax = (2. * np.sin(np.radians(tth[-1] / 2.)) / lam) ** 2 * 1.03
    def nearest(p):
        c = _unpack(p[:-1], system)
        qc, _ = calc_q(c, qmax, cent)
        tc = 2. * np.degrees(np.arcsin(np.clip(lam * np.sqrt(qc) / 2., 0, 1))) + p[-1]
        i = np.clip(np.searchsorted(tc, tth), 1, len(tc) - 1)
        return np.where(np.abs(tth - tc[i - 1]) < np.abs(tth - tc[i]), tc[i - 1], tc[i])
    p = np.array(_pack(cell, system) + [zero0], float)
    used = 0
    for _ in range(3):
        try:
            sel = np.abs(tth - nearest(p)) < tol_deg
        except Exception:
            break
        used = int(sel.sum())
        if used < len(p) + 2:
            break
        def res(pp):
            if not refine_zero:
                pp = np.concatenate((pp[:-1], [zero0]))
            try:
                return (tth - nearest(pp))[sel]
            except Exception:
                return np.full(used, 1.)
        lo = np.concatenate((p[:-1] * 0.97, [zero0 - 0.15])); hi = np.concatenate((p[:-1] * 1.03, [zero0 + 0.15]))
        r = least_squares(res, p, bounds=(np.minimum(lo, hi), np.maximum(lo, hi)), diff_step=1e-5)
        p = r.x
    if not refine_zero:
        p[-1] = zero0
    return _unpack(p[:-1], system), float(p[-1]), used

def same_lattice(c1, cent1, c2, cent2, tol=0.012):
    """Do two cells describe the same lattice? (independent of the choice of axes)"""
    v1, v2 = prim_volume(c1, cent1), prim_volume(c2, cent2)
    if abs(v1 - v2) > 0.05 * v2:                       # excludes supercells and subcells
        return False
    return _same_sig(_qsig(c1, cent1), _qsig(c2, cent2), tol)

_CENT_MULT = {'P': 1., 'A': 2., 'B': 2., 'C': 2., 'I': 2., 'F': 4., 'R': 3.}

def prim_volume(cell, cent):
    return cell_to_recip_metric(cell)[1] / _CENT_MULT.get(cent, 1.)

def _qsig(cell, cent, nq=40):
    q, _ = calc_q(cell, 1.0, cent)
    return q[:nq]

def _same_sig(q1, q2, tol=0.006):
    """Same lattice if, over the common range, every calculated Q of one has a neighbour in the other (within
    2*tol, relative). Set comparison: insensitive to the choice of axes and to the split lines of a
    lower-symmetry description (e.g. monoclinic with beta = 90.03)."""
    if len(q1) < 8 or len(q2) < 8:
        return False
    qlim = min(q1[-1], q2[-1]) * 0.98
    a, b = q1[q1 <= qlim], q2[q2 <= qlim]
    if len(a) < 6 or len(b) < 6:
        return False
    def covered(x, y):
        i = np.clip(np.searchsorted(y, x), 1, len(y) - 1)
        d = np.minimum(np.abs(x - y[i - 1]), np.abs(x - y[i]))
        return bool(np.all(d / x < 2 * tol))
    return covered(a, b) and covered(b, a)

_SYM_ORDER = ['cubic', 'hexagonal', 'rhombohedral', 'tetragonal', 'orthorhombic', 'monoclinic', 'triclinic']

def rank_candidates(cands, tth, lam, zero, nfom=20, refine=True, nkeep=60):
    out = []
    # pre-sort without refinement: only the best candidates are refined (saves time)
    if refine and len(cands) > nkeep:
        pre = []
        for c in cands:
            try:
                f = figures_of_merit(c['cell'], c['cent'], tth, lam, zero, len(tth))
                f20 = figures_of_merit(c['cell'], c['cent'], tth, lam, zero, nfom)
                pre.append((f20['M'] * (1. - f['nunidx'] / float(len(tth))) ** 2, id(c), c))
            except Exception:
                pass
        pre.sort(key=lambda t: -t[0])
        cands, per = [t[2] for t in pre[:nkeep]], {}
        for t in pre[nkeep:]:                      # and always the 5 best of each lattice type,
            k = (t[2]['system'], t[2]['cent'])     # because a zero error penalises mostly the high symmetries
            if per.get(k, 0) < 5:
                per[k] = per.get(k, 0) + 1
                cands.append(t[2])
    for c in cands:
        cell, z = c['cell'], zero
        try:
            if refine:
                cell, z, _ = refine_cell(c['cell'], c['system'], c['cent'], tth, lam, zero)
            fom = figures_of_merit(cell, c['cent'], tth, lam, z, nfom)
            allp = figures_of_merit(cell, c['cent'], tth, lam, z, len(tth))
        except Exception:
            continue
        d = dict(c); d.update(cell_ref=cell, zero=z, M20=fom['M'], F20=fom['F'], nunidx20=fom['nunidx'],
                             ncalc20=fom['ncalc'], vol=fom['vol'], nunidx_all=allp['nunidx'], nobs=len(tth),
                             sig=_qsig(cell, c['cent']), vprim=prim_volume(cell, c['cent']),
                             engines=set([c['engine']]))
        # score = M20, penalised by unindexed peaks, with a small bonus for the highest symmetry
        # (for equal quality the most symmetric description is tried first)
        d['score'] = (d['M20'] * (1. - d['nunidx_all'] / float(max(d['nobs'], 1))) ** 2
                      * (1. + 0.08 * (len(_SYM_ORDER) - 1 - _SYM_ORDER.index(d['system']))))
        out.append(d)
    # merging of equivalent cells (same lattice, whatever the choice of axes). The main description is
    # the one with the best score or, for close scores, the highest symmetry. Descriptions of the same lattice in
    # ANOTHER crystal system are kept apart ("alts"): with pseudo-symmetry (e.g. monoclinic with
    # a ~ c, which looks like orthorhombic C), the lower-symmetry description is the true one.
    out.sort(key=lambda d: (-d['score']))
    uniq = []
    for d in out:
        for u in uniq:
            if abs(d['vprim'] - u['vprim']) < 0.04 * u['vprim'] and _same_sig(d['sig'], u['sig']):
                eng = u['engines'] | d['engines']
                alts = u.get('alts', {})
                if d['system'] == u['system']:
                    pass
                elif (_SYM_ORDER.index(d['system']) < _SYM_ORDER.index(u['system'])
                        and d['score'] > 0.8 * u['score']):
                    old = dict((k, v) for k, v in u.items() if k != 'alts')
                    old['engines'] = set(old['engines'])
                    alts[old['system']] = old
                    alts.pop(d['system'], None)
                    u.clear(); u.update(d)
                else:
                    cur = alts.get(d['system'])
                    if cur is None:
                        alts[d['system']] = dict(d, engines=set(d['engines']))
                    elif d['cent'] == 'P' and cur['cent'] != 'P':      # the primitive description is preferred
                        alts[d['system']] = dict(d, engines=set(d['engines']) | cur['engines'])
                    else:
                        cur['engines'] |= d['engines']
                u['engines'] = eng
                u['alts'] = alts
                break
        else:
            uniq.append(d)
    uniq.sort(key=lambda d: -d['score'])
    # final list: each lattice followed (for the first 3) by its lower-symmetry descriptions
    final = []
    for i, u in enumerate(uniq):
        alts = u.pop('alts', {})
        u['equiv_of'] = 0
        final.append(u)
        main_rank = len(final)
        if i < 3:
            if (u['system'] == 'orthorhombic' and u['cent'] in 'ABC'
                    and alts.get('monoclinic', {}).get('cent') != 'P'):
                d = _derive_mono_from_ortho_c(u, tth, lam, zero, nfom)
                if d is not None:
                    alts['monoclinic'] = d
            for sysname in _SYM_ORDER:
                if sysname in alts and _SYM_ORDER.index(sysname) > _SYM_ORDER.index(u['system']):
                    al = alts[sysname]
                    al['equiv_of'] = main_rank
                    final.append(al)
    return final

def _derive_mono_from_ortho_c(u, tth, lam, zero, nfom=20):
    """A one-face-centred orthorhombic lattice is also a monoclinic P lattice with two equal parameters.
    This monoclinic cell is built and refined freely (a, b, c, beta independent)."""
    try:
        a, b, c = u['cell_ref'][:3]
        if u['cent'] == 'A':
            a, b, c = b, c, a            # centred face (b, c) -> moved to (a, b)
        elif u['cent'] == 'B':
            a, b, c = a, c, b
        e = 0.5 * np.sqrt(a * a + b * b)
        beta = np.degrees(np.arccos((a * a - b * b) / (a * a + b * b)))
        if beta < 90.:
            beta = 180. - beta
        cell0 = [e, c, e, 90., beta, 90.]
        cell, z, _ = refine_cell(cell0, 'monoclinic', 'P', tth, lam, zero)
        cell = mono_standard(cell)
        fom = figures_of_merit(cell, 'P', tth, lam, z, nfom)
        allp = figures_of_merit(cell, 'P', tth, lam, z, len(tth))
        d = dict(engine='derived', label='', cell=cell, bravais='Monoclinic-P', system='monoclinic', cent='P',
                 cell_ref=cell, zero=z, M20=fom['M'], F20=fom['F'], nunidx20=fom['nunidx'], ncalc20=fom['ncalc'],
                 vol=fom['vol'], nunidx_all=allp['nunidx'], nobs=len(tth), sig=_qsig(cell, 'P'),
                 vprim=prim_volume(cell, 'P'), engines=set(['derived']))
        d['score'] = d['M20'] * (1. - d['nunidx_all'] / float(max(d['nobs'], 1))) ** 2
        return d
    except Exception:
        return None

def format_table(ranked, nmax=12, ref=None):
    L = []
    L.append('%3s %-15s %8s %8s %8s %7s %7s %7s %9s %6s %6s %7s  %-18s %s' % (
        '#', 'lattice', 'a', 'b', 'c', 'alpha', 'beta', 'gamma', 'V(A3)', 'M20', 'F20', 'unidx', 'found by', ''))
    for i, d in enumerate(ranked[:nmax]):
        c = d['cell_ref']
        flag = ''
        if d.get('equiv_of'):
            flag = '= same lattice as no. %d, lower symmetry' % d['equiv_of']
        if ref is not None and same_lattice(c, d['cent'], ref[0], ref[1]):
            flag = (flag + ' ; ' if flag else '') + '<= project phase'
        L.append('%3d %-15s %8.4f %8.4f %8.4f %7.3f %7.3f %7.3f %9.2f %6.1f %6.1f %3d/%-3d  %-18s %s' % (
            i + 1, d['bravais'], c[0], c[1], c[2], c[3], c[4], c[5], d['vol'], d['M20'], d['F20'],
            d['nunidx_all'], d['nobs'], '+'.join(sorted(d['engines'])), flag))
    return '\n'.join(L)

# --------------------------------------------------------------------------
# 4b. Sending the chosen cells to GSAS-II (copy of the project, Unit Cells List)
# --------------------------------------------------------------------------
_IBRAV = {('cubic', 'F'): 0, ('cubic', 'I'): 1, ('cubic', 'P'): 2, ('rhombohedral', 'R'): 3,
          ('hexagonal', 'P'): 4, ('tetragonal', 'I'): 5, ('tetragonal', 'P'): 6,
          ('orthorhombic', 'F'): 7, ('orthorhombic', 'I'): 8, ('orthorhombic', 'A'): 9,
          ('orthorhombic', 'B'): 10, ('orthorhombic', 'C'): 11, ('orthorhombic', 'P'): 12,
          ('monoclinic', 'I'): 13, ('monoclinic', 'A'): 14, ('monoclinic', 'C'): 15,
          ('monoclinic', 'P'): 16, ('triclinic', 'P'): 17}
_BRAV_SYMB = ['Fm3m', 'Im3m', 'Pm3m', 'R3-H', 'P6/mmm', 'I4/mmm', 'P4/mmm', 'Fmmm', 'Immm', 'Ammm', 'Bmmm',
              'Cmmm', 'Pmmm', 'I2/m', 'A2/m', 'C2/m', 'P2/m', 'P1']
_BRAV_SG = ['F m 3 m', 'I m 3 m', 'P m 3 m', 'R 3 m', 'P 6/m m m', 'I 4/m m m', 'P 4/m m m', 'F m m m',
            'I m m m', 'A m m m', 'B m m m', 'C m m m', 'P m m m', 'I 2/m', 'A 2/m', 'C 2/m', 'P 2/m', 'P -1']

def ask_selection(n, default=5):
    """Ask the user for the numbers of the cells to send. Returns a list of indices (0-based)."""
    if not sys.stdin.isatty():
        return []
    try:
        txt = input("\nCells to send to GSAS-II for visual checking?\n"
                    "  numbers separated by commas (e.g. 1,3), 'a' = the first %d, Enter = none: "
                    % min(default, n)).strip().lower()
    except (EOFError, KeyboardInterrupt):
        return []
    return parse_selection(txt, n, default)

def parse_selection(txt, n, default=5):
    if not txt:
        return []
    if txt in ('a', 'all', 'tout', 'toutes'):
        return list(range(min(default, n)))
    sel = []
    for t in re.split(r'[,; ]+', txt):
        if t.isdigit() and 1 <= int(t) <= n and int(t) - 1 not in sel:
            sel.append(int(t) - 1)
    return sel

def build_unit_cells_data(old_uc, chosen, tth_max, lam):
    """Build the content of the GSAS-II 'Unit Cells List' item from the chosen cells.
    chosen: list of dicts with cell_ref, system, cent, M20, nunidx20, vol, zero."""
    cells = []
    for k, d in enumerate(chosen):
        c = d['cell_ref']
        ib = _IBRAV.get((d['system'], d['cent']), 17)
        cells.append([float(d['M20']), int(d['nunidx20']), ib] + [float(v) for v in c[:6]] + [float(d['vol']),
                     k == 0, True])                  # [M20, X20, ibrav, a..gamma, V, 'use', 'keep']
    uc = old_uc or []
    controls = list(uc[0]) if len(uc) > 0 and len(uc[0]) >= 12 else [0, 0.0, 4, 25.0, 0, 'P1', 1., 1., 1., 90., 90., 90.]
    ssopt = uc[4] if len(uc) > 4 and isinstance(uc[4], dict) else {}
    magcells = uc[5] if len(uc) > 5 else []
    b = chosen[0]
    ib = _IBRAV.get((b['system'], b['cent']), 17)
    controls[1] = float(b['zero'])                   # zero refined with the best cell
    controls[5] = _BRAV_SYMB[ib]
    controls[6:12] = [float(v) for v in b['cell_ref'][:6]]
    controls = controls[:12] + [float(b['vol']), _BRAV_SG[ib]] + list(controls[14:15] or [[]])
    bravais = [i == ib for i in range(18)]
    dmin = float(lam / (2. * np.sin(np.radians(tth_max / 2.)))) - 0.005
    return [controls, bravais, cells, dmin, ssopt, magcells]

def build_index_peaks(tth, inten, lam):
    rows = [[float(t), float(i), True, False, 0, 0, 0,
             float(lam / (2. * np.sin(np.radians(t / 2.)))), 0.] for t, i in zip(tth, inten)]
    return [rows, [0.] * len(rows)]

def write_cells_to_gpx(gpx, out_gpx, hist_name, chosen, tth, inten, lam, g2dir):
    """Write the chosen cells to the 'Unit Cells List' of a COPY of the project (the original is not changed).
    In GSAS-II: open the copy > Unit Cells List > click a row to overlay the calculated lines."""
    if g2dir and g2dir not in sys.path:
        sys.path.insert(0, g2dir)
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        try:
            from GSASII import GSASIIscriptable as G2sc
        except ImportError:
            import GSASIIscriptable as G2sc
        proj = G2sc.G2Project(gpx)
    hist = [h for h in proj.histograms() if h.name == hist_name]
    if not hist:
        raise RuntimeError('histogram not found in the project')
    data = hist[0].data
    data['Unit Cells List'] = build_unit_cells_data(data.get('Unit Cells List'), chosen, max(tth), lam)
    ipl = data.get('Index Peak List')
    if not ipl or not len(ipl[0]):                    # empty Index Peak List: the used peaks are copied into it
        data['Index Peak List'] = build_index_peaks(tth, inten, lam)
    with contextlib.redirect_stdout(io.StringIO()):
        proj.save(out_gpx)
    return out_gpx

# --------------------------------------------------------------------------
# 5. Main program
# --------------------------------------------------------------------------
_METHODS = [('conograph', 'Conograph'), ('dichotomie', 'Dichotomy'), ('treor', 'Trial-and-error'), ('gsas', 'GSAS-II native')]
_ALIASES = {'c': 'conograph', 'cono': 'conograph', 'conograph': 'conograph',
            'd': 'dichotomie', 'dicho': 'dichotomie', 'dichotomie': 'dichotomie', 'dichotomy': 'dichotomie', 'dicvol': 'dichotomie',
            't': 'treor', 'treor': 'treor', 'essai': 'treor', 'essai-erreur': 'treor', 'trial': 'treor', 'trial-and-error': 'treor', 'n-treor': 'treor',
            'g': 'gsas', 'gsas': 'gsas', 'gsas2': 'gsas', 'gsas-ii': 'gsas', 'svd': 'gsas'}

def parse_methods(txt):
    if txt.strip().lower() in ('all', 'tout', 'toutes'):
        return [m for m, _ in _METHODS]
    out = []
    for t in re.split(r'[,; +]+', txt.strip().lower()):
        if t in _ALIASES and _ALIASES[t] not in out:
            out.append(_ALIASES[t])
        elif t:
            raise ValueError("unknown method: '%s' (choices: c, d, t, g)" % t)
    return out

def ask_methods(default='c,d,t'):
    if not sys.stdin.isatty():
        return parse_methods(default)
    print("Available methods: c = Conograph, d = dichotomy (DICVOL-like), t = trial-and-error (TREOR-like),\n"
          "                   g = native GSAS-II (slow)")
    while True:
        try:
            txt = input("Methods to run, separated by commas [Enter = %s]: " % default).strip()
        except (EOFError, KeyboardInterrupt):
            txt = ''
        try:
            return parse_methods(txt or default)
        except ValueError as e:
            print(e)

def _dispatch(task):
    """Single entry point of the parallel processes."""
    if task[0] == 'gsas':
        ibrav, cells, dt, msg = _native_worker(task[1])
        name, system, cent, _ = _G2_BRAVAIS[ibrav]
        cands = [dict(engine='GSAS-II', label='', cell=c[3:9], bravais=name, system=system, cent=cent)
                 for c in cells]
        return 'gsas', name, cands, dt, msg
    engine, system, cands, dt, msg = _py_worker(task[1])
    return engine, system, cands, dt, msg

def main(argv=None):
    ap = argparse.ArgumentParser(description="Unit-cell search with several methods, from a GSAS-II project")
    ap.add_argument('gpx', nargs='?', help='GSAS-II project (.gpx)')
    ap.add_argument('--input-json', help="data supplied by the graphical interface (replaces the .gpx)")
    ap.add_argument('--json-out', help="also write the results to this JSON file (for the graphical interface)")
    ap.add_argument('--methods', help="methods to run: c (Conograph), d (dichotomy), t (trial-and-error), "
                                      "g (GSAS-II), or 'all'; e.g. --methods c,d,t. Without this option, the question is asked.")
    ap.add_argument('--hist', type=int, default=0, help="number of the PWDR histogram (default 0)")
    ap.add_argument('--maxpeaks', type=int, default=40, help='keep only the first N peaks (default 40)')
    ap.add_argument('--zero', type=float, default=None, help='zero shift in degrees (default: the project value)')
    ap.add_argument('--budget', type=float, default=90., help='maximum time (s) of each parallel search (default 90)')
    ap.add_argument('--nproc', type=int, default=0, help='number of parallel processes (default: all cores)')
    g = ap.add_argument_group('dichotomy and trial-and-error')
    g.add_argument('--nlines', type=int, default=20, help='number of lines used (default 20)')
    g.add_argument('--tol', type=float, default=0.03, help='2theta tolerance in degrees (default 0.03)')
    g.add_argument('--amax', type=float, default=25., help='largest cell parameter in A (default 25)')
    g.add_argument('--vmax', type=float, default=4000., help='largest volume in A3 (default 4000)')
    g.add_argument('--exhaustive', action='store_true',
                   help="do not stop the lower-symmetry systems when a higher-symmetry solution exists")
    g = ap.add_argument_group('Conograph')
    g.add_argument('--conograph', help="path of the Conograph executable (otherwise found automatically)")
    g.add_argument('--search', choices=['quick', 'regular'], default='quick',
                   help='quick = fast; regular = more thorough (difficult low symmetry)')
    g.add_argument('--npeaks', type=int, default=0, help='number of peaks passed to Conograph (default: automatic)')
    g.add_argument('--threads', default='MAX', help='number of cores for Conograph (MAX, DEFAULT or an integer)')
    g.add_argument('--timeout', type=int, default=900, help='maximum Conograph run time, in seconds')
    g.add_argument('--keep', help='folder where the Conograph work files are kept')
    g = ap.add_argument_group('GSAS-II')
    g.add_argument('--gsas2', help="GSAS-II installation folder (otherwise found automatically)")
    g.add_argument('--npeaks-native', type=int, default=30, help='number of peaks passed to the GSAS-II engine (default 30)')
    g.add_argument('--no-triclinic', action='store_true', help='GSAS-II engine: do not search triclinic')
    g = ap.add_argument_group('sorties')
    g.add_argument('--select', help="cells to send to GSAS-II without asking (e.g. 1,3 or a); '' = none")
    g.add_argument('--out-gpx', help='name of the project copy receiving the cells (default: <project>_index.gpx)')
    g.add_argument('--out', help='text result file (default: <project>_index.txt)')
    a = ap.parse_args(argv)

    if a.input_json:
        with open(a.input_json) as f:
            J = json.load(f)
        h = dict(name=J['name'], x=np.array(J['x'], float), y=np.array(J['y'], float), limits=None,
                 inst=dict((k, [v, v, False]) for k, v in J['inst'].items()),
                 peaks={'peaks': [[t, 0, i] for t, i in zip(J['tth'], J['inten'])]}, ipeaks=[[], []])
        phases = J.get('phases', [])
        a.gpx = a.gpx or J.get('project', 'project.gpx')
        a.select = a.select if a.select is not None else ''
        a.methods = a.methods if a.methods is not None else 'c,d,t'
    elif a.gpx:
        hists, phases = read_gpx(a.gpx)
        hists = [hh for hh in hists if 'Autobkg' not in hh['name']] or hists
        if not hists:
            sys.exit('No powder histogram (PWDR) in this project')
        h = hists[a.hist]
    else:
        ap.error('give a .gpx project')
    inst = h['inst']
    if not str(inst_val(inst, 'Type', 'PXC')).startswith('P') or 'C' not in str(inst_val(inst, 'Type', 'PXC'))[2:3]:
        sys.exit("This version only handles constant-wavelength data")
    lam = get_wavelength(inst)
    zero = float(inst_val(inst, 'Zero', 0.)) if a.zero is None else a.zero
    tth, inten, origin = get_peaks(h)
    if a.input_json:
        origin = J.get('origin', origin)
    o = np.argsort(tth); tth, inten = tth[o], inten[o]
    tth, inten = tth[:a.maxpeaks], inten[:a.maxpeaks]
    rep = []
    def say(s=''):
        print(s); rep.append(s)
    say('Project     : %s' % os.path.basename(a.gpx))
    say('Histogram   : %s' % h['name'])
    say("Peaks       : %d (%s), from %.3f to %.3f deg; lambda = %.5f A; zero = %.4f deg" % (
        len(tth), origin, tth[0], tth[-1], lam, zero))
    try:
        methods = parse_methods(a.methods) if a.methods is not None else ask_methods()
    except ValueError as e:
        sys.exit(str(e))
    if not methods:
        sys.exit('No method chosen')
    say('Methods     : %s' % ', '.join(dict(_METHODS)[m] for m in methods))

    ref = None
    if phases:
        p = phases[0]
        ref = (p['cell'][:6], p['sg'].strip()[0] if p['sg'].strip()[0] in _CENT else 'P')
    t_start = time.time()
    by_method = dict((m, dict(cands=[], dt=0., msgs=[], ran=False)) for m in methods)

    # --- parallel tasks: dichotomy / trial-and-error (one per crystal system), GSAS-II (one per lattice)
    opt = dict(nlines=a.nlines, tol=a.tol, amax=a.amax, vmax=a.vmax, nimp=0, budget=a.budget,
               early=not a.exhaustive)
    tasks = []
    for m in ('dichotomie', 'treor'):
        if m in methods:
            by_method[m]['ran'] = True
            for system in _PY_SYSTEMS:                    # high symmetries first (early stop)
                tasks.append((m, (m, system, list(tth), lam, zero, opt)))
    if 'gsas' in methods:
        g2dir = find_gsas2(a.gsas2)
        if g2dir:
            by_method['gsas']['ran'] = True
            n_nat = min(len(tth), a.npeaks_native)
            for ib in range(17 if not a.no_triclinic else 16, -1, -1):
                tasks.append(('gsas', (g2dir, ib, list(tth[:n_nat]), list(inten[:n_nat]), lam, zero,
                                       max(3., min(a.budget, 60.) * _G2_BRAVAIS[ib][3]))))
        else:
            by_method['gsas']['msgs'].append('installation not found (--gsas2 option or GSAS2DIR variable)')
    pool = res = None
    if tasks:
        shared = multiprocessing.Array('i', 2)
        pool = multiprocessing.Pool(a.nproc or max(1, min(len(tasks), multiprocessing.cpu_count())),
                                    initializer=_init_pool, initargs=(shared,))
        res = pool.map_async(_dispatch, tasks, chunksize=1)

    # --- Conograph, while the others run
    if 'conograph' in methods:
        exe = find_conograph(a.conograph)
        if exe:
            by_method['conograph']['ran'] = True
            try:
                xml, dt, wd = run_conograph(exe, h, tth, inten, lam, zero, a.search, a.npeaks or None,
                                            a.threads, a.timeout, a.keep)
                by_method['conograph']['cands'] = parse_conograph_xml(xml)
                by_method['conograph']['dt'] = dt
                if not a.keep:
                    shutil.rmtree(wd, ignore_errors=True)
            except Exception as e:
                lines = [l for l in str(e).strip().splitlines() if l.strip()]
                by_method['conograph']['msgs'].append('failed: %s' % (lines[-1] if lines else e))
                m = re.search(r'kept in (\S+?)\)', str(e))
                if m:
                    by_method['conograph']['msgs'].append('work files: %s' % m.group(1))
        else:
            by_method['conograph']['msgs'].append('executable not found (--conograph option or CONOGRAPH variable)')

    if res is not None:
        try:
            out = res.get(timeout=a.budget * 4 + 300)
            pool.close(); pool.join()
        except multiprocessing.TimeoutError:
            pool.terminate(); out = []
            say('Parallel searches interrupted (time limit exceeded).')
        for kind, what, cands, dt, msg in out:
            d = by_method[kind]
            if kind in ('dichotomie', 'treor'):
                cands = [assign_centering(c, tth, lam, zero) for c in cands]
            d['cands'] += cands
            d['dt'] = max(d['dt'], dt)                   # parallel tasks: duration = the longest
            if msg:
                d['msgs'].append('%s : %s' % (what, msg))

    # --- ranking per method, then overall ranking (equivalent cells merged)
    all_cands = []
    for m in methods:
        d = by_method[m]
        d['ranked'] = rank_candidates(d['cands'], tth, lam, zero) if d['cands'] else []
        all_cands += d['cands']
    if not all_cands:
        for m in methods:
            for msg in by_method[m]['msgs']:
                say('%-15s : %s' % (dict(_METHODS)[m], msg))
        say('\nNo candidate cell.')
        if a.json_out:
            with open(a.json_out, 'w') as f:
                json.dump(dict(report='\n'.join(rep), ranked=[], lam=lam, tth=[], inten=[], table=[]), f)
        return 1
    ranked = rank_candidates(all_cands, tth, lam, zero)

    say('Total time  : %.1f s' % (time.time() - t_start))
    if phases:
        say('Project phase (for comparison): %s %s  %s  V=%.2f' % (
            p['name'], p['sg'], ' '.join('%.4f' % v for v in p['cell'][:6]), p['cell'][6]))
    say('\nCOMPARISON OF THE METHODS (best cell of each)')
    say('%-15s %6s %5s  %-15s %8s %8s %8s %7s %7s %7s %9s %6s %7s  %s' % (
        'method', 'time', 'cand.', 'lattice', 'a', 'b', 'c', 'alpha', 'beta', 'gamma', 'V(A3)', 'M20', 'unidx',
        'overall rank'))
    for m in methods:
        d = by_method[m]; name = dict(_METHODS)[m]
        if not d['ranked']:
            why = ' ; '.join(d['msgs']) if d['msgs'] else ('no cell found' if d['ran'] else 'not run')
            say('%-15s %5.1fs %5d  %s' % (name, d['dt'], 0, why))
            continue
        bst = d['ranked'][0]; c = bst['cell_ref']
        pos = [i for i, r in enumerate(ranked) if abs(r['vprim'] - bst['vprim']) < 0.04 * r['vprim']
               and _same_sig(r['sig'], bst['sig'])]
        say('%-15s %5.1fs %5d  %-15s %8.4f %8.4f %8.4f %7.3f %7.3f %7.3f %9.2f %6.1f %3d/%-3d  %s' % (
            name, d['dt'], len(d['cands']), bst['bravais'], c[0], c[1], c[2], c[3], c[4], c[5], bst['vol'],
            bst['M20'], bst['nunidx_all'], bst['nobs'], ('n. %d' % (pos[0] + 1)) if pos else '-'))
        for msg in d['msgs']:
            say('%-15s        %s' % ('', msg))
    say("(M20, F20 and unindexed peaks are recomputed by this script in the same way for all methods.)")

    say('\nOVERALL RANKING (equivalent cells merged)')
    say(format_table(ranked, 12, ref))
    best = ranked[0]
    say('\nBest proposal: %s  a=%.4f b=%.4f c=%.4f alpha=%.3f beta=%.3f gamma=%.3f  V=%.2f A3  zero=%.4f deg' % (
        (best['bravais'],) + tuple(best['cell_ref']) + (best['vol'], best['zero'])))
    nran = sum(1 for m in methods if by_method[m]['ranked'])
    if len(best['engines']) > 1:
        say('It is found independently by %d of the %d methods: %s.' % (
            len(best['engines']), nran, ', '.join(sorted(best['engines']))))
    elif nran > 1:
        if best['system'] == 'triclinic':
            say("It is only found by %s: this is expected, dichotomy and trial-and-error do not search "
                "triclinic cells." % ', '.join(best['engines']))
        else:
            say("Warning: it is found by one method only (%s)." % ', '.join(best['engines']))
    others = [r for r in ranked[1:] if not r.get('equiv_of')]
    if others and others[0]['score'] > 0.6 * best['score']:
        say("Warning: another lattice (no. %d) has a close score; check both in GSAS-II."
            % (ranked.index(others[0]) + 1))
    eq = [r for r in ranked if r.get('equiv_of') == 1 and r['M20'] >= 0.9 * best['M20']
          and r['nunidx_all'] <= best['nunidx_all']]
    if eq:
        say("WARNING, probable pseudo-symmetry: the same lattice described in a lower symmetry (%s) indexes the peaks "
            "as well,\nwhereas it should score worse if it were really %s. The true cell may be "
            "the lower-symmetry one.\nPeak positions alone cannot decide: compare "
            "both with a Le Bail fit (or check against the expected cell)."
            % (', '.join('n. %d %s' % (ranked.index(r) + 1, r['bravais']) for r in eq), best['bravais']))
    if best['M20'] < 10:
        say("Warning: M20 < 10, the indexing is not reliable (inaccurate peaks, impurity or wrong zero?).")
    un = unindexed_peaks(best['cell_ref'], best['cent'], tth, lam, best['zero'])
    if un:
        say('Peaks not indexed by the best proposal (2theta, distance to the nearest line): '
            + ', '.join('%.3f (%.3f)' % u for u in un))
    out = a.out or os.path.splitext(a.gpx)[0] + '_index.txt'
    try:
        with open(out, 'w') as f:
            f.write('\n'.join(rep) + '\n')
        print('\nResult saved to: %s' % out)
    except OSError as e:
        print("\nCould not write %s (%s)" % (out, e))
    if a.json_out:
        keys = ('bravais', 'system', 'cent', 'M20', 'F20', 'nunidx20', 'nunidx_all', 'nobs', 'vol', 'zero')
        def _row(d):
            r = dict((k, (float(d[k]) if isinstance(d[k], (float, np.floating)) else
                          int(d[k]) if isinstance(d[k], (int, np.integer)) else d[k])) for k in keys)
            r['cell_ref'] = [float(v) for v in d['cell_ref'][:6]]
            r['engines'] = sorted(d['engines'])
            return r
        with open(a.json_out, 'w') as f:
            json.dump(dict(report='\n'.join(rep), ranked=[_row(d) for d in ranked[:20]], lam=lam,
                           tth=[float(t) for t in tth], inten=[float(i) for i in inten],
                           table=format_table(ranked, 20, ref).splitlines()), f)
    # --- user validation, then sending to GSAS-II
    if a.select is None:
        sel = ask_selection(min(len(ranked), 12))
    else:
        sel = parse_selection(a.select.strip().lower(), min(len(ranked), 12))
    if sel:
        g2dir = find_gsas2(a.gsas2)
        if not g2dir:
            print("GSAS-II not found (--gsas2 option): cannot write to the project.")
            return 0
        out_gpx = a.out_gpx or os.path.splitext(a.gpx)[0] + '_index.gpx'
        try:
            write_cells_to_gpx(a.gpx, out_gpx, h['name'], [ranked[i] for i in sel], tth, inten, lam, g2dir)
            print("\n%d cell(s) written to a copy of the project: %s" % (len(sel), out_gpx))
            print("In GSAS-II: open this copy and click the 'Unit Cells List' of the histogram; each row of the\n"
                  "table shows its calculated lines on the pattern. Then 'Cell Index/Refine' > 'Refine Cell' and\n"
                  "'Make new phase' to start the Le Bail fit. The original project has not been changed.")
        except Exception as e:
            print("Could not write to the project: %s" % e)
    return 0

if __name__ == '__main__':
    sys.exit(main())
