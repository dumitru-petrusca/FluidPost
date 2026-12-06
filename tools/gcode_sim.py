#!/usr/bin/env python3
"""
gcode_sim.py - material-removal preview for GRBL-style G-code.

Simulates a flat end mill cutting a rectangular block of stock and writes a
self-contained HTML file with an interactive 3D view (three.js from a CDN),
plus optionally a binary STL.

Two engines:
  exact     (default when manifold3d is installed) - every move is swept as a
            solid (convex hull of the tool cylinder at both ends) and boolean-
            subtracted from the stock. Smooth, accurate walls; watertight mesh.
  heightmap (fallback, pure Python) - Z-buffer on a grid of --res mm cells.
            Walls show stair-steps at the grid resolution.

Supports: G0/G1/G2/G3 (G17 XY-plane arcs with I/J or R, helical Z ok),
G90/G91, G20/G21, comments in (...) and ;. Assumes a vertical flat end mill.

Setup for exact mode (once):
  python3 -m venv tools/.venv && tools/.venv/bin/pip install manifold3d numpy
Usage:
  tools/.venv/bin/python tools/gcode_sim.py Portafilter.txt --stl
  python3 tools/gcode_sim.py Portafilter.txt --engine heightmap
Options: --tool 6.35 --thickness 25.4 --stock XMIN YMIN XMAX YMAX
Stock XY defaults to the cut extents + margin; Z0 = top of stock.
"""
import argparse
import base64
import json
import math
import re
import struct
import sys
from array import array
from pathlib import Path

WORD = re.compile(r"([A-Z])\s*([-+]?(?:\d+\.?\d*|\.\d+))")


# --------------------------------------------------------------------------- parsing
def parse(path, arc_tol=0.005):
    """Return list of (x0,y0,z0,x1,y1,z1,rapid) straight segments (arcs chorded to arc_tol)."""
    x = y = z = 0.0
    mode, absolute, scale = 0, True, 1.0
    segs = []
    for raw in Path(path).read_text(errors="ignore").splitlines():
        line = re.sub(r"\(.*?\)", "", raw.upper()).split(";")[0]
        words = WORD.findall(line)
        if not words:
            continue
        w = {}
        motion = None
        for k, v in words:
            v = float(v)
            if k == "G":
                g = int(round(v)) if abs(v - round(v)) < 1e-6 else v
                if g in (0, 1, 2, 3):
                    motion = g
                elif g == 90:
                    absolute = True
                elif g == 91:
                    absolute = False
                elif g == 20:
                    scale = 25.4
                elif g == 21:
                    scale = 1.0
                elif g in (18, 19):
                    sys.exit("G18/G19 arcs not supported")
            else:
                w[k] = v * scale if k in "XYZIJR" else v
        if motion is not None:
            mode = motion
        if not any(k in w for k in "XYZ"):
            continue
        if absolute:
            nx, ny, nz = w.get("X", x), w.get("Y", y), w.get("Z", z)
        else:
            nx, ny, nz = x + w.get("X", 0), y + w.get("Y", 0), z + w.get("Z", 0)

        if mode in (0, 1):
            segs.append((x, y, z, nx, ny, nz, mode == 0))
        else:
            if "R" in w and "I" not in w and "J" not in w:
                r = w["R"]
                dx, dy = nx - x, ny - y
                d = math.hypot(dx, dy)
                h = math.sqrt(max(r * r - d * d / 4, 0))
                sgn = (1 if mode == 3 else -1) * (1 if r > 0 else -1)
                cx = x + dx / 2 - sgn * h * dy / d
                cy = y + dy / 2 + sgn * h * dx / d
            else:
                cx, cy = x + w.get("I", 0), y + w.get("J", 0)
            r = math.hypot(x - cx, y - cy)
            a0 = math.atan2(y - cy, x - cx)
            a1 = math.atan2(ny - cy, nx - cx)
            if mode == 2:  # CW
                if a1 >= a0 - 1e-9:
                    a1 -= 2 * math.pi
            else:  # CCW
                if a1 <= a0 + 1e-9:
                    a1 += 2 * math.pi
            sweep = a1 - a0
            step = 2 * math.acos(max(-1, 1 - arc_tol / r)) if r > arc_tol else 0.5
            n = max(2, int(math.ceil(abs(sweep) / max(step, 1e-4))))
            px, py, pz = x, y, z
            for i in range(1, n + 1):
                t = i / n
                a = a0 + sweep * t
                qx, qy = cx + r * math.cos(a), cy + r * math.sin(a)
                qz = z + (nz - z) * t
                if i == n:
                    qx, qy = nx, ny
                segs.append((px, py, pz, qx, qy, qz, False))
                px, py, pz = qx, qy, qz
        x, y, z = nx, ny, nz
    return segs


# --------------------------------------------------------------------------- exact engine
def exact_mesh(segs, tool_d, thickness, stock, nseg=128):
    import numpy as np
    from manifold3d import Manifold, OpType

    r = tool_d / 2 / math.cos(math.pi / nseg)  # circumscribed polygon: never under-cuts
    ang = np.linspace(0, 2 * math.pi, nseg, endpoint=False)
    circ = np.c_[r * np.cos(ang), r * np.sin(ang)]
    top = 1.0  # tool shank extends above the stock
    solids = []
    for ax, ay, az, bx, by, bz, _ in segs:
        if az >= 0 and bz >= 0:
            continue
        if math.hypot(bx - ax, by - ay) < 1e-6 and abs(bz - az) < 1e-6:
            continue
        pts = []
        for (px, py, pz) in ((ax, ay, az), (bx, by, bz)):
            for zz in (pz, top):
                pts.append(np.c_[circ[:, 0] + px, circ[:, 1] + py, np.full(nseg, zz)])
        h = Manifold.hull_points(np.vstack(pts))
        if not h.is_empty():
            solids.append(h)
    x0, y0, x1, y1 = stock
    block = Manifold.cube((x1 - x0, y1 - y0, thickness)).translate((x0, y0, -thickness))
    cut = Manifold.batch_boolean(solids, OpType.Add)
    part = block - cut
    mesh = part.to_mesh()
    verts = np.asarray(mesh.vert_properties, dtype=np.float32)[:, :3]
    tris = np.asarray(mesh.tri_verts, dtype=np.uint32)
    return verts.ravel().tolist(), tris.ravel().tolist(), part.volume(), len(solids)


# --------------------------------------------------------------------------- heightmap engine
def heightmap_mesh(segs, tool_d, thickness, stock, res):
    x0, y0, x1, y1 = stock
    nx = int(round((x1 - x0) / res)) + 1
    ny = int(round((y1 - y0) / res)) + 1
    hm = [array("f", [0.0] * nx) for _ in range(ny)]
    rad = tool_d / 2
    rc = int(math.ceil(rad / res))
    spans = [(dj, int(math.floor(math.sqrt(rad * rad - (dj * res) ** 2) / res)))
             for dj in range(-rc, rc + 1) if abs(dj * res) <= rad]
    for (ax, ay, az, bx, by, bz, _) in segs:
        if az >= 0 and bz >= 0:
            continue
        L = math.hypot(bx - ax, by - ay)
        n = max(1, int(math.ceil(L / (res * 0.5))))
        for i in range(n + 1):
            t = i / n
            pz = max(az + (bz - az) * t, -thickness)
            if pz >= 0:
                continue
            ci = int(round((ax + (bx - ax) * t - x0) / res))
            cj = int(round((ay + (by - ay) * t - y0) / res))
            for dj, hw in spans:
                j = cj + dj
                if 0 <= j < ny:
                    row = hm[j]
                    for k in range(max(ci - hw, 0), min(ci + hw, nx - 1) + 1):
                        if row[k] > pz:
                            row[k] = pz
    # mesh: grid top + walls + bottom
    verts = array("f")
    for j in range(ny):
        for i in range(nx):
            verts.extend((x0 + i * res, y0 + j * res, hm[j][i]))
    tris = array("I")
    for j in range(ny - 1):
        for i in range(nx - 1):
            a = j * nx + i
            tris.extend((a, a + 1, a + nx + 1, a, a + nx + 1, a + nx))
    zb = -thickness

    def wall(idx):  # idx: top-grid vertex indices in outward-CCW order
        nonlocal verts
        base = len(verts) // 3
        for v in idx:
            verts.extend((verts[3 * v], verts[3 * v + 1], zb))
        for n_ in range(len(idx) - 1):
            p, q, pb, qb = idx[n_], idx[n_ + 1], base + n_, base + n_ + 1
            tris.extend((p, pb, qb, p, qb, q))

    wall([i for i in range(nx)])
    wall([(ny - 1) * nx + i for i in range(nx)][::-1])
    wall([j * nx for j in range(ny)][::-1])
    wall([j * nx + nx - 1 for j in range(ny)])
    b = len(verts) // 3
    verts.extend((x0, y0, zb, x1, y0, zb, x1, y1, zb, x0, y1, zb))
    tris.extend((b, b + 2, b + 1, b, b + 3, b + 2))
    return list(verts), list(tris), None, None


# --------------------------------------------------------------------------- colouring
TOP_C = (0.87, 0.74, 0.56)    # untouched stock top - maple
SIDE_C = (0.74, 0.61, 0.45)   # stock sides / bottom
WALL_C = (0.36, 0.39, 0.44)   # machined walls - slate
FLOOR_SHALLOW = (0.60, 0.84, 0.97)
FLOOR_DEEP = (0.08, 0.24, 0.62)


def classify(verts, tris, stock, thickness):
    """Per-triangle category: 'top', 'side', 'wall' or a floor depth (float, mm)."""
    x0, y0, x1, y1 = stock
    e = 1e-3
    V = verts
    cats = []
    for t in range(len(tris) // 3):
        ia, ib, ic = tris[3 * t], tris[3 * t + 1], tris[3 * t + 2]
        ax, ay, az = V[3 * ia:3 * ia + 3]; bx, by, bz = V[3 * ib:3 * ib + 3]; cx, cy, cz = V[3 * ic:3 * ic + 3]
        ux, uy, uz = bx - ax, by - ay, bz - az
        vx, vy, vz = cx - ax, cy - ay, cz - az
        nx_, ny_, nz_ = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
        ln = math.sqrt(nx_ * nx_ + ny_ * ny_ + nz_ * nz_) or 1.0
        if abs(nz_ / ln) > 0.99:
            zc = (az + bz + cz) / 3
            if zc > -e:
                cats.append("top")
            elif zc < -thickness + e:
                cats.append("side")
            else:
                cats.append(round(-zc, 2))
        elif (max(abs(ax - x0), abs(bx - x0), abs(cx - x0)) < e or max(abs(ax - x1), abs(bx - x1), abs(cx - x1)) < e or
              max(abs(ay - y0), abs(by - y0), abs(cy - y0)) < e or max(abs(ay - y1), abs(by - y1), abs(cy - y1)) < e):
            cats.append("side")
        else:
            cats.append("wall")
    depths = sorted({c for c in cats if isinstance(c, float)})
    dmax = depths[-1] if depths else 1.0
    palette = {"top": TOP_C, "side": SIDE_C, "wall": WALL_C}
    for d in depths:
        t = 0.15 + 0.85 * d / dmax
        palette[d] = tuple(s + (p - s) * t for s, p in zip(FLOOR_SHALLOW, FLOOR_DEEP))
    return cats, palette


# --------------------------------------------------------------------------- output
def write_usdz(path, verts, tris, cats, palette):
    """Coloured USDZ for macOS Quick Look (uses /usr/bin/usdcat + usdzip)."""
    import os
    import shutil
    import subprocess
    import tempfile

    if not (shutil.which("usdcat") and shutil.which("usdzip")):
        print("usdcat/usdzip not found - skipping USDZ")
        return False
    n = len(tris) // 3
    V = verts
    pts = ",".join(f"({V[i]:.4f},{V[i+1]:.4f},{V[i+2]:.4f})" for i in range(0, len(V), 3))
    idx = ",".join(str(i) for i in tris)
    nrm = []
    for t in range(n):
        ia, ib, ic = tris[3 * t], tris[3 * t + 1], tris[3 * t + 2]
        a = V[3 * ia:3 * ia + 3]; b = V[3 * ib:3 * ib + 3]; c = V[3 * ic:3 * ic + 3]
        ux, uy, uz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
        vx, vy, vz = c[0] - a[0], c[1] - a[1], c[2] - a[2]
        nx_, ny_, nz_ = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
        ln = math.sqrt(nx_ * nx_ + ny_ * ny_ + nz_ * nz_) or 1.0
        s = f"({nx_/ln:.4f},{ny_/ln:.4f},{nz_/ln:.4f})"
        nrm += [s, s, s]
    keys = list(palette)
    name = {k: (k if isinstance(k, str) else f"floor_{str(k).replace('.', '_')}mm") for k in keys}
    groups = {k: [] for k in keys}
    for t, c in enumerate(cats):
        groups[c].append(t)
    subsets, mats = [], []
    for k in keys:
        if not groups[k]:
            continue
        nm = name[k]
        subsets.append(f'''        def GeomSubset "{nm}" (prepend apiSchemas = ["MaterialBindingAPI"]) {{
            uniform token elementType = "face"
            uniform token familyName = "materialBind"
            int[] indices = [{",".join(map(str, groups[k]))}]
            rel material:binding = </Part/Materials/{nm}>
        }}''')
        r, g, b = palette[k]
        mats.append(f'''        def Material "{nm}" {{
            token outputs:surface.connect = </Part/Materials/{nm}/PBR.outputs:surface>
            def Shader "PBR" {{
                uniform token info:id = "UsdPreviewSurface"
                color3f inputs:diffuseColor = ({r:.3f},{g:.3f},{b:.3f})
                float inputs:roughness = 0.6
                float inputs:metallic = 0
                token outputs:surface
            }}
        }}''')
    usda = f'''#usda 1.0
(
    defaultPrim = "Part"
    metersPerUnit = 0.001
    upAxis = "Z"
)
def Xform "Part" {{
    def Mesh "Mesh" (prepend apiSchemas = ["MaterialBindingAPI"]) {{
        uniform bool doubleSided = 0
        uniform token subdivisionScheme = "none"
        int[] faceVertexCounts = [{",".join(["3"] * n)}]
        int[] faceVertexIndices = [{idx}]
        point3f[] points = [{pts}]
        normal3f[] normals = [{",".join(nrm)}] (interpolation = "faceVarying")
        uniform token subsetFamily:materialBind:familyType = "partition"
{chr(10).join(subsets)}
    }}
    def Scope "Materials" {{
{chr(10).join(mats)}
    }}
}}
'''
    with tempfile.TemporaryDirectory() as td:
        a = os.path.join(td, "part.usda")
        c = os.path.join(td, "part.usdc")
        Path(a).write_text(usda)
        subprocess.run(["usdcat", a, "-o", c], check=True)
        out = Path(path).resolve()
        out.unlink(missing_ok=True)
        subprocess.run(["usdzip", str(out), "part.usdc"], check=True, cwd=td,
                       stdout=subprocess.DEVNULL)
    return True


def write_stl(path, verts, tris):
    n = len(tris) // 3
    with open(path, "wb") as f:
        f.write(b"gcode_sim".ljust(80, b" "))
        f.write(struct.pack("<I", n))
        V = verts
        for t in range(n):
            ia, ib, ic = tris[3 * t], tris[3 * t + 1], tris[3 * t + 2]
            a = V[3 * ia:3 * ia + 3]; b = V[3 * ib:3 * ib + 3]; c = V[3 * ic:3 * ic + 3]
            ux, uy, uz = b[0] - a[0], b[1] - a[1], b[2] - a[2]
            vx, vy, vz = c[0] - a[0], c[1] - a[1], c[2] - a[2]
            nx_, ny_, nz_ = uy * vz - uz * vy, uz * vx - ux * vz, ux * vy - uy * vx
            ln = math.sqrt(nx_ * nx_ + ny_ * ny_ + nz_ * nz_) or 1.0
            f.write(struct.pack("<12fH", nx_ / ln, ny_ / ln, nz_ / ln, *a, *b, *c, 0))
    return n


HTML = """<!doctype html><html><head><meta charset="utf-8"><title>%(title)s - stock preview</title>
<style>body{margin:0;background:#1e1f24;color:#ddd;font:13px system-ui;overflow:hidden}
#info{position:absolute;left:10px;top:8px;background:#0008;padding:6px 10px;border-radius:6px}
label{margin-right:10px;cursor:pointer}</style>
<script type="importmap">{"imports":{"three":"https://unpkg.com/three@0.160.0/build/three.module.js","three/addons/":"https://unpkg.com/three@0.160.0/examples/jsm/"}}</script>
</head><body><div id="info"><b>%(title)s</b> &mdash; %(meta)s<br>
<label><input type="checkbox" id="paths"> show toolpath</label>
<label><input type="checkbox" id="rapids"> show rapids</label>
<label><input type="checkbox" id="wire"> wireframe</label>
<span style="opacity:.6">drag = orbit, right-drag = pan, wheel = zoom</span><div id="legend" style="margin-top:4px"></div></div>
<script type="module">
import * as THREE from 'three';
import {OrbitControls} from 'three/addons/controls/OrbitControls.js';
const D=%(data)s;
const b64=(s)=>Uint8Array.from(atob(s),c=>c.charCodeAt(0)).buffer;
const V=new Float32Array(b64(D.v)), I=new Uint32Array(b64(D.i));
const {x0,y0,x1,y1,thick}=D;
const scene=new THREE.Scene(); scene.background=new THREE.Color(0x1e1f24);
const cam=new THREE.PerspectiveCamera(40,innerWidth/innerHeight,0.1,5000);
const ren=new THREE.WebGLRenderer({antialias:true}); ren.setSize(innerWidth,innerHeight);
ren.setPixelRatio(devicePixelRatio); document.body.appendChild(ren.domElement);
const W=x1-x0, L=y1-y0, cx=x0+W/2, cy=y0+L/2, span=Math.max(W,L);
cam.up.set(0,0,1); cam.position.set(cx+span*0.9,cy-span*1.1,span*0.9);
const ctl=new OrbitControls(cam,ren.domElement); ctl.target.set(cx,cy,-thick/2); ctl.update();
scene.add(new THREE.HemisphereLight(0xffffff,0x444455,1.0));
const dl=new THREE.DirectionalLight(0xffffff,1.6); dl.position.set(cx+span,cy-span*0.5,span*1.5); scene.add(dl);
const dl2=new THREE.DirectionalLight(0xffffff,0.5); dl2.position.set(cx-span,cy+span,span*0.5); scene.add(dl2);
let g=new THREE.BufferGeometry(); g.setAttribute('position',new THREE.BufferAttribute(V,3)); g.setIndex(new THREE.BufferAttribute(I,1));
g=g.toNonIndexed(); g.computeVertexNormals();
const P=g.attributes.position, col=new Float32Array(P.count*3), TC=new Uint8Array(b64(D.c));
for(let k=0;k<P.count;k++){const t=Math.floor(k/3); col.set([TC[3*t]/255,TC[3*t+1]/255,TC[3*t+2]/255],k*3);}
g.setAttribute('color',new THREE.BufferAttribute(col,3));
const lg=document.getElementById('legend'); for(const [n,c] of D.legend){const s=document.createElement('span');
 s.innerHTML=`<i style="display:inline-block;width:10px;height:10px;margin:0 4px 0 10px;background:rgb(${c.map(v=>v*255|0)})"></i>${n}`; lg.appendChild(s);}
const mat=new THREE.MeshStandardMaterial({vertexColors:true,roughness:0.6,flatShading:true});
scene.add(new THREE.Mesh(g,mat));
function lines(arr,color){const gg=new THREE.BufferGeometry(); gg.setAttribute('position',new THREE.Float32BufferAttribute(arr,3));
 const l=new THREE.LineSegments(gg,new THREE.LineBasicMaterial({color})); l.visible=false; scene.add(l); return l;}
const cut=lines(D.cut,0x33aaff), rap=lines(D.rap,0xff5533);
document.getElementById('paths').onchange=e=>cut.visible=e.target.checked;
document.getElementById('rapids').onchange=e=>rap.visible=e.target.checked;
document.getElementById('wire').onchange=e=>mat.wireframe=e.target.checked;
addEventListener('resize',()=>{cam.aspect=innerWidth/innerHeight;cam.updateProjectionMatrix();ren.setSize(innerWidth,innerHeight);});
(function loop(){requestAnimationFrame(loop);ren.render(scene,cam);})();
</script></body></html>"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gcode")
    ap.add_argument("--engine", choices=["auto", "exact", "heightmap"], default="auto")
    ap.add_argument("--tool", type=float, default=6.35, help="end mill diameter, mm (default 6.35)")
    ap.add_argument("--thickness", type=float, default=25.4, help="stock thickness, mm (default 25.4)")
    ap.add_argument("--stock", type=float, nargs=4, metavar=("XMIN", "YMIN", "XMAX", "YMAX"),
                    help="stock XY extents (default: cut extents + margin)")
    ap.add_argument("--margin", type=float, default=8.0, help="margin around cuts if --stock not given")
    ap.add_argument("--res", type=float, default=0.25, help="heightmap grid, mm (default 0.25)")
    ap.add_argument("--segments", type=int, default=128, help="exact: tool circle segments (default 128)")
    ap.add_argument("--arc-tol", type=float, default=0.005, help="arc chord tolerance, mm (default 0.005)")
    ap.add_argument("--stl", action="store_true", help="also write a binary STL of the result (no colour)")
    ap.add_argument("--usdz", action="store_true", help="also write a coloured USDZ (macOS Quick Look)")
    ap.add_argument("-o", "--out", help="output basename (default: <gcode>_sim)")
    a = ap.parse_args()

    engine = a.engine
    if engine in ("auto", "exact"):
        try:
            import manifold3d  # noqa: F401
            engine = "exact"
        except ImportError:
            if engine == "exact":
                sys.exit("manifold3d not installed - see setup in --help")
            print("manifold3d not found, using coarse heightmap engine "
                  "(run with tools/.venv/bin/python for exact mode)")
            engine = "heightmap"

    segs = parse(a.gcode, a.arc_tol)
    cuts = [s for s in segs if min(s[2], s[5]) < 0]
    if not cuts:
        sys.exit("no moves below Z0 - nothing to cut")
    if a.stock:
        stock = a.stock
    else:
        r = a.tool / 2 + a.margin
        xs = [v for s in cuts for v in (s[0], s[3])]
        ys = [v for s in cuts for v in (s[1], s[4])]
        stock = [min(xs) - r, min(ys) - r, max(xs) + r, max(ys) + r]

    if engine == "exact":
        verts, tris, vol, nsw = exact_mesh(segs, a.tool, a.thickness, stock, a.segments)
        detail = f"exact, {nsw} swept moves, volume {vol:,.0f} mm³"
    else:
        verts, tris, _, _ = heightmap_mesh(segs, a.tool, a.thickness, stock, a.res)
        detail = f"heightmap {a.res:g} mm"
    zmin = min(min(s[2], s[5]) for s in cuts)

    cats, palette = classify(verts, tris, stock, a.thickness)
    tri_rgb = bytes(int(255 * v) for c in cats for v in palette[c])
    legend = [["uncut top", TOP_C], ["walls", WALL_C]] + \
             [[f"floor {k:g} mm", palette[k]] for k in palette if isinstance(k, float)]

    cut_l, rap_l = [], []
    for s in segs:
        (rap_l if s[6] else cut_l).extend(round(v, 3) for v in s[:6])

    base = Path(a.out) if a.out else Path(a.gcode).with_name(Path(a.gcode).stem + "_sim")
    meta = (f"stock {stock[2]-stock[0]:.1f} x {stock[3]-stock[1]:.1f} x {a.thickness:g} mm, "
            f"tool Ø{a.tool:g} mm, max depth {max(-zmin, 0):.2f} mm, {detail}")
    data = {"x0": stock[0], "y0": stock[1], "x1": stock[2], "y1": stock[3], "thick": a.thickness,
            "v": base64.b64encode(array("f", verts).tobytes()).decode(),
            "i": base64.b64encode(array("I", tris).tobytes()).decode(),
            "c": base64.b64encode(tri_rgb).decode(), "legend": legend,
            "cut": cut_l, "rap": rap_l}
    html = HTML % {"title": Path(a.gcode).stem, "meta": meta,
                   "data": json.dumps(data, separators=(",", ":"))}
    base.with_suffix(".html").write_text(html)
    print(f"{len(segs)} segments, {len(tris)//3} triangles; {meta}")
    print(f"wrote {base.with_suffix('.html')}")
    if a.stl:
        n = write_stl(base.with_suffix(".stl"), verts, tris)
        print(f"wrote {base.with_suffix('.stl')} ({n} triangles)")
    if a.usdz and write_usdz(base.with_suffix(".usdz"), verts, tris, cats, palette):
        print(f"wrote {base.with_suffix('.usdz')}")


if __name__ == "__main__":
    main()
