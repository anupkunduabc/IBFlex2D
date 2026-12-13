"""
make_case.py - generate an OpenFOAM (v12) case for the Schafer-Turek 2D-2 benchmark
(flow past a cylinder in a channel, Re = 100) on a body-fitted O-grid made with blockMesh.

usage:  python make_case.py <case_dir> <scale>      scale = 1.0 -> ~30k cells
then:   cd <case_dir> && ./Allrun
"""
import sys, os, math, textwrap

case = sys.argv[1]
s = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
xc, yc, R, Lx, Ly, depth = 0.2, 0.2, 0.05, 2.2, 0.41, 0.1
nu, Ubar = 1e-3, 1.0
r = lambda n: max(4, int(round(n * s)))
Nc, Nrad, Nl, Nb, Nt, Nr = r(48), r(32), r(24), r(24), r(26), r(200)
grad_rad, grad_r = 0.2, 4.0          # radial: cells shrink toward cylinder; wake: grow downstream

HDR = """FoamFile
{{
    format      ascii;
    class       {cls};
    {loc}object      {obj};
}}
"""


def write(path, cls, obj, body, loc=""):
    full = os.path.join(case, path)
    os.makedirs(os.path.dirname(full), exist_ok=True)
    with open(full, "w") as f:
        f.write(HDR.format(cls=cls, obj=obj, loc=loc) + textwrap.dedent(body))


# ---------------- vertices ----------------
xs, ys = [0.0, xc - 0.1, xc + 0.1, Lx], [0.0, yc - 0.1, yc + 0.1, Ly]
V = [(xs[i], ys[j]) for j in range(4) for i in range(4)]
p = lambda i, j: j * 4 + i
q = R / math.sqrt(2)
V += [(xc - q, yc - q), (xc + q, yc - q), (xc + q, yc + q), (xc - q, yc + q)]   # 16..19
c0, c1, c2, c3 = 16, 17, 18, 19
NV = len(V)
verts = "\n".join(f"    ({x:.8f} {y:.8f} 0)" for x, y in V) + "\n" + \
        "\n".join(f"    ({x:.8f} {y:.8f} {depth})" for x, y in V)


def hexb(a, b, c, d, n1, n2, g1=1.0, g2=1.0):
    return (f"    hex ({a} {b} {c} {d} {a + NV} {b + NV} {c + NV} {d + NV}) "
            f"({n1} {n2} 1) simpleGrading ({g1} {g2} 1)")


ncol, nrow = [Nl, Nc, Nr], [Nb, Nc, Nt]
gcol = [1.0, 1.0, grad_r]
blocks = []
for j in range(3):
    for i in range(3):
        if (i, j) == (1, 1):
            continue
        blocks.append(hexb(p(i, j), p(i + 1, j), p(i + 1, j + 1), p(i, j + 1), ncol[i], nrow[j], gcol[i], 1.0))
blocks += [hexb(p(1, 1), p(2, 1), c1, c0, Nc, Nrad, 1, grad_rad),     # bottom
           hexb(p(2, 1), p(2, 2), c2, c1, Nc, Nrad, 1, grad_rad),     # right
           hexb(p(2, 2), p(1, 2), c3, c2, Nc, Nrad, 1, grad_rad),     # top
           hexb(p(1, 2), p(1, 1), c0, c3, Nc, Nrad, 1, grad_rad)]     # left
arcs = []
for (a, b, m) in [(c0, c1, (xc, yc - R)), (c1, c2, (xc + R, yc)), (c2, c3, (xc, yc + R)), (c3, c0, (xc - R, yc))]:
    for z, off in [(0, 0), (depth, NV)]:
        arcs.append(f"    arc {a + off} {b + off} ({m[0]:.8f} {m[1]:.8f} {z})")


def face(a, b):
    return f"            ({a} {b} {b + NV} {a + NV})"


inlet = [face(p(0, j), p(0, j + 1)) for j in range(3)]
outlet = [face(p(3, j), p(3, j + 1)) for j in range(3)]
walls = [face(p(i, 0), p(i + 1, 0)) for i in range(3)] + [face(p(i, 3), p(i + 1, 3)) for i in range(3)]
cyl = [face(c0, c1), face(c1, c2), face(c2, c3), face(c3, c0)]

write("system/blockMeshDict", "dictionary", "blockMeshDict", f"""
convertToMeters 1;
vertices
(
{verts}
);
blocks
(
{chr(10).join(blocks)}
);
edges
(
{chr(10).join(arcs)}
);
boundary
(
    inlet    {{ type patch; faces ( {chr(10).join(inlet)} ); }}
    outlet   {{ type patch; faces ( {chr(10).join(outlet)} ); }}
    walls    {{ type wall;  faces ( {chr(10).join(walls)} ); }}
    cylinder {{ type wall;  faces ( {chr(10).join(cyl)} ); }}
);
defaultPatch {{ name frontAndBack; type empty; }}
""")

write("constant/physicalProperties", "dictionary", "physicalProperties", f"""
viscosityModel  constant;
nu              [0 2 -1 0 0 0 0] {nu};
""", loc='location    "constant";\n    ')
write("constant/momentumTransport", "dictionary", "momentumTransport", """
simulationType  laminar;
""", loc='location    "constant";\n    ')

write("0/U", "volVectorField", "U", """
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 0);
boundaryField
{
    inlet        { type fixedValue; value uniform (1 0 0); }   // replaced by parabolic profile in Allrun
    outlet       { type zeroGradient; }
    walls        { type noSlip; }
    cylinder     { type noSlip; }
    frontAndBack { type empty; }
}
""", loc='location    "0";\n    ')
write("0/p", "volScalarField", "p", """
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet        { type zeroGradient; }
    outlet       { type fixedValue; value uniform 0; }
    walls        { type zeroGradient; }
    cylinder     { type zeroGradient; }
    frontAndBack { type empty; }
}
""", loc='location    "0";\n    ')

write("system/controlDict", "dictionary", "controlDict", f"""
solver          incompressibleFluid;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         8;
deltaT          1e-4;
writeControl    adjustableRunTime;
writeInterval   1;
purgeWrite      2;
writeFormat     ascii;
timeFormat      general;
timePrecision   8;
runTimeModifiable false;
adjustTimeStep  yes;
maxCo           0.5;
maxDeltaT       2e-3;

functions
{{
    forceCoeffs
    {{
        type            forceCoeffs;
        libs            ("libforces.so");
        writeControl    timeStep;
        writeInterval   1;
        patches         (cylinder);
        rho             rhoInf;
        rhoInf          1;
        magUInf         {Ubar};
        lRef            {2 * R};
        Aref            {2 * R * depth};
        CofR            ({xc} {yc} 0);
        dragDir         (1 0 0);
        liftDir         (0 1 0);
        pitchAxis       (0 0 1);
    }}
    probes
    {{
        type            probes;
        libs            ("libsampling.so");
        writeControl    timeStep;
        writeInterval   1;
        fields          (p);
        probeLocations  ((0.15 0.2 {depth / 2}) (0.25 0.2 {depth / 2}));
    }}
}}
""")
write("system/fvSchemes", "dictionary", "fvSchemes", """
ddtSchemes      { default backward; }
gradSchemes     { default Gauss linear; }
divSchemes
{
    default         none;
    div(phi,U)      Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes   { default corrected; }
""")
write("system/fvSolution", "dictionary", "fvSolution", """
solvers
{
    p      { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }
    pFinal { $p; relTol 0; }
    "(U|UFinal)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
}
PIMPLE
{
    nOuterCorrectors 1;
    nCorrectors      2;
    nNonOrthogonalCorrectors 1;
}
""")

# parabolic inlet written after meshing (needs face centres)
SET_INLET = r"""import re
txt = open("0/C").read()
blk = txt[txt.index("inlet"):]
m = re.search(r"value\s+nonuniform\s+List<vector>\s*(\d+)\s*\((.*?)\)\s*;", blk, re.S)
n = int(m.group(1))
ys = [float(t.split()[1]) for t in re.findall(r"\(([^()]+)\)", m.group(2))]
assert len(ys) == n
H, Um = HH, 1.5 * UB
vals = "\n".join("(%.10g 0 0)" % (4 * Um * y * (H - y) / H ** 2) for y in ys)
U = open("0/U").read()
old = "inlet        { type fixedValue; value uniform (1 0 0); }"
assert old in U
U = U.replace(old, "inlet { type fixedValue; value nonuniform List<vector> %d\n(\n%s\n); }" % (n, vals))
open("0/U", "w").write(U)
print("inlet faces:", n, " mean U:", sum(4 * Um * y * (H - y) / H ** 2 for y in ys) / n)
"""
with open(os.path.join(case, "set_inlet.py"), "w") as f:
    f.write(SET_INLET.replace("HH", str(Ly)).replace("UB", str(Ubar)))
with open(os.path.join(case, "Allrun"), "w") as f:
    f.write("""#!/bin/bash
set -e
cd "$(dirname "$0")"
blockMesh > log.blockMesh
checkMesh > log.checkMesh
foamPostProcess -func writeCellCentres -time 0 > log.cellCentres
python3 set_inlet.py
rm -f 0/C 0/Cc* 0/V
foamRun > log.foamRun 2>&1
""")
os.chmod(os.path.join(case, "Allrun"), 0o755)
print(f"case {case}: scale {s}, approx cells "
      f"{Nl * (Nb + Nc + Nt) + Nc * (Nb + Nt) + Nr * (Nb + Nc + Nt) + 4 * Nc * Nrad}")
