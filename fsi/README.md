# Fluid–structure transfer (one-way)

| Script | Purpose |
|---|---|
| `map_pressure.py` | OpenFOAM wall pressure (VTK from the `wingSurfaces` function object) → `SFE` loads on the APDL shell mesh of the same flap angle. Same-side inverse-distance mapping (upper and lower surfaces are never mixed at the thin trailing edges); prints the CFD force and the applied force (difference < 2 %). |
| `wing_deformation.py` | how the FEM deformation changes the wing, section by section along the span: heave and rotation of mainplane and flap, flap rotation relative to the mainplane, change of the slot gap and of the profile shape (`.csv`, `.txt`, `.png`). |
| `deform_stl.py` | deformed STL from `wing_disp.csv` (figures and checks; `--scale 20` to make the deformation visible, never for a CFD run). |

The mesh morphing (structure → CFD) is part of the CFD workflow: `cfd/rearWing/Allrun.morph`
(with `cfd/rearWing/tools/pointDisplacement.py`, plain Python, so it runs on the cluster). It imposes the
displacements of Ansys on the wing walls of the CFD mesh, moves the volume mesh (`moveDynamicMesh`,
Laplacian with a quadratic inverse-distance diffusivity), moves the points within 30 mm of the wing with the
wing (near-wall correction: the Laplace solution alone inverts cells at the thin trailing edges), checks the
mesh and saves it. If the case has no mesh yet, it is generated first with `Allrun.pre`. See
`cfd/rearWing/README.md`, section *Deformed wing (one-way FSI)*.

```
# 1. CFD -> structure (pressure of the rigid run on the shell elements)
python3 fsi/map_pressure.py structure/flap_0deg/ansys/rw_shell_medium_apdl.inp \
        <rigid case>/postProcessing/wingSurfaces/<time>/walls.vtk \
        --apdl structure/flap_0deg/ansys/loads_pressure_apdl.inp
        # URANS case (rearWingURANS): add --field pMean

# 2. Ansys: run_wing_apdl.inp reads loads_pressure_apdl.inp and writes wing_disp.csv

# 3. deformation of the wing sections (report)
python3 fsi/wing_deformation.py structure/flap_0deg/ansys/rw_shell_medium_apdl.inp \
        structure/flap_0deg/ansys/U86/wing_disp.csv -o results/U86/flap0/deformation

# 4. structure -> CFD: deformed mesh and deformed CFD, in a copy of cfd/rearWing
#    (same -mesh and -cores as the rigid run, so that the mesh before the deformation is the same)
./Allrun.morph -angle 0 -mesh M -cores 16 \
    -disp ../../structure/flap_0deg/ansys/U86/wing_disp.csv \
    -fem  ../../structure/flap_0deg/ansys/rw_shell_medium_apdl.inp
./Allrun -speed 86
#    on the cluster, the same with the job:
#    qsub -N D86_f0_M -pe smp 16 -v ANGLE=0,SPEED=86,MESH=M,DISP=structure/flap_0deg/ansys/U86/wing_disp.csv \
#         cfd/rearWing/OpenFOAMJob_simple.sh

# figure of the deformed wing
python3 fsi/deform_stl.py geometry/FW43B_rearWing_flap_0deg.stl deformed_x20.stl \
        --table structure/flap_0deg/ansys/U86/wing_disp.csv --scale 20
```

Always use the shell mesh, loads and displacements of the same flap angle and speed: `wing_disp.csv`
and `rw_shell_*_apdl.inp` must be of the same Ansys model (`pointDisplacement.py` checks the node coordinates
and stops if they differ).
