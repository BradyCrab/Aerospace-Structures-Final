# Pre-processing — Role and Hand-off to the Solver

**Owner:** Brady  
**Hands off to:** Zach (core solver)  
**Also owns:** boundary conditions; beam-theory hand calculations once pre-processing is done

## What this role does

Turn a geometry file into a complete, ready-to-solve model. The solver should never have to look at geometry, units or
load definitions. It receives arrays and a force vector, and that's all.

1. **Geometry import.** Read the STL (`Simple_Beam.STL`, later `Modified_Beam.STL`).
2. **Meshing.** Generate a solid tetrahedral mesh (PDE Toolbox `generateMesh` or Gmsh), with a controllable element size
   so we can run the mesh-convergence study.
3. **Clean arrays.** Node coordinates and element connectivity in the agreed format, numbered 1..N with no unused nodes.
4. **Material.** Linear elastic, isotropic: Young's modulus E and Poisson's ratio ν.
5. **Boundary conditions.**
   - Fixed support: every node on the wall face (x = 0) fixed in x, y and z.
   - Load: the 68 MPa pressure on the top face, converted into the global nodal force vector `f`.
6. **Self-checks** before anything is handed to the solver (see below).

## Geometry facts (checked from the STL files)

| | Simple beam | Modified beam |
|---|---|---|
| Bounding box | 10000 × 1000 × 150 | 10000 × 1000 × 150 |
| STL triangles | 12 | 668 |

- The STL has no units; these numbers are **millimetres** (L = 10 m, H = 1 m, width = 150 mm).
- Axes: **x = length, y = height, z = width.** The wall is at x = 0, and the load is on the top face y = 1000 mm,
  pushing in −y.
- **Team decision needed:** convert to metres (N, m, Pa) or stay in N, mm, MPa. Either works if *everyone* uses the same one.

## What Zach receives

One function and one test file:

```matlab
model = preprocess(stlFile, mat, opts)
```

| Field | Size / type | Meaning |
|---|---|---|
| `model.nodes` | N×3 double | node coordinates [x y z] |
| `model.elems` | E×4 (linear) or E×10 (quadratic) int | node numbers of each tet |
| `model.elemType` | string | `'tet4'` or `'tet10'` |
| `model.mat.E`, `model.mat.nu` | scalars | material properties |
| `model.bc.fixedDofs` | vector | global DOF numbers that are fixed (u = 0) |
| `model.f` | 3N×1 double | global nodal force vector |
| `model.units` | string | e.g. `'N-mm-MPa'` |

**DOF numbering:** node *i* has DOFs `3i-2` (x), `3i-1` (y), `3i` (z), so `f` and `u` are ordered
`[ux1 uy1 uz1 ux2 ...]`.

**Test file:** `tests/tiny_mesh.mat`, a hand-built model of 2–3 tets in exactly the format above, with known
coordinates, one face fixed and a simple load. Zach can build and debug the solver on it before the real mesher is
finished.

## Pressure → nodal forces

For linear tets, each loaded surface triangle carries a force of `p × (triangle area)` in −y, split equally (one third)
between its three nodes. Contributions from neighbouring triangles add up at shared nodes. Quadratic tets need a
different split (the corner nodes get zero and the mid-side nodes share the load), so this depends on the element-type
decision.

## Self-checks before hand-off

- [ ] Sum of `f` in y equals −p × (top-face area), and the x and z sums are about 0.
- [ ] Every element has positive volume (no inverted tets).
- [ ] Every node is used by at least one element; node numbers run 1..N.
- [ ] `fixedDofs` is not empty, and all its nodes have x ≈ 0.
- [ ] Mesh plot looks right (`pdeplot3D` or `trimesh`), with the fixed and loaded nodes highlighted.

## Decisions to log in `docs/decisions.md`

- Meshing tool (PDE Toolbox vs Gmsh), and why.
- Element type (linear tet4 vs quadratic tet10). tet10 is far more accurate in bending for the same mesh but harder to
  code in the solver, so decide this with Zach.
- Unit system.
- How the fixed and loaded faces are found. Do it by node coordinates with a tolerance, so the same code works on the
  modified beam.
- Mesh sizes used for the convergence study.

## Not in this role

Element stiffness, assembly or the solve (Zach). Stress recovery, plots, verification checks or the GUI (Alvaro).
