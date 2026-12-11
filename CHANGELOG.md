# Changelog - DualSPHysics

This file tracks DualSPHysics development changes under `Added`, `Improved`, `Fixed` and `Removed`.

Historical package release notes are available in [RELEASE_NOTES.pdf](RELEASE_NOTES.pdf) (repository source: [RELEASE_NOTES.md](RELEASE_NOTES.md)).

## Changes since v5.4

### [6.0.34] - 2026-12-11

#### Added

- Solver: single-node multi-GPU execution with dynamic load balancing.
- Solver: Wendland C6 kernel as a replacement for Cubic Spline.
- Solver: independent selection of viscosity and turbulence models.
- Solver: build information in the execution log.
- Solver: pressure in VTK and CSV particle output during simulation.
- Solver: CSV export of excluded boundary particles before termination.
- Solver: NaN and infinity diagnostics before termination when boundary particles are excluded.
- Solver: checks for NaN and infinite values in floating body updates with SPH and Chrono.
- GEOMECH: single-phase geomechanics solver based on DualSPHysics v5.2.
- Mixed BC: selection of boundary conditions by `mk` value.
- mDBC: `TanVel0` mode with zero boundary particle velocity and penetration correction.
- mDBC: kernel correction and penetration control for floating body particles.
- DivClean: divergence cleaning to filter acoustic waves.
- DivClean: new `-divclean` execution option.
- DivClean: periodic boundary conditions on CPU and GPU.
- FlexStruct: staggered time stepping for TLSPH.
- Chrono: coupling with the FEA module in Project Chrono v9.
- MoorDynPlus: one-way fluid–mooring interaction in v2.2.
- Restart: support for DBC, mDBC, floating bodies and wave generation with AWAS.
- SPH coupling: near-field flow nesting using mesh data in a relaxation zone.
- Damping: VTK output of damping applied to the initial fluid with `svcfgpart`.
- Gauges: pressure calculated from density in mesh gauges (`<mesh>`).
- Gauges: `<kcdummyvtk>` to remove dummy points from VTK output.
- Gauges: `<savevtksdir>` to write VTK files to separate subdirectories.
- GenCase: fluid filtering from a PART file using `<filterfluid>` in `<redraw>`.
- GenCase: initial fluid velocity and density from previous 2-D or 3-D simulations using `<velpart>` and `<densitypart>` in `<initials>`.
- GenCase: free drawing with points from external files.
- GenCase: `SetFrChkGridOverlap` option to skip the grid overlap check in FrDraw.
- GenCase: `DrawRect` command for axis-aligned rectangular surfaces with optional holes.
- GenCase: `Gamma`, `SpeedSystem`, `CoefSound`, `SpeedSound`, `CoefH` and `CoefHdp` available as variables from `<constantsdef>`.
- GenCase: `HSwl`, `SpeedSystem` and `SpeedSound` available after the speed of sound is calculated.
- GenCase: `frdrawpartsvtk` examples in `GenCase_CaseTemplate.xml`.
- GenCase (JNumex): new `mulmatx()`, `mulmaty()` and `mulmatz()` functions.
- MeasureTool: `-elevationrel` to compute fluid elevation relative to a user-defined bottom line.
- MeasureTool: `-savevtkmesh` to export fluid properties such as velocity and pressure on a VTK triangle mesh.
- Chrono: restart mode.
- Chrono and FEA: restart export/import through `JBinaryData` and DualSPHysics restart support through `restartdata/PartExtra_XXXX.bi4`.
- Chrono: generic element-or-attribute readers in `JXml`, used by Chrono configuration parsing.
- Chrono: additional XML options for collision setup.
- Chrono: adaptive and variable internal time stepping for improved system stability.
- Chrono: body-force CSV output now includes contact collision forces and moments, with units.
- FEA: rotations in deformation calculations.
- FEA: new FEA-rigid body links.
- FEA: GPU implementation for force computation.
- FEA: VTK export of FEA geometry during simulation.
- FEA: 3-D bending and stress calculations.
- FEA: FEA-mooring coupling.
- MoorDynPlus: restart mode.
- MoorDynPlus: restart export/import through `JBinaryData` and DualSPHysics restart support through `restartdata/PartExtra_XXXX.bi4`.
- MoorDynPlus: time-variable line properties for EA/E, BA, drag coefficients, bending stiffness and break tension using inline XML values or file-based time tables.
- MoorDynPlus: connect-to-connect lines.
- MoorDynPlus: optional line pretension.
- MoorDynPlus: automatic anchor Z positioning.
- MoorDynPlus: irregular sea-floor geometry for bottom contact.
- MoorDynPlus: restoration of initial fairlead positions after initial-condition generation.
- MoorDynPlus: per-line bottom-contact activation/deactivation.
- MoorDynPlus: discrete bending force support.

#### Improved

- Solver: XML options now accept formulation names while retaining the previous syntax for supported options.
- Solver: new command-line options match the XML settings. Equivalent legacy options remain supported.
- Solver: validation of XML parameter names against the list of supported keys.
- Solver: improved pressure calculation using Monaghan's equation for `gamma=7`.
- Solver: improved binary file I/O checks and error messages.
- DivClean: simplified implementation and removed unused CPU code.
- FlexStruct: updated staggered time-stepping policy to preserve the user selection at the equality thresholds, warn without disabling for `1 < cs/cf < 1.5`, disable below `cs/cf = 1` or without fluid, and recommend activation above `cs/cf = 5`.
- Chrono: significantly improved performance with Project Chrono v9.
- Wave generation: included the source code, removing the dependency on the precompiled `JWaveGenLib` library.
- Gauges: extended gauge evaluation when the simulation end time (`tmax`) increases during execution.
- Gauges: configuration checks specific to each gauge type.
- GenCase: improved performance and memory management.
- GenCase: updated the XML `<parameters>` section for DualSPHysics v6.0.04 and later.
- ComputeForces: significantly faster moment calculations.
- FEA: improved 2-D bending and stress calculations.
- FEA: improved beam inertia and stress handling for circular sections.
- FEA: made 2-D and 3-D beam helper calls explicit.
- FEA: beam stress now uses Chrono nodal rotations when `userot` is enabled, keeping stress consistent with rotated beam sections.
- FEA: beam particles are assigned using the closest current beam segment, improving restart robustness for already deformed beams.
- MoorDynPlus: automatic `dtM` substepping now considers current stiffness, bending stiffness, bottom-contact damping, inertial line mass and axial added mass.
- MoorDynPlus: improved line breaking behavior.
- MoorDynPlus: improved line dynamics.
- MoorDynPlus: improved bottom-contact and VOF calculations.
- MoorDynPlus: improved XML format generation.
- MoorDynPlus: improved output writer structure.
- MoorDynPlus: non-finite line-state diagnostics now report the line, node, position, and velocity.

#### Fixed

- Solver: fixed generation of mesh data files larger than 4 GB.
- DivClean: corrected an error in the CPU implementation.
- mDBC: corrected GPU particle mass handling with `NoPenetration`.
- GenCase: resetting drawing settings now also resets clipping in `JShapeVtk`.
- Chrono: starts the first active coupling step at the actual SPH step start after `FtPause`, avoiding an extra integration interval when SPH steps past the pause threshold.
- Chrono: reports a clock mismatch on the first active step when the restored Chrono time differs from the SPH step start.
- Chrono: advances to the end of the current time step and records input and state times separately in its exchange CSV.
- Chrono: corrected the ordering of off-diagonal inertia components passed for floating bodies.
- MoorDynPlus: fixed line representation when a line is created in the `-Z` direction.
- MoorDynPlus: added validation checks for NaN and infinite values.
- MoorDynPlus: fixed division-by-zero risks in line dynamics and contact calculations.
- MoorDynPlus: initializes the fairlead time origin, preventing non-finite fairlead states during initial-condition generation.
- MoorDynPlus: refreshes line diagnostics and coupling forces at the end-of-step state without rechecking break tension.
- MoorDynPlus: restart now preserves per-node external fluid velocities used by line drag, avoiding force reconstruction discontinuities.

#### Removed

- Solver: Cubic Spline kernel.
- Solver: DDT1 (Molteni and Colagrossi).
- Solver: DDT2 (Fourtakas, inner mode).
- Solver: obsolete `PosDouble`, `PartsOutMax`, `IncZ`, `DomainFixed`, `DomainFixedXmin`, `DomainFixedXmax`, `DomainFixedYmin`, `DomainFixedYmax`, `DomainFixedZmin` and `DomainFixedZmax` parameters.
- GenCase: `<lattice>` in `<constantsdef>`.
