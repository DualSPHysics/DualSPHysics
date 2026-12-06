# Changelog - DualSPHysics

This file tracks current DualSPHysics development changes using a compact changelog format. Use `Added`, `Improved` and `Fixed` for new entries.

Historical package-style release notes are kept separately in [RELEASE_NOTES.md](RELEASE_NOTES.md).

## Changes since v6.0.0

### [6.0.32] - 2026-12-06

#### Added

- Chrono: body-force CSV output now includes contact collision forces and moments, with units.

#### Fixed

- Chrono: starts the first active coupling step at the actual SPH step start after `FtPause`, avoiding an extra integration interval when SPH steps past the pause threshold.
- Chrono: reports a clock mismatch on the first active step when the restored Chrono time differs from the SPH step start.
- Chrono: advances to the end of the current time step and records input and state times separately in its exchange CSV.
- Chrono: corrected the ordering of off-diagonal inertia components passed for floating bodies.

### [6.0.31] - 2026-12-05

#### Fixed

- MoorDynPlus: initializes the fairlead time origin, preventing non-finite fairlead states during initial-condition generation.
- MoorDynPlus: refreshes line diagnostics and coupling forces at the end-of-step state without rechecking break tension.

#### Improved

- MoorDynPlus: non-finite line-state diagnostics now report the line, node, position, and velocity.

### [6.0.20] - 2026-06-19

#### Added

- Chrono: restart mode.
- Chrono and FEA: restart export/import through `JBinaryData` and DualSPHysics restart support through `restartdata/PartExtra_XXXX.bi4`.
- Chrono: generic element-or-attribute readers in `JXml`, used by Chrono configuration parsing.
- Chrono: additional XML options for collision setup.
- Chrono: adaptive and variable internal time stepping for improved system stability.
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

#### Fixed

- MoorDynPlus: fixed line representation when a line is created in the `-Z` direction.
- MoorDynPlus: added validation checks for NaN and infinite values.
- MoorDynPlus: fixed division-by-zero risks in line dynamics and contact calculations.

Older package release notes are kept in [RELEASE_NOTES.md](RELEASE_NOTES.md).
