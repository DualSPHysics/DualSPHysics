# Changelog - MoorDynPlus

All notable changes to MoorDynPlus are documented in this file.

---

## Changes since v2.3.0
**MoorDynPlus v2.3.X - May 21, 2026 - Ivan Martinez Estevez**

### [2.3.12] - 2026-12-11

#### Fixed
- Restart state now preserves per-node external fluid velocities used to calculate line drag. Older restart files remain supported.
- Standalone fairlead velocity and force arrays are initialized before use, removing nondeterministic forces and tension jumps.
- Standalone time integration no longer increments the simulation clock a second time after `FairleadsCalc` already advanced it.

### [2.3.11] - 2026-12-05

#### Improved
- End-of-step refresh now synchronizes line and connection outputs without recalculating derivatives or checking break tension again.
- Non-finite line-state errors now report the line, node, position, and velocity.

#### Fixed
- Connection time origins are initialized before fairlead updates, preventing non-finite fairlead states during initial-condition generation.

### [2.3.10] - 2026-06-02

#### Added
- Restart state export/import API for MoorDynPlus using `JBinaryData`
- DualSPHysics restart support for MoorDynPlus through `restartdata/PartExtra_XXXX.bi4`
- Restart persistence for the MoorDynPlus integration state vector, line break state and connection state

#### Improved
- Moorings configuration can now be restored during DualSPHysics `-partbegin` runs when MoorDynPlus restart data is available
- ForcePoints are reconfigured during mooring restart to recover fairlead coupling points

### [2.3.9] - 2026-05-31

#### Added
- README.md file

#### Improved
- Variable line properties inherited from ILineBase in a general way
- Numerical checks to avoid that the automatic dtM is 1e-4 times lower than initial
- XML format generation
- Date of the Copyright
- CHANGELOG.md

#### Fixed
- Variable breaking tension to maintain the range of the first and last nodes.

### [2.3.8] - 2026-05-27

#### Added
- Time-variable line properties for EA/E, BA, CDN/CDT, bending stiffness and break tension
- Support for inline values and file-based time tables in XML
- XML options: `<ea><k time="..." value="..."/></ea>` inside `<linedefault>` or `<line>`

#### Improved
- Automatic dtM substepping using current line stiffness, bending stiffness and bottom-contact damping
- Line dynamics calculations

#### Fixed
- Bottom-contact and VOF calculations
- Node damping output formatting
- Strain CSV units

### [2.3.7] - 2026-05-22

#### Improved
- XML read for bending configuration
- Function refactoring and code cleaning

#### Fixed
- Bug when using pretensioned lines combined with `z="auto"` in anchors

### [2.3.6] - 2026-05-21

#### Added
- Per-line bottom contact activation using `<contact activate="true|false"/>`
- Standalone VTK output for mooring nodes
- Node output channels: velocity, tension, strain rate, force, fluid velocity and bending force

#### Improved
- Refactored MoorDynPlus output writers into IOutputLine, IOutputNode and IOutputManager

#### Fixed
- `<pretension>` with automatic anchor Z positioning using `<fixconnection z="auto"/>`

### [2.3.5] - 2026-05-20

#### Added
- Discrete bending force support for mooring lines
- Node output channel 'm' for bending forces
- XML option: `<bending value="..."/>` inside `<linedefault>` or `<line>`

### [2.3.4] - 2026-05-19

#### Added
- Optional line pretension using `<pretension value="..."/>` as alternative to `<length>`
- XML option: `<pretension value="..."/>` inside `<linedefault>` or `<line>`

### [2.3.3] - 2026-05-18

#### Added
- Support to restore initial fairlead positions after IC generation
  - XML option: `<reset_moorings value="true" />`
- Support for automatic anchor positioning in Z axis
  - XML option: `<fixconnection x="..." y="..." z="auto" />`
- Support for irregular sea floor geometry for bottom contact
  - XML option: `<floorgeo file="..." scell="..." mkbound="..." zmindef="..." interpolate="true|false"/>` in `<solverOptions>`

### [2.3.2] - 2026-05-12

#### Changed
- Breaking lines now continue simulation by disabling only the broken segment contribution

#### Added
- XML option: `<breaktension value="..." firstnode="..." lastnode="..."/>` inside `<linedefault>` or `<line>`

### [2.3.1] - 2026-05-10

#### Added
- Support for lines connected between two connect nodes
- Additional validation checks for NaN and infinite values in:
  - Line states
  - Segment lengths
  - Strain rates
  - Relative velocities
  - Forces

#### Improved
- Improved management of connections using inheritance for types instead of Type attribute
- Automatic dtM estimation to use inertial line mass and axial added mass

#### Fixed
- Line representation when direction goes toward negative Z
- Division-by-zero risks in line dynamics and contact calculations

---

## Changes since v2.2.0
**MoorDynPlus v2.2.X - December 23, 2025 - Ivan Martinez Estevez**

### [2.2.2] - 2025-12-23

#### Added
- Fluid-mooring interaction
- XML option: `<sphfluidvel value="true" minkersum="0.1" comment="Applies the SPH velocity on nodes (default=false)" />` inside `<moorings>`

### [2.2.1] - 2024-11-09

#### Added
- VTK files generation with node information

### [2.2.0] - 2024-11-08

#### Added
- Regular wave generation support

---

## Changes since v2.1.0
**MoorDynPlus v2.1.X - July 01, 2024 - Ivan Martinez Estevez**

### [2.1.1] - 2024-11-08

#### Fixed
- Bug in CSV node data saving

### [2.1.0] - 2024-11-08

#### Changed
- File renaming and reorganization

---

## Changes since v2.0.0
**MoorDynPlus v2.0.X - October 24, 2021 - Ivan Martinez Estevez**

### [2.0.36] - 2022-01-26

#### Improved
- Display of maximum stretched length when line is longer than maximum possible value with seabed interaction

### [2.0.35] - 2021-11-24

#### Added
- User-defined or automatically calculated dtM using: `<dtM value="X" auto=[true|false] (default:auto=true)/>`

### [2.0.34] - 2021-11-24

#### Added
- Initial tensions display on connections of each mooring line
- JLog2 system for displaying information about bodies and connections

### [2.0.33] - 2021-11-24

#### Fixed
- Bug in tangential relative flow calculation

### [2.0.32] - 2021-11-23

#### Added
- Young's Modulus definition in XML input file (`<e>`)
- EA automatically calculated from E*Area

### [2.0.31] - 2021-11-23

#### Added
- Summary display of line configuration

### [2.0.30] - 2021-11-23

#### Improved
- DTM adjustment for time integration with warning system

### [2.0.29] - 2021-10-24

#### Added
- Selection of different depths for each mooring line

### [2.0.28] - 2021-10-22

#### Improved
- Volume calculation accuracy
- Get functions marked as const
- CSV data saving optimization

#### Changed
- Renamed "number" to "id" in each object class

#### Fixed
- Volume calculation bug

### [2.0.27] - 2021-07-30

#### Added
- Support for user-defined variables from XML

### [2.0.26] - 2021-07-30

#### Added
- VTK file generation of mooring lines in standalone mode

### [2.0.25] - 2021-07-28

#### Changed
- Renamed LineDefault class to LineBase

### [2.0.24] - 2021-07-27

#### Improved
- Code comments and structure

### [2.0.23] - 2021-06-07

#### Changed
- Data saving in CSV using `<output>` and `<savedata>` tags
- Maintained compatibility with older versions

### [2.0.22] - 2021-06-03

#### Added
- `<cstring>` and `<sstream>` includes to fix Linux compilation

#### Updated
- Makefiles and VS project with new DualSPHysics dependencies

### [2.0.21] - 2021-05-24

#### Changed
- Replaced tabs with double spaces
- Improved code organization
- Improved memory access for CSV data saving
- Range data saving from DualSPHysics by default

### [2.0.20] - 2021-05-07

#### Added
- New method to save data in CSV files

### [2.0.19] - 2021-05-07

#### Added
- Debug mode activation via XML file

### [2.0.18] - 2021-05-07

#### Improved
- Code style improvements

### [2.0.17] - 2021-05-06

#### Added
- FunMoorDyn.cpp/h class for common functions management
- IApi class for progress display in IC calculation and license information

#### Changed
- Renamed Types_moordyn.h to TypesMoorDyn.h
- Misc.cpp/h functions moved into namespace (misc::)

### [2.0.16]

#### Changed
- Exception changed to warning for: Unstretched length < distance between connections

### [2.0.15]

#### Improved
- Format output for real numbers

### [2.0.14]

#### Added
- Constraints to avoid unexpected XML tags

### [2.0.13]

#### Improved
- Gravity obtained from DSPH

### [2.0.12]

#### Added
- Output properties for each node

### [2.0.11]

#### Added
- Break tension feature which disables line at specified tension threshold

### [2.0.10]

#### Added
- Different water free surface settings

### [2.0.09]

#### Added
- Progress bar display

### [2.0.08]

#### Added
- QSlines class with Log and warning system

### [2.0.07]

#### Added
- Log system for console messages and file output (Run.out)
- Warning system for console display

### [2.0.06]

#### Added
- Support for moored floatings at different water depths

### [2.0.05]

#### Changed
- Output files not created when save data is not selected

### [2.0.04]

#### Added
- Mass and Volume calculation for connections
- Support for multiple moored floatings
- Support for multiple fairleads per line

#### Updated
- Moorings.cpp and JMooredFloatings classes

### [2.0.03]

#### Added
- `<connect>` connections support

### [2.0.02]

#### Changed
- New XML structure

### [2.0.01]

#### Added
- C++ reimplementation as MoorDynPlus

---

## MoorDyn C - Original Implementation
**Original MoorDyn C by Matt Hall (2015-2017)**

### [1.01.01C] - 2017-11-05

#### Added
- Basic friction model for seabed contact (saturated damping approach)
- FairleadsCalc2 function (1D array variant)

#### Fixed
- Calculation for tension output at arbitrary nodes
- Fairlead force to include weight of adjacent half-segment
- Anchor tension output (was showing fairlead value)
- Removed unused wave kinematics code

### [1.01.00C] - 2016-04-20

#### Changed
- Restructured time stepping interface function
- Changed from 6-DOF coupling at platform to 3-DOF coupling at individual fairleads

#### Added
- FairleadsCalc function for fairlead-based coupling (alternative to LinesCalc)
- Optional "dtOut" parameter for output file writing frequency
- GetNodePos() function for programmatic node position access
- Adjustment for isnan issues on Linux

#### Improved
- Function interface now accepts dtC parameter for coupling step size

### [1.00.04C] - 2016-02-15

#### Added
- Units header line in line-specific output files
- "WriteUnits" option to disable units lines in output files

### [1.00.03C] - 2016-01-11

#### Improved
- Input file parsing improvements
- Additional keyword recognition from MoorDyn F input files
- More informative error messages

#### Changed
- Removed case sensitivity in "vessel/fix/connect" keywords

#### Fixed
- **Critical**: Corrected net forces calculation
  - Roll and Yaw moments in Flines were completely wrong due to "-=" operator misuse

### [1.00.02C] - 2015-12-08

#### Fixed
- Removed double counting of connection self-weight in net force output
- Added functionality for individual X,Y,Z force component output
- LinesClose() function to allow repeated calls without errors
- Bottom contact general implementation for fairlead and anchor ends
- NaN check for node positions during simulation and initialization

#### Added
- Mac OSX and Linux compilation support
- "OSX" define for Mac compilation, "LINUX" for Linux
- Conditional openGL functions (requires "USEGL" define)

---

**Note**: MoorDynPlus v2.x is a C++ reimplementation derived from original MoorDyn C code by Matt Hall.
