# MoorDynPlus

MoorDynPlus is the DualSPHysics mooring module derived from MoorDyn. It models mooring lines, connections, fairleads, anchors, bottom contact and optional wave/current coupling for **standalone runs** or coupled DualSPHysics simulations.

**Current version**: `v2.3.X (2026)`

## Overview

MoorDynPlus is a fast, physics-based mooring system solver suitable for:
- **Standalone analysis**: Simulate mooring dynamics independently from SPH
- **Coupled simulations**: Integrate seamlessly with DualSPHysics CFD/FEA
- **Equilibrium studies**: Compute static configurations for initial conditions
- **Parametric studies**: Batch simulate various mooring configurations

No external dependencies—fully self-contained with integrated VTK export for visualization.

## Key Features

- **Standalone or coupled**: Run independently with XML input or coupled with DualSPHysics
- **Dynamic connections**: Fixed anchors, vessel fairleads, and shared dynamic points
- **Flexible lines**: Pretensioned cables, automatic anchor positioning, time-variable properties
- **Advanced dynamics**: Discrete bending forces, tension limits, bottom contact modeling
- **Automatic stepping**: Adaptive time-stepping based on system stiffness and contact forces
- **Rich outputs**: CSV and VTK files for post-processing and visualization
- **Bathymetry support**: External floor geometry for realistic seabed interaction

## Quick Links

- [**Build Instructions**](#build) — Get started with CMake
- [BUILDING.md](BUILDING.md) — Detailed build guide for all platforms
- [**Usage Examples**](#standalone-usage) — Run mooring simulations standalone
- [**XML Configuration**](#xml-format) — Input file format and structure
- [**Troubleshooting**](#troubleshooting) — Solutions to common issues
- [**Citation**](#citation) — Reference paper for MoorDynPlus usage

## Build

### Quick Start - Standalone Build with CMake

The recommended way to build MoorDynPlus standalone is using CMake. This automatically handles platform-specific configurations (Linux/GCC, Windows/MSVC).

#### Linux (GCC)
```bash
cd src/source/Source_DSphMoorDynPlus
mkdir -p build
cd build
cmake .. -DMOORDYNPLUS_BUILD_EXECUTABLE=ON -DCMAKE_BUILD_TYPE=Release
cmake --build . --config Release --parallel 4
```

**Output locations:**
- Static library: `src/lib/linux_gcc/libdsphmoordynplus_64.a`
- Executable: `bin/linux/MoorDynPlus_linux64`

#### Windows (Visual Studio)
```powershell
cd src\source\Source_DSphMoorDynPlus
mkdir build
cd build
cmake .. -DMOORDYNPLUS_BUILD_EXECUTABLE=ON -G "Visual Studio 17 2022" -A x64
cmake --build . --config Release --parallel 4
```

**Output locations:**
- Static library: `src/lib/vs2022/LibDSphMoorDynPlus_x64_*.lib`
- Executable: `bin/windows/MoorDynPlus_win64.exe`

### Build Options

- **`MOORDYNPLUS_BUILD_EXECUTABLE=ON|OFF`** (default: `OFF`)
  - `ON`: Build both library and standalone executable
  - `OFF`: Build library only

- **`CMAKE_BUILD_TYPE`** (Linux/GCC only)
  - `Release`: Optimized build, smaller executable
  - `Debug`: With debug symbols for debugging

### Makefile Alternative

For Linux, the legacy makefile is still available:

```bash
# Library only
make -f Makefile_MoorDynPlus USE_DSPH=NO

# Library + Standalone executable
make -f Makefile_MoorDynPlus USE_DSPH=NO BUILD_EXECUTABLE=YES
```

### Static Library Extraction

To use MoorDynPlus as a library in your own C++ projects:

#### Linux
Link against `src/lib/linux_gcc/libdsphmoordynplus_64.a`:
```bash
g++ -o myapp myapp.cpp -L./src/lib/linux_gcc -ldsphmoordynplus_64 -std=c++11
```

Include the header:
```cpp
#include "DSphMoorDynPlus.h"
```

#### Windows
Link against `src/lib/vs2022/LibDSphMoorDynPlus_x64_*.lib`:
- Add include path: `src/source/Source_DSphMoorDynPlus`
- Link library: `src/lib/vs2022/LibDSphMoorDynPlus_x64_*.lib`

## Standalone Usage

### Basic Execution

The standalone executable analyzes mooring systems independently without DualSPHysics coupling.

**Command-line syntax:**
```text
MoorDynPlus [options] [xmlfile]
```

### Command-line Options

| Option | Default | Description |
|--------|---------|-------------|
| `[xmlfile]` | `moordynplus.xml` | Path to MoorDynPlus XML input file |
| `-root:<node>` | `moordynplus` | Root XML node name |
| `-dirout:<dir>` | `./MoorDynPlus_out` | Output directory for results |
| `-static` | - | Compute static/initial configuration only (no time-stepping) |
| `-restart:<file>` | - | Load standalone MoorDynPlus restart state from a BI4 file |
| `-saverestart:<file>` | - | Save standalone MoorDynPlus restart state to a BI4 file at the end of the run |
| `-fmt[:file]` | - | Generate/save XML format reference file |

### Usage Examples

**1. Basic run with default settings:**

Linux:
```bash
./bin/linux/MoorDynPlus_linux64 moordynplus.xml
```

Windows:
```powershell
.\bin\windows\MoorDynPlus_win64.exe moordynplus.xml
```
Creates output in `./MoorDynPlus_out/`

**2. Run with custom output directory:**

Linux:
```bash
./bin/linux/MoorDynPlus_linux64 moordynplus.xml -dirout:./results/test_case_01
```

Windows:
```powershell
.\bin\windows\MoorDynPlus_win64.exe moordynplus.xml -dirout:.\results\test_case_01
```

**3. Compute static/initial configuration only:**

Linux:
```bash
./bin/linux/MoorDynPlus_linux64 moordynplus.xml -static -dirout:./static_solution
```

Windows:
```powershell
.\bin\windows\MoorDynPlus_win64.exe moordynplus.xml -static -dirout:.\static_solution
```
Useful for obtaining equilibrium configuration before dynamic simulation

**4. Save and restart a standalone run:**

Linux:
```bash
./bin/linux/MoorDynPlus_linux64 moordynplus.xml -dirout:./run_part1 -saverestart:restart.bi4
./bin/linux/MoorDynPlus_linux64 moordynplus.xml -dirout:./run_part2 -restart:restart.bi4
```

Windows:
```powershell
.\bin\windows\MoorDynPlus_win64.exe moordynplus.xml -dirout:.\run_part1 -saverestart:restart.bi4
.\bin\windows\MoorDynPlus_win64.exe moordynplus.xml -dirout:.\run_part2 -restart:restart.bi4
```

The first run writes the state at the final simulation time. Use an XML with the desired first-stage `timeMax`; the restarted run continues from that saved state.

**5. Generate XML format reference:**

Linux:
```bash
./bin/linux/MoorDynPlus_linux64 -fmt:moordynplus_format.xml
```

Windows:
```powershell
.\bin\windows\MoorDynPlus_win64.exe -fmt:moordynplus_format.xml
```
Creates reference documentation for XML input structure

**5. Custom root XML node:**

Linux:
```bash
./bin/linux/MoorDynPlus_linux64 custom_mooring.xml -root:mooring_data -dirout:./output
```

Windows:
```powershell
.\bin\windows\MoorDynPlus_win64.exe custom_mooring.xml -root:mooring_data -dirout:.\output
```
When XML root element is not `<moordynplus>`

### Output Files

MoorDynPlus generates results based on `<savedata>` configuration:

| File Type | Description |
|-----------|-------------|
| `*.csv` | Connection data: position, velocity, force, tension |
| `*.vtk` | VTK unstructured mesh for visualization (lines, nodes) |
| `Run_MoorDynPlus.out` | Run log with initialization and solver information |
| `*.vtk` | Bathymetry/floor geometry (if applicable) |
| `moordynplus_format.xml` | XML format reference (with `-fmt` option) |

### Visualization

Generated VTK files can be opened with:
- [ParaView](https://www.paraview.org/) (recommended)

## XML Format

### Generating Format Reference

Generate the complete XML schema documentation:

Linux:
```bash
./bin/linux/MoorDynPlus_linux64 -fmt:moordynplus_format.xml
```

Windows:
```powershell
.\bin\windows\MoorDynPlus_win64.exe -fmt:moordynplus_format.xml
```

Or view the static reference:
```text
doc/xml_format/_FmtXML_MoorDynPlus.xml
```

### Basic Structure

**Standalone MoorDynPlus XML:**

Use `bin/windows/moordynplus2.xml` as the current runnable example. It covers `<linedefault>` inheritance, per-line overrides, time-variable line properties, and connection output through `<savedata>`.

A reduced excerpt of that file is:

```xml
<?xml version="1.0" encoding="UTF-8"?>
<moordynplus comment="MoorDynPlus configuration">
  <solver>
    <gravity value="9.81" />
    <waterDepth value="2.5" />
    <dtM value="0.001" auto="true" />
    <timeMax value="2" />
  </solver>

  <bodies>
    <body ref="45" />
  </bodies>

  <lines>
    <linedefault>
      <ea value="2.9e3" />
      <diameter value="3.656e-3" />
      <massDenInAir value="0.0607" />
      <ba value="-0.8" />
      <cdn value="1.6" />
      <cdt value="0.05" />
      <outputFlags value="pvt" />
    </linedefault>

    <line>
      <vesselconnection bodyref="45" x="0.5" y="0" z="-2" />
      <fixconnection x="-0.5" y="0" z="-2.5" />
      <length value="1.2" />
      <segments value="10" />
    </line>
  </lines>

  <savedata>
    <time starTime="0" endTime="2" dtOut="0.01" />
    <tension value="true" />
    <force value="true" />
    <velocity value="true" />
    <position value="true" />
  </savedata>
</moordynplus>
```

**Key XML sections:**
- `<solver>` or legacy `<solverOptions>`: Solver parameters, water depth, time-stepping
- `<bodies>`: Floating structures with mass and initial conditions
- `<connects>`: Fairleads (vessel attachment) and anchors (seabed/fixed)
- `<lines>`: Cable/chain mooring line definitions and properties
- `<savedata>`: Output options (CSV, VTK files)

## Outputs

Depending on XML options, MoorDynPlus can write:

- **CSV connection data**: position, velocity, force, tension and bending for each fairlead/anchor
- **VTK line data**: 3D geometry and state variables of mooring lines at each time step
- **VTK node data**: Node positions, velocities, and forces
- **Bathymetry VTK**: Floor geometry and bottom contact visualization
- **Run log**: Initialization summary, solver statistics, error messages

## Dependencies

### Build Requirements

- **CMake**: 3.15 or higher
- **C++ Compiler**:
  - Linux: GCC 4.9+ (with C++11 standard library)
  - Windows: Microsoft Visual Studio 2019 or 2022
- **Standard Libraries**: Only STL (Standard Template Library), no external dependencies

### Runtime Requirements

- No external runtime dependencies
- Static linking ensures standalone portability
- All math and VTK support is built-in

## Project Structure

```
Source_DSphMoorDynPlus/
├── CHANGELOG.md                 # Log with the added/improved/fixed changes
├── CMakeLists.txt               # CMake build configuration
├── Makefile_MoorDynPlus         # Legacy makefile (Linux)
├── README.md                    # This file
│
├── Main Components
├── MoorDynPlus.h/.cpp          # Main module and standalone runner
├── DSphMoorDynPlus.h/.cpp      # DualSPHysics coupling interface
├── IApi.h                      # Version, licensing, XML helper
├── main.cpp                    # Used for standalone execution
│
├── Physics Modules
├── IEnvironment.h/.cpp         # Solver, depth, dtM control
├── ILine.h/.cpp                # Line dynamics, contact, bending
├── IConnection.h/.cpp          # Fairleads, anchors, nodes
├── IBody.h/.cpp                # Vessel/floating body data
├── IOutput.h/.cpp              # CSV and VTK output generation
├── IWaves.h/.cpp               # Wave/current coupling
├── IBathymetryContact.h/.cpp   # Bottom contact and bathymetry
├── IFloorGeo.h/.cpp            # Floor geometry handling
├── IQSlines.h/.cpp             # Quasi-static line solver
├── JBathymetryPos.h/.cpp       # Bathymetry interpolation
├── JTrianglesMesh.h/.cpp       # Triangle mesh operations
├── FunMoorDynPlus.h/.cpp       # Utility functions
├── Misc.h/.cpp                 # Miscellaneous helpers
│
├── Embedded Libraries
├── kiss_fft.*                   # FFT implementation
│
├── Shared Tools (from parent directory)
└── ../JXml.*                    # XML parsing
    ../JSpVtkData.*              # VTK data structures
    ../JSaveCsv2.*               # CSV output
    ../JDataArrays.*             # Array management
    ... (other utility classes)
```

## Troubleshooting

### Build Issues

**Problem**: CMake not found
- **Solution**: Install CMake from [cmake.org](https://cmake.org/download/)
- **Linux**: `sudo apt-get install cmake` or `brew install cmake` (macOS)

**Problem**: Compiler not found (Linux)
- **Solution**: Install GCC development tools
  - Ubuntu/Debian: `sudo apt-get install build-essential`
  - RedHat/CentOS: `sudo yum install gcc-c++ make`

**Problem**: Visual Studio not detected (Windows)
- **Solution**: Specify compiler explicitly:
  ```powershell
  cmake .. -G "Visual Studio 17 2022" -A x64
  ```
  Adjust version number if using different VS version

**Problem**: Build fails with symbol errors
- **Solution**: Ensure clean build directory
  ```bash
  rm -rf build
  mkdir build && cd build
  cmake .. -DMOORDYNPLUS_BUILD_EXECUTABLE=ON
  cmake --build .
  ```

### Execution Issues

**Problem**: Executable not found after build
- **Location**: Check `bin/linux/` (Linux) or `bin/windows/` (Windows)
- **Verify**: `cmake --install . --verbose` shows install paths

**Problem**: "Cannot open file: moordynplus.xml"
- **Solution**: Ensure XML file exists in current directory or provide full path:
  ```bash
  ./MoorDynPlus /full/path/to/moordynplus.xml -dirout:./output
  ```

**Problem**: "Cannot create output directory"
- **Solution**: Ensure write permissions and parent directory exists:
  ```bash
  mkdir -p ./output
  ./MoorDynPlus moordynplus.xml -dirout:./output
  ```

**Problem**: XML parsing errors
- **Solution**: Validate XML format:
  1. Generate format reference: `MoorDynPlus -fmt:format.xml`
  2. Validate against reference using XML validator
  3. Check for unclosed tags, special characters

### Performance

**Problem**: Simulation runs very slowly
- **Solution**: Check solver settings in XML:
  - Increase `dtM` value (but test stability)
  - Enable `dtM auto="true"` for automatic stepping
  - Check line count and node resolution

**Problem**: Out of memory errors
- **Solution**: Reduce problem size:
  - Decrease number of nodes per line
  - Reduce total number of lines
  - Lower data save frequency
  - Check the stiffness parameters of the lines.

## Further Information

- **CHANGELOG.md**: Version history and feature changes
- **IApi.h**: Version information, licensing text
- **doc/xml_format/_FmtXML_MoorDynPlus.xml**: Generated XML format reference

## Documentation Files

This MoorDynPlus distribution includes:

| Document | Purpose |
|----------|---------|
| [README.md](README.md) | Overview, quick-start, and architecture (this file) |
| [CHANGELOG.md](CHANGELOG.md) | Version history and detailed changes |
| [LICENSE](LICENSE) | MoorDynPlus license text |

## Support Resources

**For runtime problems:**
- Check `Run_MoorDynPlus.out` generated in the output directory after execution
- Validate XML format: `MoorDynPlus -fmt:schema.xml`

**For API integration:**
- Check `DSphMoorDynPlus.h` for function signatures

## Citation

If you use MoorDynPlus or the DualSPHysics-MoorDynPlus coupling in academic work, please cite:

Martinez-Estevez, I., Tagliafierro, B., Dominguez, J. M., Marzeddu, A., de Castro, M., & Crespo, A. J. C. (2026). Coupling between an SPH-based fluid solver and mooring dynamics for floating offshore devices: DualSPHysics and MoorDynPlus. *Journal of Ocean Engineering and Science*, 11(2), 381-405. https://doi.org/10.1016/j.joes.2025.12.001

```bibtex
@article{MartinezEstevez2026DualSPHysicsMoorDynPlus,
  title   = {Coupling between an SPH-based fluid solver and mooring dynamics for floating offshore devices: DualSPHysics and MoorDynPlus},
  author  = {Martinez-Estevez, I. and Tagliafierro, B. and Dominguez, J. M. and Marzeddu, A. and de Castro, M. and Crespo, A. J. C.},
  journal = {Journal of Ocean Engineering and Science},
  volume  = {11},
  number  = {2},
  pages   = {381--405},
  year    = {2026},
  doi     = {10.1016/j.joes.2025.12.001},
  url     = {https://www.sciencedirect.com/science/article/pii/S2468013325001019}
}
```

## License

`<MOORDYN>` Copyright (c) 2014-2018 by Matt Hall  
`<MOORDYNPLUS>` Copyright (c) 2018-2026 by Ivan Martinez Estevez

Ivan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)  
Matt Hall (github.com/mattEhall)

MoorDynPlus is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or, at your option, any later version.

Linking the MoorDynPlus library statically or dynamically with other modules is making a combined work based on this library. Thus, the terms and conditions of the GNU General Public License cover the whole combination. As a special exception, the copyright holders of MoorDynPlus give permission to dynamically link this library with DualSPHysics to produce a combined model featuring the capabilities of both DualSPHysics and MoorDynPlus. This exception is strictly limited to linking between the compiled MoorDynPlus library and DualSPHysics.

MoorDynPlus is distributed WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.
