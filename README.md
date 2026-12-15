# DualSPHysics

<p align="center">
  <a href="https://dual.sphysics.org/">
    <img src="https://dual.sphysics.org/wp-content/uploads/logos/dualsphysics.png" alt="DualSPHysics" width="300">
  </a>
</p>

<p align="center">
  Open-source Smoothed Particle Hydrodynamics (SPH) software for free-surface, coastal, offshore and multiphysics simulations.
</p>

<p align="center">
  <img src="https://img.shields.io/badge/version-v6.0-1f6feb?logo=git&logoColor=white" alt="DualSPHysics v6.0">
  <img src="https://img.shields.io/badge/CUDA-GPU-76b900?logo=nvidia&logoColor=white" alt="CUDA GPU execution">
  <img src="https://img.shields.io/badge/OpenMP-CPU-4b32c3" alt="OpenMP CPU execution">
  <img src="https://img.shields.io/badge/CMake-%3E%3D3.18-064f8c?logo=cmake&logoColor=white" alt="CMake 3.18 or newer">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-LGPL--2.1-blue" alt="LGPL-2.1"></a>
</p>

> This README refers to the full DualSPHysics package downloadable from the [DualSPHysics website](https://dual.sphysics.org/downloads/). It is also included in the source-code repository, where some package directories, binaries, examples or auxiliary tools can be absent or reduced.

## Contents

- [DualSPHysics](#dualsphysics)
  - [Contents](#contents)
  - [Project scope](#project-scope)
  - [Package and repository files](#package-and-repository-files)
  - [Capabilities](#capabilities)
  - [Other tools and libraries](#other-tools-and-libraries)
    - [GUI and visualization](#gui-and-visualization)
    - [Coupling libraries](#coupling-libraries)
  - [Repository layout](#repository-layout)
  - [Getting started](#getting-started)
    - [Git LFS](#git-lfs)
    - [Users](#users)
    - [Developers](#developers)
  - [Build summary](#build-summary)
  - [Case configuration references](#case-configuration-references)
  - [Documentation and support](#documentation-and-support)
  - [Citation](#citation)
    - [Reference papers](#reference-papers)
    - [Capability-specific references](#capability-specific-references)
  - [Contributing and license](#contributing-and-license)

## Project scope

DualSPHysics is based on the SPHysics model and is developed for engineering problems where free-surface deformation, moving bodies, complex boundaries or strong multiphysics coupling make mesh-based methods difficult to apply.

This checkout contains the DualSPHysics solver source, CMake and Visual Studio build files, Linux Makefiles, XML format templates, example documentation, platform binaries and optional coupling sources/libraries used by this development branch.

## Package and repository files

See [PACKAGE_FILES.md](PACKAGE_FILES.md) for the expected full-package file structure and the reduced layout published in the source-code repository.

## Capabilities

The capabilities below are grouped from the solver scope described in the reference papers and limited to modules present in this checkout. Optional items depend on the corresponding build flags and packaged libraries.

| Area | Implemented capabilities |
| --- | --- |
| Solver core and execution | Weakly compressible SPH for free-surface flows; CPU/OpenMP and CUDA GPU execution; multi-GPU support when compiled; single- and double-precision paths; Verlet and symplectic time integration; restart support. |
| SPH numerics | Cubic spline and Wendland kernels; artificial and laminar/SPS viscosity; Molteni and Fourtakas density diffusion terms; divergence cleaning when enabled; particle shifting and advanced shifting; variable-resolution regions. |
| Boundaries, bodies and motion | Dynamic Boundary Conditions (DBC), modified DBC (mDBC) and mixed-boundary modes; rigid floating bodies; imposed linear/angular motion and motion references; periodic boundaries; external acceleration/force input; particle filtering for selected outputs. |
| Waves and open boundaries | Regular, irregular, focused and solitary wave generation; wave paddles; active wave absorption (AWAS); damping zones; multi-layer pistons; relaxation zones; inlet/outlet zones with file-based, AWAS and mesh-interpolated velocity data. |
| Coupled physics and offshore systems | Project Chrono coupling for rigid-body dynamics, contacts, constraints, hinges, sliders and springs; Chrono FEA coupling for flexible structures; MoorDynPlus mooring lines; SPH-DEM/Chrono collision paths for body interaction. |
| Additional physics branches | Total Lagrangian SPH flexible structures in the main source tree; package support for multiphase gas-liquid and Newtonian/non-Newtonian workflows through the documented examples and legacy multiphase source tree. |
| Case setup, output and analysis | XML case definition through GenCase; parser-supported XML templates; binary, CSV and VTK outputs; gauges; force and floating-body data; boundary/floating/particle VTK conversion; measure and iso-surface post-processing tools when present in the package. |

See [CHANGELOG.md](CHANGELOG.md) for the current development changelog and [RELEASE_NOTES.md](RELEASE_NOTES.md) for historical package release notes.

## Other tools and libraries

DualSPHysics is developed around a small ecosystem of companion repositories. The main public repository is [DualSPHysics/DualSPHysics](https://github.com/DualSPHysics/DualSPHysics).

### GUI and visualization

| Tool | Purpose | Repository |
| --- | --- | --- |
| DesignSPHysics | FreeCAD-based workbench for preparing DualSPHysics cases and workflows. | [https://github.com/DualSPHysics/DesignSPHysics](https://github.com/DualSPHysics/DesignSPHysics) |
| VisualSPHysics | Blender-based visualization workflow for DualSPHysics results. | [https://github.com/EPhysLab-UVigo/VisualSPHysics](https://github.com/EPhysLab-UVigo/VisualSPHysics) |

### Coupling libraries

| Tool or library | Purpose | Repository |
| --- | --- | --- |
| DSPHChronoLib | Two-way coupling library that connects DualSPHysics with Project Chrono. | [https://github.com/DualSPHysics/DSPHChronoLib](https://github.com/DualSPHysics/DSPHChronoLib) |
| MoorDynPlus | Mooring dynamics library used by the DualSPHysics MoorDynPlus coupling. | [https://github.com/imestevez/MoorDynPlus](https://github.com/imestevez/MoorDynPlus) |

## Repository layout

Main folders:

- [bin](bin) - platform binaries and runtime libraries.
  - [bin/linux](bin/linux) - Linux executables and runtime files.
  - [bin/windows](bin/windows) - Windows executables and runtime DLLs.
- [doc](doc) - documentation assets.
  - [doc/help](doc/help) - local help files.
  - [doc/xml_format](doc/xml_format) - parser-supported XML templates.
- [examples](examples) - example documentation and cases.
- [src](src) - source tree, build inputs and optional coupling dependencies.
  - [src/source](src/source) - main DualSPHysics solver source, CMake project and Linux Makefiles.
    - [src/source/Source_JWaveGen](src/source/Source_JWaveGen) - wave generation, multi-layer piston and relaxation-zone source code.
    - [src/source/Source_DSphMoorDynPlus](src/source/Source_DSphMoorDynPlus) - MoorDynPlus source used by the coupled solver build.
  - [src/VS](src/VS) - Visual Studio 2022 solutions and projects.
  - [src/lib](src/lib) - platform libraries used by optional couplings.
    - [src/lib/linux_gcc](src/lib/linux_gcc) - Linux GCC libraries.
    - [src/lib/vs2022](src/lib/vs2022) - Visual Studio 2022 libraries.
- [src_mphase](src_mphase) - legacy multiphase source tree.
  - [src_mphase/DSPH_v5.0_NNewtonian](src_mphase/DSPH_v5.0_NNewtonian) - non-Newtonian DualSPHysics 5.0 source tree.

## Getting started

### Git LFS

[Git LFS](https://git-lfs.com/) is required to download the large binary dependencies in this repository. Install it with your platform's package manager or the installer from the Git LFS website, then initialize it before cloning:

```text
git lfs install
```

If you already cloned the repository without Git LFS, download the missing files with:

```text
git lfs install
git lfs pull
```

### Users

For normal case preparation and execution, start from the official package. It includes GenCase, execution scripts, post-processing tools, examples and manuals packaged together.

This repository is useful when you need to inspect or modify the solver itself. A DualSPHysics executable runs an already generated case; GenCase is responsible for preparing the particle input from XML.

### Developers

1. Keep the repository layout intact. Several build files use relative paths to `src/source`, `src/lib`, `bin/windows` and `bin/linux`.
2. Read [BUILD.md](BUILD.md) before configuring a build. It documents CMake, Visual Studio and GNU Make routes.
3. Decide whether the build should include CUDA, Chrono, WaveGen and MoorDynPlus. The CMake options are `ENABLE_CUDA`, `ENABLE_CHRONO`, and `ENABLE_MOORDYNPLUS`.
4. Use the XML templates in [doc/xml_format](doc/xml_format) as the local reference for supported case syntax.

## Build summary

| Target | Configuration | CUDA required | Main executable |
| --- | --- | --- | --- |
| GPU release | `Release` | Yes | `DualSPHysics6.0_<platform>` |
| CPU release | `ReleaseCPU` | No | `DualSPHysics6.0CPU_<platform>` |
| GPU debug | `Debug` | Yes | `DualSPHysics6.0_<platform>_debug` |
| CPU debug | `DebugCPU` | No | `DualSPHysics6.0CPU_<platform>_debug` |

Full commands and platform notes are in [BUILD.md](BUILD.md).

## Case configuration references

The XML templates are the closest local reference for the parser-supported input structure. Start with [GenCase_CaseTemplate.xml](doc/xml_format/GenCase_CaseTemplate.xml), then add only the feature sections required by the case.

| Feature | Local reference |
| --- | --- |
| Solver parameters, floating-body algorithm and mDBC | [_FmtXML__Parameters.xml](doc/xml_format/_FmtXML__Parameters.xml), [_FmtXML_MixBoundary.xml](doc/xml_format/_FmtXML_MixBoundary.xml) |
| Wave generation, AWAS, multi-layer pistons and relaxation zones | [_FmtXML_WavePaddles.xml](doc/xml_format/_FmtXML_WavePaddles.xml), [_FmtXML_WavePaddlesAwas.xml](doc/xml_format/_FmtXML_WavePaddlesAwas.xml), [_FmtXML_MLPistons.xml](doc/xml_format/_FmtXML_MLPistons.xml), [_FmtXML_RelaxationZones.xml](doc/xml_format/_FmtXML_RelaxationZones.xml) |
| Inlet/outlet and mesh-based inlet data | [_FmtXML_InOut.xml](doc/xml_format/_FmtXML_InOut.xml), [_FmtXML_InOutMesh.xml](doc/xml_format/_FmtXML_InOutMesh.xml) |
| Variable resolution and flexible structures | [_FmtXML__VRes.xml](doc/xml_format/_FmtXML__VRes.xml), [_FmtXML_FlexibleStructure.xml](doc/xml_format/_FmtXML_FlexibleStructure.xml) |
| Chrono rigid bodies and Chrono FEA | [_FmtXML_Chrono.xml](doc/xml_format/_FmtXML_Chrono.xml), [_FmtXML_ChronoFEA.xml](doc/xml_format/_FmtXML_ChronoFEA.xml) |
| MoorDynPlus moorings | [_FmtXML_MoorDynPlus.xml](doc/xml_format/_FmtXML_MoorDynPlus.xml) |
| Output, gauges, damping, shifting and initialization | [_FmtXML_OutputParts.xml](doc/xml_format/_FmtXML_OutputParts.xml), [_FmtXML_Gauges.xml](doc/xml_format/_FmtXML_Gauges.xml), [_FmtXML_Damping.xml](doc/xml_format/_FmtXML_Damping.xml), [_FmtXML_Shifting.xml](doc/xml_format/_FmtXML_Shifting.xml), [_FmtXML_Initialize.xml](doc/xml_format/_FmtXML_Initialize.xml) |

## Documentation and support

The Markdown documents below are the canonical repository sources.

- [BUILD.md](BUILD.md) - build requirements, options and commands.
- [PACKAGE_FILES.md](PACKAGE_FILES.md) - full-package and source-repository file layout.
- [CHANGELOG.md](CHANGELOG.md) - latest development changelog.
- [RELEASE_NOTES.md](RELEASE_NOTES.md) - historical package release notes.
- [CONTRIBUTING.md](CONTRIBUTING.md) - contribution expectations for external and internal developers.
- [GitHub Discussions](https://github.com/DualSPHysics/DualSPHysics/discussions) - questions and community discussions.
- [Documentation](https://dualsphysics.github.io/docs/) - online documentation.
- [Project website](https://dual.sphysics.org/).
- [Developers and contributors](https://dual.sphysics.org/developers/).

## Citation

Please cite DualSPHysics when publishing results produced with the code. Use the reference papers below for the solver, and add the capability-specific references that match the features used in the simulation.

### Reference papers

- J. M. Domínguez, G. Fourtakas, C. Altomare, R. B. Canelas, A. Tafuni, O. García-Feal, I. Martínez-Estévez, A. Mokos, R. Vacondio, A. J. C. Crespo, B. D. Rogers, P. K. Stansby and M. Gómez-Gesteira (2022). *DualSPHysics: from fluid dynamics to multiphysics problems*. Computational Particle Mechanics, 9(5), 867-895. [doi:10.1007/s40571-021-00404-2](https://doi.org/10.1007/s40571-021-00404-2).
- A. J. C. Crespo, J. M. Domínguez, B. D. Rogers, M. Gómez-Gesteira, S. Longshaw, R. Canelas, R. Vacondio, A. Barreiro and O. García-Feal (2015). *DualSPHysics: Open-source parallel CFD solver based on Smoothed Particle Hydrodynamics (SPH)*. Computer Physics Communications, 187, 204-216. https://doi.org/10.1016/j.cpc.2014.10.004

### Capability-specific references

| Capability | Reference |
| --- | --- |
| Multi-GPU implementation | Domínguez et al. (2013), https://doi.org/10.1016/j.cpc.2013.03.008 |
| Optimized CPU multi-core and GPU implementation | Domínguez et al. (2013), https://doi.org/10.1016/j.cpc.2012.10.015 |
| Dynamic Boundary Conditions (DBC) | Crespo et al. (2007), https://doi.org/10.3970/cmc.2007.005.173 |
| Modified Dynamic Boundary Conditions (mDBC) | English et al. (2021), https://doi.org/10.1007/s40571-021-00403-3 |
| Improved mDBC slip modes | English et al. (2025), https://doi.org/10.1016/j.compfluid.2025.106870 |
| Density diffusion term, Molteni formulation | Molteni and Colagrossi (2009), https://doi.org/10.1016/j.cpc.2008.12.004 |
| Density diffusion term, Fourtakas formulation | Fourtakas et al. (2019), https://doi.org/10.1016/j.compfluid.2019.06.009 |
| Divergence cleaning correction | Fourtakas et al. (2025), https://doi.org/10.1016/j.compfluid.2025.106638 |
| Artificial viscosity and cubic spline kernel | Monaghan (1992), https://doi.org/10.1146/annurev.aa.30.090192.002551 |
| Laminar viscosity with SPS turbulence | Dalrymple and Rogers (2006), https://doi.org/10.1016/j.coastaleng.2005.10.004 |
| Boundary viscosity coefficient | Barreiro et al. (2014), https://doi.org/10.1371/journal.pone.0111031 |
| Quintic Wendland kernel | Wendland (1995), https://doi.org/10.1007/BF02123482 |
| Verlet time integration | Verlet (1967), https://doi.org/10.1103/PhysRev.159.98 |
| Symplectic time integration | Leimkhuler (1996), https://doi.org/10.1007/978-3-319-16375-8_1 |
| Periodic open boundaries | Gómez-Gesteira et al. (2012), https://doi.org/10.1016/j.cageo.2012.02.029 |
| Inlet/outlet with interpolated mesh data | Ruffini et al. (2023), https://doi.org/10.1016/j.oceaneng.2022.113400 |
| Inflow-outflow boundary conditions | Tafuni et al. (2018), https://doi.org/10.1016/j.cma.2018.08.004 |
| Floating objects | Canelas et al. (2015), https://doi.org/10.1002/fld.4031 |
| SPH-DCDEM coupling | Canelas et al. (2017), https://doi.org/10.1061/(ASCE)HY.1943-7900.0001331 |
| Project Chrono coupling | Martínez-Estévez et al. (2023), https://doi.org/10.1016/j.cpc.2022.108581 |
| SPH-FEA coupling for FSI | Martínez-Estévez et al. (2023), https://doi.org/10.1016/j.cma.2023.115989 |
| MoorDynPlus coupling | Martínez-Estévez et al. (2026), https://doi.org/10.1016/j.joes.2025.12.001 |
| Shifting algorithm | Lind et al. (2012), https://doi.org/10.1016/j.jcp.2011.10.027 |
| External imposed forces | Longshaw and Rogers (2015), https://doi.org/10.1016/j.advengsoft.2015.01.008 |
| Flexible fluid-structure interaction | O'Connor and Rogers (2021), https://doi.org/10.1016/j.jfluidstructs.2021.103312 |
| Long-crested wave generation, AWAS and damping | Altomare et al. (2017), https://doi.org/10.1016/j.coastaleng.2017.06.004 |
| Solitary wave generation | Domínguez et al. (2019), https://doi.org/10.1080/21664250.2018.1560682 |
| Focused waves | Whittaker et al. (2017), https://doi.org/10.1016/j.coastaleng.2016.12.001 |
| Multi-layer piston wave generation | Altomare et al. (2015), https://doi.org/10.1142/S0578563415500242 |
| Relaxation-zone wave generation | Altomare et al. (2018), https://doi.org/10.1016/j.apor.2018.09.013 |
| Wave generation and absorption using open boundaries | Verbrugghe et al. (2019), https://doi.org/10.1016/j.cpc.2019.02.003 |

Additional publications are listed on the [project references page](https://dual.sphysics.org/references/).

## Contributing and license

Contributions are welcome when they are coordinated with the maintainers and documented with the corresponding code, XML and example updates. Read [CONTRIBUTING.md](CONTRIBUTING.md) before proposing changes.

DualSPHysics is distributed under the [GNU Lesser General Public License v2.1](LICENSE).
