# Building DualSPHysics

This guide describes how to build the DualSPHysics solver from this repository. The source project is in [src/source](src/source); generated executables are written to `bin/windows` or `bin/linux`.

Ready-to-run packages with GenCase, launch scripts, post-processing tools, manuals and examples are available from the [DualSPHysics downloads page](https://dual.sphysics.org/downloads/).

## Build modes

| Mode | Purpose | CUDA required | Output name |
| --- | --- | --- | --- |
| `Release` | Optimized GPU solver | Yes | `DualSPHysics6.0_<platform>` |
| `ReleaseCPU` | Optimized CPU/OpenMP solver | No | `DualSPHysics6.0CPU_<platform>` |
| `Debug` | GPU solver with debug information | Yes | `DualSPHysics6.0_<platform>_debug` |
| `DebugCPU` | CPU/OpenMP solver with debug information | No | `DualSPHysics6.0CPU_<platform>_debug` |

Use `ReleaseCPU` or `DebugCPU` on systems without CUDA.

## Requirements

### Windows

- Visual Studio 2022 with the **Desktop development with C++** workload and x64 tools.
- CMake 3.18 or newer when using the CMake route.
- NVIDIA CUDA Toolkit for `Release` and `Debug` builds.
- Chrono runtime/link libraries when `ENABLE_CHRONO=ON`. This checkout expects the Windows libraries under `src/lib/vs2022` and runtime DLLs in `bin/windows`.

The Visual Studio project currently refers to `CUDA_PATH_V12_8`. If another compatible CUDA version is installed, update the project property or provide the matching environment variable.

### Linux

- GCC/G++ with OpenMP support.
- CMake 3.18 or newer for the CMake route, or GNU Make for the Makefile route.
- NVIDIA CUDA Toolkit for GPU builds.
- Chrono libraries when `ENABLE_CHRONO=ON`. This checkout expects Linux libraries under `src/lib/linux_gcc` or `src/lib/linux_gcc7`, depending on the selected Makefile/CMake path.

## Optional modules

CMake exposes these project options:

| Option | Default | Effect |
| --- | --- | --- |
| `ENABLE_CUDA` | `ON` | Enables CUDA language support and GPU configurations. Set to `OFF` for CPU-only builds. |
| `ENABLE_CHRONO` | `ON` | Enables Project Chrono coupling, including rigid-body and FEA integration paths. |
| `ENABLE_WAVEGEN` | `ON` | Builds WaveGen, wave paddles, multi-layer pistons and relaxation-zone support. |
| `ENABLE_MOORDYNPLUS` | `ON` | Builds and links the MoorDynPlus coupling from `src/source/Source_DSphMoorDynPlus`. |

Disable modules that are not available on the target system:

```bash
cmake -S src/source -B build/linux-cpu -DCMAKE_BUILD_TYPE=ReleaseCPU -DENABLE_CUDA=OFF -DENABLE_CHRONO=OFF
```

For GNU Make builds, use the same module variables in `src/source/Makefile` or `src/source/Makefile_cpu`: `ENABLE_CHRONO=OFF`, `ENABLE_WAVEGEN=OFF` and `ENABLE_MOORDYNPLUS=OFF`.

## CMake route

CMake is the preferred build route for this branch. Configure from the repository root and keep build directories outside `src/source`.

### Windows GPU

Run from a Developer PowerShell for Visual Studio:

```powershell
cmake -S src/source -B build/windows-gpu -G "Visual Studio 17 2022" -A x64
cmake --build build/windows-gpu --config Release --parallel
```

### Windows CPU

```powershell
cmake -S src/source -B build/windows-cpu -G "Visual Studio 17 2022" -A x64 -DENABLE_CUDA=OFF
cmake --build build/windows-cpu --config ReleaseCPU --parallel
```

### Linux GPU

```bash
cmake -S src/source -B build/linux-gpu -DCMAKE_BUILD_TYPE=Release
cmake --build build/linux-gpu --parallel
```

### Linux CPU

```bash
cmake -S src/source -B build/linux-cpu -DCMAKE_BUILD_TYPE=ReleaseCPU -DENABLE_CUDA=OFF
cmake --build build/linux-cpu --parallel
```

When CUDA is not installed, always pass `-DENABLE_CUDA=OFF`; the default is `ON` and configuration stops if no CUDA compiler is found.

## CMake GUI on Windows

1. Open **CMake GUI**.
2. Set **Where is the source code** to `src/source`.
3. Set **Where to build the binaries** to an empty directory such as `build/windows-gpu` or `build/windows-cpu`.
4. Click **Configure**, choose **Visual Studio 17 2022** and platform **x64**.
5. For CPU-only builds, set `ENABLE_CUDA` to `OFF`.
6. Adjust `ENABLE_CHRONO`, `ENABLE_WAVEGEN` and `ENABLE_MOORDYNPLUS` only if the corresponding module or library is unavailable.
7. Click **Configure** until no new entries are pending, then click **Generate**.
8. Open the generated solution and build `Release` or `ReleaseCPU`.

## Visual Studio route

The maintained Visual Studio solutions are in [src/VS](src/VS):

| Solution | Intended configurations |
| --- | --- |
| `DualSPHysics6Re_vs2022.sln` | `Release`, `Debug`, `ReleaseCPU`, `DebugCPU` |
| `DualSPHysics6ReCpu_vs2022.sln` | CPU-focused solution with `ReleaseCPU` and `DebugCPU` |

### Visual Studio GUI

1. Open the required `.sln` file from `src/VS`.
2. Select platform `x64`.
3. Select `Release` for GPU or `ReleaseCPU` for CPU.
4. Build the solution.

### Visual Studio command line

```powershell
msbuild src/VS/DualSPHysics6Re_vs2022.sln /m /p:Configuration=Release /p:Platform=x64
```

Use `ReleaseCPU` instead of `Release` for a CPU build:

```powershell
msbuild src/VS/DualSPHysics6Re_vs2022.sln /m /p:Configuration=ReleaseCPU /p:Platform=x64
```

## GNU Make route

Use the Makefiles from `src/source` on Linux when CMake is not desired.

### GPU

```bash
cd src/source
make clean
make
```

Before building, review the CUDA selection in `Makefile`, especially `CUDAVER`, `DIRTOOLKIT` and the GPU `GENCODE` entries.

### CPU

```bash
cd src/source
make -f Makefile_cpu clean
make -f Makefile_cpu
```

Set `ENABLE_CHRONO=OFF`, `ENABLE_WAVEGEN=OFF` or `ENABLE_MOORDYNPLUS=OFF` in the Makefile, or pass them on the command line, when those modules should not be built or linked.

## Outputs

| Platform | Directory | Typical release executables |
| --- | --- | --- |
| Windows | `bin/windows` | `DualSPHysics6.0_win64.exe`, `DualSPHysics6.0CPU_win64.exe` |
| Linux | `bin/linux` | `DualSPHysics6.0_linux64`, `DualSPHysics6.0CPU_linux64` |

## Check the build

1. Confirm that the expected executable exists in the platform `bin` directory.
2. Run the executable with its version/help option, or use a small compatible example from the package or this checkout.
3. For coupled cases, verify that runtime libraries such as `Chrono_core`, `dsphchrono` and MoorDynPlus artifacts are reachable from the executable.

See [README.md](README.md) for the project overview and [CHANGELOG.md](CHANGELOG.md) for the current release changes.
