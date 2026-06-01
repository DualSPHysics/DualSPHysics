# MoorDynPlus Building Guide

Quick build instructions for Linux and Windows.

## Prerequisites

### Linux
```bash
sudo apt-get install build-essential cmake
```

### Windows
1. Install [CMake](https://cmake.org/download/)
2. Install Visual Studio 2022 Community (select Desktop development with C++)

## Build Standalone Executable

### Linux
```bash
cd src/source/Source_DSphMoorDynPlus
mkdir -p build && cd build
cmake .. -DMOORDYNPLUS_BUILD_EXECUTABLE=ON -DCMAKE_BUILD_TYPE=Release
cmake --build . --parallel 4
```

Output: `bin/linux/MoorDynPlus_linux64`

### Windows
```powershell
cd src\source\Source_DSphMoorDynPlus
mkdir build
cd build
cmake .. -G "Visual Studio 17 2022" -A x64 -DMOORDYNPLUS_BUILD_EXECUTABLE=ON
cmake --build . --config Release
```

Output: `bin\windows\MoorDynPlus_win64.exe`

## Build Library Only

Remove `-DMOORDYNPLUS_BUILD_EXECUTABLE=ON` from the cmake command above.

Linux output: `src/lib/linux_gcc/libdsphmoordynplus_64.a`  
Windows output: `src/lib/vs2022/LibDSphMoorDynPlus_x64_*.lib`

## Verify Build

### Linux
```bash
./bin/linux/MoorDynPlus_linux64 -fmt:test.xml
ls bin/linux/
```

### Windows
```powershell
.\bin\windows\MoorDynPlus_win64.exe -fmt:test.xml
dir bin\windows\
```

## Legacy Makefile (Linux only)

```bash
cd src/source/Source_DSphMoorDynPlus
make -f Makefile_MoorDynPlus USE_DSPH=NO BUILD_EXECUTABLE=YES -j4
```

## Common Issues

**CMake not found**  
- Install: https://cmake.org/download/

**Compiler not found (Linux)**  
```bash
sudo apt-get install build-essential
```

**Build fails**  
```bash
rm -rf build              # Linux
rmdir /s build            # Windows
# Then repeat build steps
```

## References

- [README.md](README.md) — Usage and configuration
- [ChangeLog.txt](ChangeLog.txt) — Version history

