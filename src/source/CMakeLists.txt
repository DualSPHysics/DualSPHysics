#==================================================================
# DualSPHysics GPU/CPU v6.0.13 18-05-2026
#==================================================================

cmake_minimum_required(VERSION 3.18)

PROJECT(DualSPHysics LANGUAGES C CXX)

if(MSVC)
  # Force static runtime library (/MT or /MTd) to match manual VS project settings and prevent RuntimeLibrary mismatch errors
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<OR:$<CONFIG:Debug>,$<CONFIG:DebugCPU>>:Debug>")
endif()

#------------------------------------------------------------------
# Coupling options
#------------------------------------------------------------------
option(ENABLE_CHRONO "Enable the Chrono Engine library" ON)
option(ENABLE_WAVEGEN "Enable the WaveGen library" ON)
option(ENABLE_MOORDYNPLUS "Enable the MoorDynPlus library" ON)
option(ENABLE_CUDA "Enable the use of CUDA for compilation" ON)

#------------------------------------------------------------------
# Source files
#------------------------------------------------------------------

# CPU Objects
set(OBJXML JXml.cpp tinystr.cpp tinyxml.cpp tinyxmlerror.cpp tinyxmlparser.cpp)
set(OBJSPHMOTION JMotion.cpp JMotionData.cpp JMotionList.cpp JMotionMov.cpp JMotionObj.cpp JMotionPos.cpp JDsMotion.cpp)
set(OBCOMMON Functions.cpp FunGeo3d.cpp FunSphKernelsCfg.cpp JAppInfo.cpp JBinaryData.cpp JCfgRunBase.cpp JDataArrays.cpp JException.cpp JLinearValue.cpp JLog2.cpp JObject.cpp JOutputCsv.cpp JRadixSort.cpp JRangeFilter.cpp JReadCsv.cpp JReadDatafile.cpp JSaveCsv2.cpp JSpVtkData.cpp JSpVtkShape.cpp JTimeControl.cpp randomc.cpp)
set(OBCOMMONDSPH JDsphConfig.cpp JDsPips.cpp JPartDataBi4.cpp JPartDataHead.cpp JDsPartFloatSave.cpp JDsPartMotionSave.cpp JPartFloatInfoBi4.cpp JPartMotRefBi4Save.cpp JPartOutBi4Save.cpp JCaseCtes.cpp JCaseEParms.cpp JCaseParts.cpp JCaseProperties.cpp)
set(OBSPH JArraysCpu.cpp JCellDivCpu.cpp JDebugSphCpu.cpp JSphCfgRun.cpp JComputeMotionRef.cpp JDsDcell.cpp JDsDamping.cpp JDsRestartLoad.cpp JDsRestartSave.cpp JDsGaugeItem.cpp JDsGaugeSystem.cpp JDsPartsOut.cpp JDsSaveDt.cpp JSphShifting.cpp JSphShiftingAdv.cpp JSph.cpp JDsAccInput.cpp JSphCpu.cpp JSphCpu_mdbc.cpp JSphCpu_preloop.cpp JDsInitialize.cpp JDsMixBound.cpp JSphMk.cpp JDsOutputParts.cpp JDsPartsInit.cpp JDsFixedDt.cpp JDsViscoInput.cpp JDsOutputTime.cpp JDsTimers.cpp JWaveSpectrumGpu.cpp main.cpp)
set(OBSPHSINGLE JCellDivCpuSingle.cpp JPartsLoad4.cpp JSphCpuSingle.cpp)

# GPU Objects
set(OBCOMMONGPU FunctionsCuda.cpp JObjectGpu.cpp)
set(OBSPHGPU JArraysGpu.cpp JDebugSphGpu.cpp JCellDivGpu.cpp JSphGpu.cpp JDsGpuInfo.cpp)
set(OBSPHSINGLEGPU JCellDivGpuSingle.cpp JSphGpuSingle.cpp)
set(OBCUDA JCellDivGpu_ker.cu JCellDivGpuSingle_ker.cu JDsPips_ker.cu JDsGauge_ker.cu JReduSum_ker.cu JSphShifting_ker.cu JDsAccInput_ker.cu JSphGpu_ker.cu JSphGpuSimple_ker.cu JWaveOrder2_ker.cu)
set(OBCUDAFEA JChronoObjectsFEA_ker.cu)
set(OBVRESGPU JSphGpuSingle_VRes.cpp)
set(OBWAVERZGPU JMLPistonsGpu.cpp JRelaxZonesGpu.cpp)
set(OBINOUTGPU JSphGpuSingle_InOut.cpp)

# Other Objects
set(OBWAVERZCUDA JRelaxZone_ker.cu)
set(OBCHRONO JChronoGeoObj.cpp JChronoObjects.cpp)
set(OBCHRONOFEA JChronoObjectsFEA.cpp JBeamPoints.cpp)
set(OBMOORDYNPLUS JDsMooredFloatings.cpp JDsFtForcePoints.cpp)
set(OBINOUT JSphCpu_InOut.cpp JSphCpuSingle_InOut.cpp JSphInOut.cpp JSphInOutZone.cpp JSphInOutGridData.cpp JSphInOutPoints.cpp JSphInOutVel.cpp JSphInOutVelAwas.cpp JSphInOutZsurf.cpp JSimpleNeigs.cpp)
set(OBMESH JMeshData.cpp JMeshTDatas.cpp JMeshTDatasLoad.cpp JMeshTDatasSave.cpp JMeshTDatasDsVel.cpp JMeshTDatasXml.cpp)
set(OBVRES JSphVRes.cpp JSphVResZone.cpp JSphCpuSingle_VRes.cpp JSphCpu_VRes.cpp JCaseVRes.cpp JVResDataLimits.cpp JDsVresData.cpp JBoxDef.cpp)
set(OBFLEXSTRUC JSphFlexStruc.cpp JSphCpu_flexstruc.cpp)
set(OBWAVEGEN)
if(ENABLE_WAVEGEN)
  set(OBWAVEGEN
    Source_JWaveGen/JWaveAwasZsurf.cpp Source_JWaveGen/JWaveDiscretise.cpp Source_JWaveGen/JWaveFile.cpp Source_JWaveGen/JWaveGen.cpp Source_JWaveGen/JWavePaddle.cpp
    Source_JWaveGen/JWavePaddleFoc.cpp Source_JWaveGen/JWavePaddleReg.cpp Source_JWaveGen/JWavePaddleSpe.cpp Source_JWaveGen/JWavePaddleSol.cpp Source_JWaveGen/JWavePaddles.cpp
    Source_JWaveGen/JWaveRegular.cpp Source_JWaveGen/JWaveSpectrum.cpp Source_JWaveGen/JWaveSpeFocused.cpp
    Source_JWaveGen/JMLPiston1D.cpp Source_JWaveGen/JMLPiston2D.cpp Source_JWaveGen/JMLPistonData.cpp Source_JWaveGen/JMLPistonDataXYZ.cpp Source_JWaveGen/JMLPistonDataZsurf.cpp Source_JWaveGen/JMLPistons.cpp
    Source_JWaveGen/JRelaxZone.cpp Source_JWaveGen/JRelaxZoneDrift.cpp Source_JWaveGen/JRelaxZoneExternal.cpp Source_JWaveGen/JRelaxZoneGridVel.cpp Source_JWaveGen/JRelaxZones.cpp Source_JWaveGen/JRelaxZoneUniform.cpp)
endif()

if(CMAKE_CONFIGURATION_TYPES)
  if(ENABLE_CUDA)
    set(CMAKE_CONFIGURATION_TYPES Release Debug ReleaseCPU DebugCPU CACHE STRING "Build configurations" FORCE)
  else()
    set(CMAKE_CONFIGURATION_TYPES ReleaseCPU DebugCPU CACHE STRING "Build configurations" FORCE)
  endif()
  foreach(LANG C CXX)
    set(CMAKE_${LANG}_FLAGS_RELEASECPU "${CMAKE_${LANG}_FLAGS_RELEASE}" CACHE STRING "Flags for ReleaseCPU" FORCE)
    set(CMAKE_${LANG}_FLAGS_DEBUGCPU   "${CMAKE_${LANG}_FLAGS_DEBUG}"   CACHE STRING "Flags for DebugCPU" FORCE)
  endforeach()
  set(CMAKE_EXE_LINKER_FLAGS_RELEASECPU "${CMAKE_EXE_LINKER_FLAGS_RELEASE}" CACHE STRING "Linker flags for ReleaseCPU" FORCE)
  set(CMAKE_EXE_LINKER_FLAGS_DEBUGCPU   "${CMAKE_EXE_LINKER_FLAGS_DEBUG}"   CACHE STRING "Linker flags for DebugCPU" FORCE)
endif()

#------------------------------------------------------------------
# CUDA
#------------------------------------------------------------------
set(DSPH_USE_CUDA OFF)
if(ENABLE_CUDA)
  include(CheckLanguage)
  if(MSVC)
    set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -allow-unsupported-compiler" CACHE STRING "CUDA flags" FORCE)
  endif()
  check_language(CUDA)
  if(CMAKE_CUDA_COMPILER)
    enable_language(CUDA)
    find_package(CUDAToolkit QUIET)
    set(DSPH_USE_CUDA ON)
    set(CMAKE_CUDA_RUNTIME_LIBRARY None)
    if(CMAKE_CONFIGURATION_TYPES)
      set(CMAKE_CUDA_FLAGS_RELEASECPU "${CMAKE_CUDA_FLAGS_RELEASE}" CACHE STRING "CUDA flags for ReleaseCPU" FORCE)
      set(CMAKE_CUDA_FLAGS_DEBUGCPU   "${CMAKE_CUDA_FLAGS_DEBUG}"   CACHE STRING "CUDA flags for DebugCPU" FORCE)
    endif()
    if(NOT CMAKE_CUDA_ARCHITECTURES)
      if(CMAKE_CUDA_COMPILER_VERSION VERSION_LESS "7.5")
        message("Using CUDA version <7.5")
        set(CMAKE_CUDA_ARCHITECTURES 20 CACHE STRING "CUDA architectures")
      elseif(CMAKE_CUDA_COMPILER_VERSION VERSION_LESS "9.1")
        message("Using CUDA version >=7.5 and <9.1")
        set(CMAKE_CUDA_ARCHITECTURES 20 30 35 37 50 52 CACHE STRING "CUDA architectures")
      elseif(CMAKE_CUDA_COMPILER_VERSION VERSION_LESS "11.0")
        message("Using CUDA version >=9.1 and <11.0")
        set(CMAKE_CUDA_ARCHITECTURES 30 35 50 52 61 70 CACHE STRING "CUDA architectures")
      elseif(CMAKE_CUDA_COMPILER_VERSION VERSION_LESS "12.0")
        message("Using CUDA version >=11.0 and <12.0")
        set(CMAKE_CUDA_ARCHITECTURES 35 50 52 61 70 75 80 CACHE STRING "CUDA architectures")
      else()
        message("Using CUDA version >=12.0")
        set(CMAKE_CUDA_ARCHITECTURES 61 70 75 80 86 89 90 CACHE STRING "CUDA architectures")
      endif()
    endif()
  else()
    message(FATAL_ERROR "ENABLE_CUDA is ON, but no CUDA compiler was found. Disable ENABLE_CUDA or install/configure CUDA.")
  endif()
endif(ENABLE_CUDA)

include_directories(${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/Source_JWaveGen)

#------------------------------------------------------------------
# Static libraries linker path
#------------------------------------------------------------------
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  set(PLATFORM "linux")
  message("Using libraries for gcc")
  LINK_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/../lib/linux_gcc)
elseif(MSVC)
  message("Windows version")
  set(PLATFORM "windows")
  #if(MSVC_VERSION VERSION_EQUAL 1900)
    LINK_DIRECTORIES(${CMAKE_CURRENT_SOURCE_DIR}/../lib/vs2022)
  #endif()
endif()

#------------------------------------------------------------------
# Compile MoorDynPlus library using existing Makefile
#------------------------------------------------------------------
# include(ExternalProject)
# if(ENABLE_MOORDYNPLUS)
  # if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  #   ExternalProject_Add(LibDSphMoorDynPlus
  #     SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/Source_DSphMoorDynPlus
  #     CONFIGURE_COMMAND ""
  #     BUILD_COMMAND make -f ${CMAKE_CURRENT_SOURCE_DIR}/Source_DSphMoorDynPlus/Makefile_MoorDynPlus
  #     BUILD_IN_SOURCE 1
  #     INSTALL_COMMAND /bin/sh -c "rm -rf ${CMAKE_CURRENT_SOURCE_DIR}/*.o ${CMAKE_CURRENT_SOURCE_DIR}/Source_DSphMoorDynPlus/*.o"
  #     BUILD_BYPRODUCTS ${CMAKE_CURRENT_SOURCE_DIR}/../lib/linux_gcc/libdsphmoordynplus_64.a
  #   )
  # endif()
# endif(ENABLE_MOORDYNPLUS)
#------------------------------------------------------------------
# Compile MoorDynPlus library using existing CMake
#------------------------------------------------------------------
if(ENABLE_MOORDYNPLUS)
  set(MOORDYNPLUS_SOURCE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/Source_DSphMoorDynPlus)
  set(MOORDYNPLUS_BINARY_DIR ${CMAKE_CURRENT_BINARY_DIR}/Build_DSphMoorDynPlus)
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
      message(STATUS "Building MoorDynPlus using CMake (GNU)")
      add_subdirectory(${MOORDYNPLUS_SOURCE_DIR} ${MOORDYNPLUS_BINARY_DIR})
  elseif(MSVC)
      message(STATUS "Building MoorDynPlus using CMake (MSVC)")
      add_subdirectory(${MOORDYNPLUS_SOURCE_DIR} ${MOORDYNPLUS_BINARY_DIR})
  endif()
endif(ENABLE_MOORDYNPLUS)

#--------------------------------------------
# OpenMP flags
#---------------------------------------------
find_package(OpenMP)

if (OPENMP_FOUND)
  set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
  set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
endif()

#------------------------------------------------------------------
# Binaries
#------------------------------------------------------------------
set (CMAKE_RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../../bin/${PLATFORM}) # Generic output directory
set (CMAKE_RUNTIME_OUTPUT_DIRECTORY_RELEASE ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})         # Release output directory
set (CMAKE_RUNTIME_OUTPUT_DIRECTORY_DEBUG ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})           # Debug output directory
set (CMAKE_RUNTIME_OUTPUT_DIRECTORY_RELEASECPU ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})      # ReleaseCPU output directory
set (CMAKE_RUNTIME_OUTPUT_DIRECTORY_DEBUGCPU ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})        # DebugCPU output directory

set(DSPH_EXEC_BASENAME DualSPHysics6.0)
set(DSPH_TARGET_NAME DualSPHysics)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  set(DSPH_PLATFORM_SUFFIX linux64)
elseif(MSVC)
  set(DSPH_PLATFORM_SUFFIX win64)
endif()
set(DSPH_CPU_OUTPUT_NAME_RELEASE ${DSPH_EXEC_BASENAME}CPU_${DSPH_PLATFORM_SUFFIX})
set(DSPH_CPU_OUTPUT_NAME_DEBUG ${DSPH_EXEC_BASENAME}CPU_${DSPH_PLATFORM_SUFFIX}_debug)
set(DSPH_GPU_OUTPUT_NAME_RELEASE ${DSPH_EXEC_BASENAME}_${DSPH_PLATFORM_SUFFIX})
set(DSPH_GPU_OUTPUT_NAME_DEBUG ${DSPH_EXEC_BASENAME}_${DSPH_PLATFORM_SUFFIX}_debug)

set(DSPH_CPU_SOURCES ${OBJXML} ${OBJSPHMOTION} ${OBCOMMON} ${OBCOMMONDSPH} ${OBSPH} ${OBSPHSINGLE} ${OBWAVEGEN} ${OBWAVERZ} ${OBWAVERZGPU} ${OBCHRONO} ${OBCHRONOFEA} ${OBMOORDYNPLUS} ${OBINOUT} ${OBMESH} ${OBVRES} ${OBFLEXSTRUC})
set(DSPH_GPU_ONLY_SOURCES ${OBCOMMONGPU} ${OBSPHGPU} ${OBSPHSINGLEGPU} ${OBCUDA} ${OBCUDAFEA} ${OBWAVERZCUDA} ${OBINOUTGPU} ${OBVRESGPU})
add_executable(${DSPH_TARGET_NAME} ${DSPH_CPU_SOURCES})

if(DSPH_USE_CUDA)
  foreach(DSPH_GPU_SOURCE IN LISTS DSPH_GPU_ONLY_SOURCES)
    target_sources(${DSPH_TARGET_NAME} PRIVATE
      "$<$<OR:$<CONFIG:Release>,$<CONFIG:Debug>>:${DSPH_GPU_SOURCE}>")
  endforeach()
endif()

set_target_properties(${DSPH_TARGET_NAME} PROPERTIES
  OUTPUT_NAME_RELEASE ${DSPH_GPU_OUTPUT_NAME_RELEASE}
  OUTPUT_NAME_DEBUG ${DSPH_GPU_OUTPUT_NAME_DEBUG}
  OUTPUT_NAME_RELEASECPU ${DSPH_CPU_OUTPUT_NAME_RELEASE}
  OUTPUT_NAME_DEBUGCPU ${DSPH_CPU_OUTPUT_NAME_DEBUG})

if(DSPH_USE_CUDA)
  set_target_properties(${DSPH_TARGET_NAME} PROPERTIES CUDA_RUNTIME_LIBRARY None)
  target_include_directories(${DSPH_TARGET_NAME} PRIVATE ${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES})
  target_compile_options(${DSPH_TARGET_NAME} PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:-use_fast_math>
    $<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<CXX_COMPILER_ID:MSVC>>:-Xcompiler=/wd4267>
    $<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<CXX_COMPILER_ID:MSVC>>:-Xcompiler=/bigobj>
    $<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<VERSION_GREATER_EQUAL:${CMAKE_CUDA_COMPILER_VERSION},12.0>>:-Wno-deprecated-gpu-targets>
    $<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<VERSION_GREATER_EQUAL:${CMAKE_CUDA_COMPILER_VERSION},12.0>>:-DCUB_IGNORE_DEPRECATED_CPP_DIALECT>
    $<$<AND:$<COMPILE_LANGUAGE:CUDA>,$<VERSION_GREATER_EQUAL:${CMAKE_CUDA_COMPILER_VERSION},12.0>>:-DTHRUST_IGNORE_DEPRECATED_CPP_DIALECT>)
  if(CUDAToolkit_FOUND)
    target_link_libraries(${DSPH_TARGET_NAME} PRIVATE $<$<OR:$<CONFIG:Release>,$<CONFIG:Debug>>:CUDA::cudart_static>)
  endif()
endif()

if(ENABLE_MOORDYNPLUS)
  add_dependencies(${DSPH_TARGET_NAME} LibDSphMoorDynPlus)
endif()
install(TARGETS ${DSPH_TARGET_NAME} DESTINATION ${CMAKE_RUNTIME_OUTPUT_DIRECTORY})

foreach(OUTPUTCONFIG ${CMAKE_CONFIGURATION_TYPES} )
  string(TOUPPER ${OUTPUTCONFIG} OUTPUTCONFIG )
  set(CMAKE_RUNTIME_OUTPUT_DIRECTORY_${OUTPUTCONFIG} ${CMAKE_RUNTIME_OUTPUT_DIRECTORY} )
endforeach(OUTPUTCONFIG CMAKE_CONFIGURATION_TYPES )

#------------------------------------------------------------------
# General linker flags
#------------------------------------------------------------------
set(LINKER_FLAGS "")

#------------------------------------------------------------------
# Coupled libraries
#------------------------------------------------------------------
# Chrono Engine
if(ENABLE_CHRONO)
  message(STATUS "Using Chrono_core Module")
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(LINKER_FLAGS ${LINKER_FLAGS} Chrono_core dsphchrono)
  elseif(MSVC) 
    set(LINKER_FLAGS ${LINKER_FLAGS} dsphchrono)
  endif()
else()
  set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -DDISABLE_CHRONO")
  set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDISABLE_CHRONO")
endif(ENABLE_CHRONO)

# WaveGen
if(ENABLE_WAVEGEN)
  message(STATUS "Using WaveGen module")
else()
  set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -DDISABLE_WAVEGEN")
  set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDISABLE_WAVEGEN")
endif(ENABLE_WAVEGEN)

# MoorDynPlus
if(ENABLE_MOORDYNPLUS)
  message(STATUS "Using MoorDynPlus module")
  set(LINKER_FLAGS ${LINKER_FLAGS} LibDSphMoorDynPlus)
else()
  set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -DDISABLE_MOORDYNPLUS")
  set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -DDISABLE_MOORDYNPLUS")
endif(ENABLE_MOORDYNPLUS)



#------------------------------------------------------------------
# Linker flags
#------------------------------------------------------------------
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  target_link_libraries(${DSPH_TARGET_NAME} PRIVATE ${LINKER_FLAGS})
  target_compile_definitions(${DSPH_TARGET_NAME} PRIVATE _WITHMR)
  target_compile_options(${DSPH_TARGET_NAME} PRIVATE
    $<$<COMPILE_LANGUAGE:C>:-O3>
    $<$<COMPILE_LANGUAGE:C>:-fPIC>
    $<$<COMPILE_LANGUAGE:CXX>:-O3>
    $<$<COMPILE_LANGUAGE:CXX>:-fPIC>
    $<$<COMPILE_LANGUAGE:CXX>:-std=c++11>
    $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=-fPIC>)
  if(DSPH_USE_CUDA)
    target_compile_definitions(${DSPH_TARGET_NAME} PRIVATE $<$<OR:$<CONFIG:Release>,$<CONFIG:Debug>>:_WITHGPU>)
  endif(DSPH_USE_CUDA)
  
elseif(MSVC)
  # MSVC 2022
  set_target_properties(${DSPH_TARGET_NAME} PROPERTIES COMPILE_FLAGS "/D _WITHMR")
  target_link_libraries(${DSPH_TARGET_NAME} PRIVATE ${LINKER_FLAGS})
  if(DSPH_USE_CUDA)
    target_compile_definitions(${DSPH_TARGET_NAME} PRIVATE $<$<OR:$<CONFIG:Release>,$<CONFIG:Debug>>:_WITHGPU>)
  endif(DSPH_USE_CUDA)
  
  foreach(CPP_FLAGS CMAKE_CXX_FLAGS CMAKE_CXX_FLAGS_DEBUG CMAKE_CXX_FLAGS_RELEASE CMAKE_CXX_FLAGS_MINSIZEREL CMAKE_CXX_FLAGS_RELWITHDEBINFO)
    if(${CPP_FLAGS} MATCHES "/MD")
      string(REGEX REPLACE "/MD" "/MT" ${CPP_FLAGS} "${${CPP_FLAGS}}")
    endif(${CPP_FLAGS} MATCHES "/MD")
  endforeach(CPP_FLAGS)
endif()
