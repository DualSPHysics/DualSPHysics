cmake_minimum_required(VERSION 3.15)

project(LibDSphMoorDynPlus LANGUAGES C CXX)

option(MOORDYNPLUS_BUILD_EXECUTABLE "Build the standalone MoorDynPlus executable" OFF)

# Define build type defaults solo si no existe 
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release CACHE STRING "Choose the type of build." FORCE) 
endif() 
# Forzar uso de /MT o /MTd si estás en Visual Studio 
if(MSVC) 
  set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  set(CMAKE_CXX_FLAGS_RELEASE "${CMAKE_CXX_FLAGS_RELEASE} /MT") 
  set(CMAKE_CXX_FLAGS_DEBUG "${CMAKE_CXX_FLAGS_DEBUG} /MTd") 
endif() 

# --------------------------
# 1. Source files
# --------------------------
set(SRC DSphMoorDynPlus.cpp FunMoorDynPlus.cpp IBathymetryContact.cpp IBody.cpp IConnection.cpp IEnvironment.cpp IFloorGeo.cpp ILine.cpp IQSlines.cpp IOutput.cpp IWaves.cpp JBathymetryPos.cpp JTrianglesMesh.cpp Misc.cpp MoorDynPlus.cpp )
set(HEADER FunMoorDynPlus.h IApi.h IBathymetryContact.h IBody.h IConnection.h IEnvironment.h IFloorGeo.h ILine.h IQSlines.h IOutput.h IWaves.h JBathymetryPos.h JTrianglesMesh.h TypesMoorDynPlus.h Misc.h MoorDynPlus.h )
set(SRC_EXTRA kiss_fft.c)
set(HEADER_EXTRA _kiss_fft_guts.h kiss_fft.h kissfft.hh)
set(DSPH_SRC ../Functions.cpp ../FunGeo3d.cpp ../JBinaryData.cpp ../JDataArrays.cpp ../JException.cpp ../JLinearValue.cpp ../JLog2.cpp ../JObject.cpp ../JReadDatafile.cpp ../JSaveCsv2.cpp ../JSpVtkData.cpp ../JSpVtkShape.cpp ../JRangeFilter.cpp ../JXml.cpp ../tinystr.cpp ../tinyxml.cpp ../tinyxmlerror.cpp ../tinyxmlparser.cpp )
set(DSPH_HEADERS ../DualSphDef.h ../Functions.h ../FunGeo3d.h ../FunctionsMath.h ../JBinaryData.h ../JDataArrays.h ../JException.h ../JLinearValue.h ../JLinearValueDef.h ../JLog2.h ../JMatrix4.h ../JObject.h ../JReadDatafile.h ../JSaveCsv2.h ../JRangeFilter.h ../JSpVtkData.h ../JSpVtkShape.h ../JXml.h ../JXmlDef.h ../RunExceptionDef.h ../tinystr.h ../tinyxml.h )

# --------------------------
# 2. Folder organisation files
# --------------------------
source_group(source FILES ${SRC} ${HEADER} ${SRC_EXTRA} ${HEADER_EXTRA})
source_group(tools FILES ${DSPH_HEADERS} ${DSPH_SRC})
set(LibDSphMoorDynPlus_FILES ${SRC} ${HEADER} ${SRC_EXTRA} ${HEADER_EXTRA} ${DSPH_HEADERS} ${DSPH_SRC} )

# --------------------------
# 3. Include directories
# --------------------------
include_directories( ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/.. )

#--------------------------------------------------------------
# 4. Don't use C++11 ABI for compatibility between GCC v4.9 and >=5
#--------------------------------------------------------------
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU")
  message(STATUS "GCC version: ${CMAKE_CXX_COMPILER_VERSION}")
  set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -O3 -static -static-libgcc -DLINUX ")
  set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -static -static-libgcc -std=gnu++0x -DLINUX ")
  if(CMAKE_CXX_COMPILER_VERSION VERSION_GREATER 4.9.9) 
    set (CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -D_GLIBCXX_USE_CXX11_ABI=0 ")
    set (CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D_GLIBCXX_USE_CXX11_ABI=0 -static-libstdc++ ")
  endif()
endif()

#--------------------------------------------------------------
# 5. Linker flags
#--------------------------------------------------------------
set(LIBNAME LibDSphMoorDynPlus)
if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
  add_library(${LIBNAME} STATIC ${LibDSphMoorDynPlus_FILES})
  set_target_properties(${LIBNAME} PROPERTIES 
    ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/../../lib/linux_gcc"
    OUTPUT_NAME "dsphmoordynplus_64")
elseif(MSVC)
  add_library(${LIBNAME} STATIC ${LibDSphMoorDynPlus_FILES}) 
  foreach(CONFIG_TYPE Debug Release RelWithDebInfo MinSizeRel)
    string(TOUPPER "${CONFIG_TYPE}" CONFIG_TYPE_UPPER)
    set_target_properties(${LIBNAME} PROPERTIES 
      ARCHIVE_OUTPUT_DIRECTORY_${CONFIG_TYPE_UPPER} "${CMAKE_CURRENT_SOURCE_DIR}/../../lib/vs2022" 
      OUTPUT_NAME "${LIBNAME}_${CMAKE_VS_PLATFORM_NAME}_${CMAKE_VS_PLATFORM_TOOLSET}_$<CONFIG>"
    )
  endforeach() 
  foreach(CPP_FLAGS CMAKE_CXX_FLAGS CXX_FLAGS_MoorDynPlus) 
    if(${CPP_FLAGS} MATCHES "/MD")
      string(REGEX REPLACE "/MD" "/MT" ${CPP_FLAGS} "${${CPP_FLAGS}}")
    endif()
  endforeach(CPP_FLAGS)
endif()

if(MOORDYNPLUS_BUILD_EXECUTABLE)
  add_executable(MoorDynPlus main.cpp)
  target_compile_definitions(LibDSphMoorDynPlus PRIVATE DISABLE_DSPH)
  target_compile_definitions(MoorDynPlus PRIVATE BUILD_EXEC)
  target_include_directories(MoorDynPlus PRIVATE ${CMAKE_CURRENT_SOURCE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/..)
  target_link_libraries(MoorDynPlus PRIVATE ${LIBNAME})
  if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
    set(MOORDYNPLUS_PLATFORM linux)
    set(MOORDYNPLUS_OUTPUT_NAME_RELEASE MoorDynPlus_linux64)
    set(MOORDYNPLUS_OUTPUT_NAME_DEBUG MoorDynPlus_linux64_debug)
  elseif(MSVC)
    set(MOORDYNPLUS_PLATFORM windows)
    set(MOORDYNPLUS_OUTPUT_NAME_RELEASE MoorDynPlus_win64)
    set(MOORDYNPLUS_OUTPUT_NAME_DEBUG MoorDynPlus_win64_debug)
  endif()
  set_target_properties(MoorDynPlus PROPERTIES
    OUTPUT_NAME ${MOORDYNPLUS_OUTPUT_NAME_RELEASE}
    OUTPUT_NAME_RELEASE ${MOORDYNPLUS_OUTPUT_NAME_RELEASE}
    OUTPUT_NAME_RELWITHDEBINFO ${MOORDYNPLUS_OUTPUT_NAME_RELEASE}
    OUTPUT_NAME_MINSIZEREL ${MOORDYNPLUS_OUTPUT_NAME_RELEASE}
    OUTPUT_NAME_DEBUG ${MOORDYNPLUS_OUTPUT_NAME_DEBUG}
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/../../../bin/${MOORDYNPLUS_PLATFORM}")
  foreach(CONFIG_TYPE Debug Release RelWithDebInfo MinSizeRel)
    string(TOUPPER "${CONFIG_TYPE}" CONFIG_TYPE_UPPER)
    set_target_properties(MoorDynPlus PROPERTIES
      RUNTIME_OUTPUT_DIRECTORY_${CONFIG_TYPE_UPPER} "${CMAKE_CURRENT_SOURCE_DIR}/../../../bin/${MOORDYNPLUS_PLATFORM}")
  endforeach()
endif()
