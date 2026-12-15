//HEAD_DSCODES
/*
<DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

This file is part of DualSPHysics. 

DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.

DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

You should have received a copy of the GNU Lesser General Public License along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JAppBuildInfo.cpp \brief Implements the class \ref JAppBuildInfo.

#include "JAppBuildInfo.h"
#include "Functions.h"
#include <cstdio>

#define BI_STRINGIZE_IMPL(x) #x
#define BI_STRINGIZE(x) BI_STRINGIZE_IMPL(x)

using namespace std;


//==============================================================================
// Auxiliary functions for use in current file.
//==============================================================================
namespace{
/// Convert an optional boolean state to a readable string.
const char* StatusText(int value){
  return(value<0? "Unknown": (value? "Yes": "No"));
}
/// Print a string field, using a placeholder for missing values.
const char* ValueText(const std::string& value){
  return(value.empty()? "Unknown": value.c_str());
}
}

//##############################################################################
//# JAppBuildInfo
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
JAppBuildInfo::JAppBuildInfo(){
  ClassName="JAppBuildInfo";
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JAppBuildInfo::~JAppBuildInfo(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void JAppBuildInfo::Reset(){
  CommonInfo=StCommonBuildInfo{};
  MsvcInfo  =StMSVCBuildInfo{};
  GccInfo   =StGCCBuildInfo{};
  ClangInfo =StClangBuildInfo{};
  CudaInfo  =StCudaBuildInfo{};
}

//==============================================================================
/// Initializes all compiler build information structures.
//==============================================================================
void JAppBuildInfo::FillBuildInfo(){
  CommonInfo=FillBuildInfo_Common();
  MsvcInfo  =FillBuildInfo_MSVC();
  GccInfo   =FillBuildInfo_GCC();
  ClangInfo =FillBuildInfo_Clang();
  CudaInfo  =FillBuildInfo_CUDA();
}

//==============================================================================
/// Detects common build information.
//==============================================================================
StCommonBuildInfo JAppBuildInfo::FillBuildInfo_Common()const{
  StCommonBuildInfo info;
  info.date = __DATE__;
  info.time = __TIME__;

#if defined(_WIN32)
  info.platform = "Windows";
#elif defined(__linux__)
  info.platform = "Linux";
#else
  info.platform = "Unknown";
#endif

#if defined(_M_ARM64) || defined(__aarch64__)
  info.architecture = "ARM64";
#elif defined(_M_X64) || defined(_M_AMD64) || defined(__x86_64__)
  info.architecture = "x86-64";
#elif defined(_M_IX86) || defined(__i386__)
  info.architecture = "x86";
#else
  info.architecture = "Unknown";
#endif

#if defined(__clang__)
  info.compiler = "Clang";
#elif defined(_MSC_VER)
  info.compiler = "MSVC";
#elif defined(__GNUC__)
  info.compiler = "GCC";
#else
  info.compiler = "Unknown";
#endif

#if defined(_MSVC_LANG)
  info.cppStandard = _MSVC_LANG;
#elif defined(__cplusplus)
  info.cppStandard = __cplusplus;
#endif

#if defined(BUILD_CONFIGURATION)
  info.configuration = BUILD_CONFIGURATION; // Define as a string literal, e.g. -DBUILD_CONFIGURATION=\"Release\"
#elif defined(_DEBUG)
  info.configuration = "Debug (_DEBUG)";
#elif defined(NDEBUG)
  info.configuration = "NDEBUG (typically Release)";
#else
  info.configuration = "Unknown";
#endif

#if defined(_OPENMP)
  info.openmp = _OPENMP;
#endif
  return(info);
}

//==============================================================================
/// Detects MSVC build information.
//==============================================================================
StMSVCBuildInfo JAppBuildInfo::FillBuildInfo_MSVC()const{
  StMSVCBuildInfo info;
#if defined(_MSC_VER) && !defined(__clang__)
  info.available = true;
  info.mscVer = _MSC_VER;
#  if defined(_MSC_FULL_VER)
  info.mscFullVer = BI_STRINGIZE(_MSC_FULL_VER);
#  endif
#  if defined(_MSC_BUILD)
  info.mscBuild = _MSC_BUILD;
#  endif
#  if defined(_MSVC_LANG)
  info.msvcLang = _MSVC_LANG;
#  endif
#  if defined(_DEBUG)
  info.debug = 1;
#  else
  info.debug = 0;
#  endif
#  if defined(__MSVC_RUNTIME_CHECKS)
  info.runtimeChecks = 1;
#  endif
#endif
  return(info);
}

//==============================================================================
/// Detects GCC build information.
//==============================================================================
StGCCBuildInfo JAppBuildInfo::FillBuildInfo_GCC()const{
  StGCCBuildInfo info;
#if defined(__GNUC__) && !defined(__clang__) && !defined(_MSC_VER)
  info.available = true;
  info.compiler = "GCC";
  info.gccMajor = __GNUC__;
#  if defined(__GNUC_MINOR__)
  info.gccMinor = __GNUC_MINOR__;
#  endif
#  if defined(__GNUC_PATCHLEVEL__)
  info.gccPatch = __GNUC_PATCHLEVEL__;
#  endif
#  if defined(__VERSION__)
  info.compilerVersion = __VERSION__;
#  endif
#  if defined(__OPTIMIZE__)
  info.optimized = 1;
#  else
  info.optimized = 0;
#  endif
#  if defined(__OPTIMIZE_SIZE__)
  info.optimizeSize = 1;
#  else
  info.optimizeSize = 0;
#  endif
#  if defined(__FAST_MATH__)
  info.fastMath = 1;
#  else
  info.fastMath = 0;
#  endif
#endif
  return(info);
}

//==============================================================================
/// Detects Clang build information.
//==============================================================================
StClangBuildInfo JAppBuildInfo::FillBuildInfo_Clang()const{
  StClangBuildInfo info;
#if defined(__clang__)
  info.available = true;
#  if defined(__clang_major__)
  info.clangMajor = __clang_major__;
#  endif
#  if defined(__clang_minor__)
  info.clangMinor = __clang_minor__;
#  endif
#  if defined(__clang_patchlevel__)
  info.clangPatch = __clang_patchlevel__;
#  endif
#  if defined(__clang_version__)
  info.compilerVersion = __clang_version__;
#  endif
#  if defined(__apple_build_version__)
  info.appleClang = true;
#  endif
#endif
  return(info);
}

//==============================================================================
/// Reads CUDA build information from the separately compiled CUDA module.
//==============================================================================
#ifdef _WITHGPU // Implemented in JAppBuildInfoCuda.cu
void FillJAppCudaBuildInfo(StCudaBuildInfo& info);
#endif

StCudaBuildInfo JAppBuildInfo::FillBuildInfo_CUDA()const{
  StCudaBuildInfo info;
#ifdef _WITHGPU
  FillJAppCudaBuildInfo(info);
#endif
  return(info);
}

//==============================================================================
/// Returns the platform and architecture name.
//==============================================================================
std::string JAppBuildInfo::GetPlatformArch()const{
  string ret=CommonInfo.platform;
  ret=ret+" ("+(CommonInfo.architecture!="Unknown"? CommonInfo.architecture: "???")+")";
  return(ret);
}

//==============================================================================
/// Returns the compiler name and full version.
//==============================================================================
std::string JAppBuildInfo::GetCompilerVer(bool full)const{
  string ret;
  if(MsvcInfo.available){
    const std::string& fullver=MsvcInfo.mscFullVer;
    const std::string build=(fullver.size()>4 ? fullver.substr(4): "0");
    ret=fun::PrintStr("MSVC %d.%02d.%s",MsvcInfo.mscVer/100,MsvcInfo.mscVer%100,build.c_str());
  }
  if(GccInfo.available){
    ret=fun::PrintStr("GCC %d.%d.%d",GccInfo.gccMajor,GccInfo.gccMinor,GccInfo.gccPatch);
  }
  if(ClangInfo.available){
    ret=fun::PrintStr("Clang %d.%d.%d",ClangInfo.clangMajor,ClangInfo.clangMinor,ClangInfo.clangPatch);
  }
  if(full && !ret.empty()){
    if(CommonInfo.cppStandard>0)ret=ret+fun::PrintStr(" (C++ %ld)",CommonInfo.cppStandard);
    if(CommonInfo.openmp>0)ret=ret+fun::PrintStr(" (OpenMP %d)",CommonInfo.openmp);
  }
  if(ret.empty())ret=(CommonInfo.compiler.empty()? "Unknown": CommonInfo.compiler);
  return(ret);
}
 
//==============================================================================
/// Returns the CUDA compiler name and full version.
//==============================================================================
std::string JAppBuildInfo::GetCudaCompilerVer()const{
  string ret;
  if(CudaInfo.available)ret=fun::PrintStr("NVCC %d.%d.%d",
    CudaInfo.nvccMajor,CudaInfo.nvccMinor,CudaInfo.nvccBuild);
  return(ret);
}
 
//==============================================================================
/// Returns the CUDA compiler name and full version.
//==============================================================================
std::string JAppBuildInfo::GetGpuTargets()const{
  string ret;
  if(CudaInfo.available && !CudaInfo.gpuTargets.empty()){
    string aux=CudaInfo.gpuTargets;
    while(!aux.empty()){
      string txv=fun::StrSplit(",",aux);
      if(!txv.empty()){
        const int v=atoi(txv.c_str());
        if(!ret.empty())ret=ret+", ";
        ret=ret+fun::PrintStr((v%10>0? "%g": "%.1f"),float(v)/100);
      }
    }
  }
  return(ret);
}

//==============================================================================
/// Prints build information for the selected compiler and optional CUDA module.
//==============================================================================
void JAppBuildInfo::PrintBuildInfo()const{
  PrintCommonBuildInfo(CommonInfo);
  if(MsvcInfo.available)PrintMSVCBuildInfo(MsvcInfo);
  if(GccInfo.available)PrintGCCBuildInfo(GccInfo);
  if(ClangInfo.available)PrintClangBuildInfo(ClangInfo);
  if(CudaInfo.available)PrintCudaBuildInfo(CudaInfo);
}

//==============================================================================
/// Prints common build information.
//==============================================================================
void JAppBuildInfo::PrintCommonBuildInfo(const StCommonBuildInfo& info)const{
  std::printf("Common build information:\n");
  std::printf("  Build date:       %s\n", ValueText(info.date));
  std::printf("  Build time:       %s\n", ValueText(info.time));
  std::printf("  Platform:         %s\n", ValueText(info.platform));
  std::printf("  Architecture:     %s\n", ValueText(info.architecture));
  std::printf("  Compiler:         %s\n", ValueText(info.compiler));
  if(info.cppStandard>0)std::printf("  C++ standard:     %ld\n", info.cppStandard);
  else                  std::printf("  C++ standard:     Unknown\n");
  if(info.configuration!="Unknown")
    std::printf("  Configuration:    %s\n", ValueText(info.configuration));
  if(info.openmp>0)std::printf("  OpenMP version:   %d\n", info.openmp);
  else             std::printf("  OpenMP version:   Not detected\n");
}

//==============================================================================
/// Prints MSVC build information.
//==============================================================================
void JAppBuildInfo::PrintMSVCBuildInfo(const StMSVCBuildInfo& info)const{
  std::printf("MSVC build information:\n");
  if(!info.available){ 
    std::printf("  Not available (compiler is not MSVC).\n");
  }
  else{
    std::printf("  MSVC version:     %d\n", info.mscVer);
    std::printf("  Full version:     %s\n", ValueText(info.mscFullVer));
    std::printf("  Build revision:   %d\n", info.mscBuild);
    if(info.msvcLang>0)std::printf("  MSVC C++ mode:    %ld\n",info.msvcLang);
    else               std::printf("  MSVC C++ mode:    Unknown\n");
    std::printf("  Debug macro:      %s\n", StatusText(info.debug));
    std::printf("  Runtime checks:   %s\n", StatusText(info.runtimeChecks));
  }
}

//==============================================================================
/// Prints GCC build information.
//==============================================================================
void JAppBuildInfo::PrintGCCBuildInfo(const StGCCBuildInfo& info)const{
  std::printf("GCC build information:\n");
  if(!info.available){
    std::printf("  Not available (compiler is not GCC).\n");
  }
  else{
    std::printf("  Compiler:         %s\n", ValueText(info.compiler));
    std::printf("  GCC version:      %d.%d.%d\n",
                  info.gccMajor, info.gccMinor, info.gccPatch);
    std::printf("  Version string:   %s\n", ValueText(info.compilerVersion));
    std::printf("  Optimization:     %s\n", StatusText(info.optimized));
    std::printf("  Optimize size:    %s\n", StatusText(info.optimizeSize));
    std::printf("  Fast math:        %s\n", StatusText(info.fastMath));
  }
}

//==============================================================================
/// Prints Clang build information.
//==============================================================================
void JAppBuildInfo::PrintClangBuildInfo(const StClangBuildInfo& info)const{
  std::printf("Clang build information:\n");
  if(!info.available){
    std::printf("  Not available (compiler is not Clang).\n");
  }
  else{
    std::printf("  Clang version:    %d.%d.%d\n"
      ,info.clangMajor,info.clangMinor,info.clangPatch);
    std::printf("  Version string:   %s\n", ValueText(info.compilerVersion));
    std::printf("  Apple Clang:      %s\n", StatusText(info.appleClang ? 1 : 0));
  }
}

//==============================================================================
/// Prints CUDA build information.
//==============================================================================
void JAppBuildInfo::PrintCudaBuildInfo(const StCudaBuildInfo& info)const{
  std::printf("CUDA build information:\n");
  if(!info.available){
    std::printf("  Not available (CUDA build metadata not linked).\n");
  }
  else{
    std::printf("  NVCC version:     %d.%d.%d\n"
      ,info.nvccMajor,info.nvccMinor,info.nvccBuild);
    std::printf("  Build date:       %s\n", ValueText(info.date));
    std::printf("  Build time:       %s\n", ValueText(info.time));
    //std::printf("  Relocatable code: %s\n", StatusText(info.relocatableDeviceCode));
    std::printf("  GPU targets:      %s\n", ValueText(info.gpuTargets));
    if(!info.nvccOptions.empty())
      std::printf("  NVCC options:     %s\n", ValueText(info.nvccOptions));
  }
}


