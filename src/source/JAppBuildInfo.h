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

//:#############################################################################
//:# Cambios:
//:# =========
//:# Clase para gestionar informacion de compilacion (MSVS, GCC, Clang, CUDA). (20-11-2026)
//:#############################################################################

/// \file JAppBuildInfo.h \brief Declares the class \ref JAppBuildInfo.

#ifndef _JAppBuildInfo_
#define _JAppBuildInfo_

#include "JObject.h"

#include <string>

/// Common build information structure.
struct StCommonBuildInfo {
    std::string date;           ///< Date when JAppBuildInfo.cpp was compiled.
    std::string time;           ///< Time when JAppBuildInfo.cpp was compiled.
    std::string platform;       ///< Target operating system.
    std::string architecture;   ///< Target CPU architecture.
    std::string compiler;       ///< Compiler used for JAppBuildInfo.cpp.
    long cppStandard = 0;       ///< Numeric C++ language standard version.
    std::string configuration;  ///< Explicit or inferred build configuration.
    int openmp = 0;             ///< _OPENMP version, or zero if unavailable.
};

/// Build information structure for MSVC compiler.
struct StMSVCBuildInfo {
    bool available = false;     ///< True only when compiled with MSVC, not clang-cl.
    int mscVer = 0;             ///< MSVC version number (_MSC_VER).
    std::string mscFullVer;     ///< Full MSVC version (_MSC_FULL_VER).
    int mscBuild = 0;           ///< MSVC build revision (_MSC_BUILD).
    long msvcLang = 0;          ///< MSVC C++ standard version (_MSVC_LANG), if defined.
    int debug = -1;             ///< Whether _DEBUG is defined; not an optimization level.
    int runtimeChecks = -1;     ///< Whether the MSVC runtime-check macro is defined.
};

/// Build information structure for GCC compiler.
struct StGCCBuildInfo {
    bool available = false;     ///< True only for GCC, excluding Clang.
    std::string compiler;       ///< GCC compiler name, or empty if unavailable.
    int gccMajor = 0;           ///< GCC major version.
    int gccMinor = 0;           ///< GCC minor version.
    int gccPatch = 0;           ///< GCC patch version.
    std::string compilerVersion;///< GCC textual version (__VERSION__).
    int optimized = -1;         ///< Whether GCC optimization is enabled; not the exact -O level.
    int optimizeSize = -1;      ///< Whether GCC size optimization is enabled.
    int fastMath = -1;          ///< Whether GCC fast-math mode is enabled.
};

/// Build information structure for Clang compiler.
struct StClangBuildInfo {
    bool available = false;     ///< True only when the compiler is Clang or Apple Clang.
    int clangMajor = 0;         ///< Clang major version.
    int clangMinor = 0;         ///< Clang minor version.
    int clangPatch = 0;         ///< Clang patch version.
    std::string compilerVersion;///< Full Clang version string (__clang_version__).
    bool appleClang = false;    ///< True for Apple-provided Clang builds.
};

/// Build information structure for CUDA compiler.
struct StCudaBuildInfo {
    bool available = false;         ///< True when a CUDA compiler compiled JAppBuildInfoCuda.cu.
    int nvccMajor = 0;              ///< NVCC major version, when available.
    int nvccMinor = 0;              ///< NVCC minor version, when available.
    int nvccBuild = 0;              ///< NVCC build revision, when available.
    std::string date;               ///< Date when JAppBuildInfoCuda.cu was compiled.
    std::string time;               ///< Time when JAppBuildInfoCuda.cu was compiled.
    int relocatableDeviceCode = -1; ///< Whether relocatable device code is detectable.
    std::string gpuTargets;         ///< GPU targets provided by the build system.
    std::string nvccOptions;        ///< CUDA compiler options provided by the build system.
};


//##############################################################################
//# JAppBuildInfo
//##############################################################################
/// \brief Manages build information.

class JAppBuildInfo : public JObject
{
private:
  StCommonBuildInfo CommonInfo;
  StMSVCBuildInfo   MsvcInfo;
  StGCCBuildInfo    GccInfo;
  StClangBuildInfo  ClangInfo;
  StCudaBuildInfo   CudaInfo;

  StCommonBuildInfo FillBuildInfo_Common()const;
  StMSVCBuildInfo   FillBuildInfo_MSVC()const;
  StGCCBuildInfo    FillBuildInfo_GCC()const;
  StClangBuildInfo  FillBuildInfo_Clang()const;
  StCudaBuildInfo   FillBuildInfo_CUDA()const;

public:
  JAppBuildInfo();
  ~JAppBuildInfo();
  void Reset();
  void FillBuildInfo();

  const StCommonBuildInfo& GetCommonInfo(){ return(CommonInfo); };
  const StMSVCBuildInfo&   GetMsvcInfo  (){ return(MsvcInfo  ); };
  const StGCCBuildInfo&    GetGccInfo   (){ return(GccInfo   ); };
  const StClangBuildInfo&  GetClangInfo (){ return(ClangInfo ); };
  const StCudaBuildInfo&   GetCudaInfo  (){ return(CudaInfo  ); };

  std::string GetPlatformArch()const;
  std::string GetCompilerVer(bool full)const;
  std::string GetCudaCompilerVer()const;
  std::string GetGpuTargets()const;

  void PrintBuildInfo()const;

  void PrintCommonBuildInfo(const StCommonBuildInfo& info)const;
  void PrintMSVCBuildInfo(const StMSVCBuildInfo& info)const;
  void PrintGCCBuildInfo(const StGCCBuildInfo& info)const;
  void PrintClangBuildInfo(const StClangBuildInfo& info)const;
  void PrintCudaBuildInfo(const StCudaBuildInfo& info)const;

};

#endif

