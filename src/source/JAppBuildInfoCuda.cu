#include "JAppBuildInfo.h"

#define BUILD_STRING_VALUE(...) #__VA_ARGS__
#define BUILD_STRING(...) BUILD_STRING_VALUE(__VA_ARGS__)

void FillJAppCudaBuildInfo(StCudaBuildInfo& cuda)
{
    cuda = StCudaBuildInfo{};
#if defined(__CUDACC__)
    cuda.available = true;
    cuda.date = __DATE__;
    cuda.time = __TIME__;
#  if defined(__CUDACC_VER_MAJOR__)
    cuda.nvccMajor = __CUDACC_VER_MAJOR__;
#  endif
#  if defined(__CUDACC_VER_MINOR__)
    cuda.nvccMinor = __CUDACC_VER_MINOR__;
#  endif
#  if defined(__CUDACC_VER_BUILD__)
    cuda.nvccBuild = __CUDACC_VER_BUILD__;
#  endif
#  if defined(__CUDACC_RDC__)
    cuda.relocatableDeviceCode = 1;
#  endif
  // Virtual CUDA architectures detected by NVCC.
#  if defined(__CUDA_ARCH_LIST__)
    cuda.gpuTargets=BUILD_STRING(__CUDA_ARCH_LIST__);
#  endif
  // GPU targets explicitly provided by the build system.
#  if defined(BUILD_CUDA_GPU_TARGETS)
    cuda.gpuTargets = BUILD_CUDA_GPU_TARGETS;
#  endif
#  if defined(BUILD_NVCC_OPTIONS)
    cuda.nvccOptions = BUILD_NVCC_OPTIONS;
#  endif
#endif
}
