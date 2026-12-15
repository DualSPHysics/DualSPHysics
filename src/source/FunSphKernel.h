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

//#############################################################################
//# Cambios:
//# =========
//# - Creacion para implementacion de kernels SPH. (03-07-2020)
//# - Minor coding style changes. (28-08-2023)
//#############################################################################

/// \file FunSphKernel.h \brief Defines inline functions for SPH kenernels.

#ifndef _FunSphKernel_
#define _FunSphKernel_

#include "DualSphDef.h"
#include "FunSphKernelDef.h"
#include <cmath>

/// Implements a set of basic/general functions related to SPH kernel.
namespace fsph{

//##############################################################################
//# Wendland kernel
//##############################################################################
//==============================================================================
/// Returns the name of the kernel in text format.
//==============================================================================
inline const char* GetKernelWendland_Name(){ return("WendlandC2"); }
//==============================================================================
/// Returns factor value to compute KernelSize according to KernelH.
//==============================================================================
inline float GetKernelWendland_Factor(){ return(2.0f); }
//==============================================================================
/// Returns constants for kernel calculation.
//==============================================================================
inline StKWendlandCte GetKernelWendland_Ctes(bool sim2d,double h){
  StKWendlandCte kc;
  if(sim2d){
    kc.awen=float(0.557/(h*h));
    kc.bwenh=float(-2.7852/(h*h*h*h));
  }
  else{
    kc.awen=float(0.41778/(h*h*h));
    kc.bwenh=float(-2.08891/(h*h*h*h*h));
  }
  return(kc);
}
//============================================================================== 
/// Returns the kernel (wab).
//==============================================================================
inline float GetKernelWendland_Wab(const StKWendlandCte& kc,float h,float rr2){
  const float rad=sqrt(rr2);
  const float qq=rad/h;
  const float wqq=qq+qq+1.f;
  const float wqq1=1.f-0.5f*qq;
  const float wqq2=wqq1*wqq1;
  return(kc.awen*wqq*wqq2*wqq2);
}
//============================================================================== 
/// Returns fac of kernel (module of the gradient of the kernel divided by the 
/// distance between particles).
//==============================================================================
inline float GetKernelWendland_Fac(const StKWendlandCte& kc,float h,float rr2){
  const float rad=sqrt(rr2);
  const float qq=rad/h;
  const float wqq1=1.f-0.5f*qq;
  return(kc.bwenh*wqq1*wqq1*wqq1);
}
//============================================================================== 
/// Returns wab (the kernel) and fac (module of the gradient of the kernel 
/// divided by the distance between particles).
//==============================================================================
inline float GetKernelWendland_WabFac(const StKWendlandCte& kc,float h,float rr2
  ,float& fac)
{
  const float rad=sqrt(rr2);
  const float qq=rad/h;
  const float wqq1=1.f-0.5f*qq;
  const float wqq2=wqq1*wqq1;
  fac=kc.bwenh*wqq2*wqq1;
  const float wqq=qq+qq+1.f;
  return(kc.awen*wqq*wqq2*wqq2);
}
//<vs_vrres_ini>
//============================================================================== 
/// Returns wab (the kernel) and fac (module of the gradient of the kernel 
/// divided by the distance between particles) and facc(2nd derivative of the kernel).
//==============================================================================
inline float GetKernelWendland_WabFacFacc(const StKWendlandCte& kc,float h,float rr2
  ,float& fac,float &facc)
{
  const float rad=sqrt(rr2);
  const float qq=rad/h;
  const float wqq1=1.f-0.5f*qq;
  const float wqq2=wqq1*wqq1;
  fac=kc.bwenh*wqq2*wqq1;
  const float wqq=qq+qq+1.f;
  facc=-kc.bwenh*wqq2*(2.f*qq-1.f);
  return(kc.awen*wqq*wqq2*wqq2);
}
//<vs_vrres_end>
//============================================================================== 
/// Returns the kernel (wab).
//==============================================================================
inline float GetKernelWendland_Wab(const StCteSph& csp,float rr2){
  return(GetKernelWendland_Wab(csp.kwend,csp.kernelh,rr2));
}
//============================================================================== 
/// Returns fac of kernel (module of the gradient of the kernel divided by the 
/// distance between particles).
//==============================================================================
inline float GetKernelWendland_Fac(const StCteSph& csp,float rr2){
  return(GetKernelWendland_Fac(csp.kwend,csp.kernelh,rr2));
}
//============================================================================== 
/// Returns wab (the kernel) and fac (module of the gradient of the kernel 
/// divided by the distance between particles).
//==============================================================================
inline float GetKernelWendland_WabFac(const StCteSph& csp,float rr2,float& fac){
  return(GetKernelWendland_WabFac(csp.kwend,csp.kernelh,rr2,fac));
}


//##############################################################################
//# WendlandC6 kernel
//##############################################################################
//==============================================================================
/// Returns the name of the kernel in text format.
//==============================================================================
inline const char* GetKernelWendlandC6_Name(){ return("WendlandC6"); }
//==============================================================================
/// Returns factor value to compute KernelSize according to KernelH.
//==============================================================================
inline float GetKernelWendlandC6_Factor(){ return(2.0f); }
//==============================================================================
/// Returns constants for kernel calculation.
//==============================================================================
inline StKWendlandC6Cte GetKernelWendlandC6_Ctes(bool sim2d,double h){
  StKWendlandC6Cte kc;
  if(sim2d){
    const double a=(78./(28.*PI*h*h));
    kc.awen=float(a);
    kc.bwenh=float(a/(h*h));
  }
  else{
    const double a=(1365./(512.*PI*h*h*h));
    kc.awen=float(a);
    kc.bwenh=float(a/(h*h));
  }
  return(kc);
}
//============================================================================== 
/// Returns the kernel (wab).
//==============================================================================
inline float GetKernelWendlandC6_Wab(const StKWendlandC6Cte& kc,float h,float rr2){
  const float rad=sqrt(rr2);
  const float qq=rad/h;
  const float qq2=qq*qq;
  const float qq12=(1-qq/2);
  const float wqq4=qq12*qq12*qq12*qq12;
  const float wqq8=wqq4*wqq4;
  const float qq3=qq*qq2;
  return(kc.awen*wqq8*(4.f*qq3+6.25f*qq2+4.f*qq+1));
}
//============================================================================== 
/// Returns fac of kernel (module of the gradient of the kernel divided by the 
/// distance between particles).
//==============================================================================
inline float GetKernelWendlandC6_Fac(const StKWendlandC6Cte& kc,float h,float rr2){
  const float rad=sqrt(rr2);
  const float qq=rad/h;
  const float qq2=qq*qq;
  const float qqm2=(qq-2);
  const float qqm22=qqm2*qqm2;
  const float fqq7=qqm22*qqm22*qqm22*qqm2;
  return(kc.bwenh*11.f/512.f*fqq7*(8.f*qq2+7.f*qq+2.f));
}
//============================================================================== 
/// Returns wab (the kernel) and fac (module of the gradient of the kernel 
/// divided by the distance between particles).
//==============================================================================
inline float GetKernelWendlandC6_WabFac(const StKWendlandC6Cte& kc,float h
  ,float rr2,float& fac)
{
  const float rad=sqrt(rr2);
  const float qq=rad/h;
  const float qq2=qq*qq;
  const float qqm2=(qq-2);
  const float qqm22=qqm2*qqm2;
  const float fqq7=qqm22*qqm22*qqm22*qqm2;
  fac=(kc.bwenh*11.f/512.f*fqq7*(8.f*qq2+7.f*qq+2.f));
  const float qq12=(1-qq/2);
  const float wqq4=qq12*qq12*qq12*qq12;
  const float wqq8=wqq4*wqq4;
  const float qq3=qq*qq2;
  return(kc.awen*wqq8*(4.f*qq3+6.25f*qq2+4.f*qq+1));
}

//============================================================================== 
/// Returns the kernel (wab).
//==============================================================================
inline float GetKernelWendlandC6_Wab(const StCteSph& csp,float rr2){
  return(GetKernelWendlandC6_Wab(csp.kwendc6,csp.kernelh,rr2));
}
//============================================================================== 
/// Returns fac of kernel (module of the gradient of the kernel divided by the 
/// distance between particles).
//==============================================================================
inline float GetKernelWendlandC6_Fac(const StCteSph& csp,float rr2){
  return(GetKernelWendlandC6_Fac(csp.kwendc6,csp.kernelh,rr2));
}
//============================================================================== 
/// Returns wab (the kernel) and fac (module of the gradient of the kernel 
/// divided by the distance between particles).
//==============================================================================
inline float GetKernelWendlandC6_WabFac(const StCteSph& csp,float rr2
  ,float& fac)
{
  return(GetKernelWendlandC6_WabFac(csp.kwendc6,csp.kernelh,rr2,fac));
}


//##############################################################################
//# Returns kernel information.
//##############################################################################
//============================================================================== 
/// Returns factor value to compute KernelSize according to KernelH.
//==============================================================================
inline float GetKernel_Factor(TpKernel tker){
       if(tker==KERNEL_Wendland  )return(GetKernelWendland_Factor());
  else if(tker==KERNEL_WendlandC6)return(GetKernelWendlandC6_Factor());
  return(0);
}


//##############################################################################
//# Computes kernel values using templates.
//##############################################################################
//============================================================================== 
/// Returns the kernel (wab) according to temaplate.
//==============================================================================
template<TpKernel tker> inline float GetKernel_Wab(const StCteSph& csp,float rr2){
       if(tker==KERNEL_Wendland  )return(GetKernelWendland_Wab  (csp.kwend,csp.kernelh,rr2));
  else if(tker==KERNEL_WendlandC6)return(GetKernelWendlandC6_Wab(csp.kwendc6,csp.kernelh,rr2));  
  else return(0);
}
//============================================================================== 
/// Returns fac of kernel (module of the gradient of the kernel divided by the 
/// distance between particles) according to template.
//==============================================================================
template<TpKernel tker> inline float GetKernel_Fac(const StCteSph& csp,float rr2){
       if(tker==KERNEL_Wendland  )return(GetKernelWendland_Fac  (csp.kwend,csp.kernelh,rr2));
  else if(tker==KERNEL_WendlandC6)return(GetKernelWendlandC6_Fac(csp.kwendc6,csp.kernelh,rr2));
  else return(0);
}
//============================================================================== 
/// Returns wab (the kernel) and fac (module of the gradient of the kernel 
/// divided by the distance between particles) according to template.
//==============================================================================
template<TpKernel tker> inline float GetKernel_WabFac(const StCteSph& csp,float rr2
  ,float& fac)
{
       if(tker==KERNEL_Wendland  )return(GetKernelWendland_WabFac  (csp.kwend,csp.kernelh,rr2,fac));
  else if(tker==KERNEL_WendlandC6)return(GetKernelWendlandC6_WabFac(csp.kwendc6,csp.kernelh,rr2,fac));
  else return(0);
}
//<vs_vrres_ini>
//============================================================================== 
/// Returns wab (the kernel) and fac (module of the gradient of the kernel 
/// divided by the distance between particles) and facc(2nd derivative of the kernel).
//==============================================================================
template<TpKernel tker> inline float GetKernel_WabFacFacc(const StCteSph& csp,float rr2
  ,float& fac,float& facc)
{
       if(tker==KERNEL_Wendland  )return(GetKernelWendland_WabFacFacc  (csp.kwend,csp.kernelh,rr2,fac,facc));
  else return(0);
}
//<vs_vrres_end>

}

#endif

