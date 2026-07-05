//HEAD_DSPH
/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JSphGpuSimple_ker.h \brief Declares functions and CUDA kernels for the Particle Interaction and System Update.

#ifndef _JSphGpuSimple_ker_
#define _JSphGpuSimple_ker_

#include "DualSphDef.h"
#include <cuda_runtime_api.h>

/// Implements a set of functions and CUDA kernels for the particle interaction and system update.
namespace cusphs{



//-Kernels to prepare data before Interaction_Forces().
//-------------------------------------------------------
void UpdatePosCell(unsigned np,tdouble3 posmin,float poscellsize
  ,const double2* posxy,const double* posz,float4* poscell,cudaStream_t stm);
void InitAceGravity(unsigned np,unsigned npb,tfloat3 gravity,float3* ace,cudaStream_t stm);


//-Kernels to run after Interaction_Forces().
//---------------------------------------------
void Resety(unsigned n,unsigned ini,float3* v,cudaStream_t stm);


//-Kernels for ComputeStep (vel & rho).
//---------------------------------------
void ComputeStepVerlet(bool floating,bool shift,bool inout,bool mdbc2x,bool bcnopen
  ,unsigned np,unsigned npb,const float4* velrho1,const float4* velrho2,const byte* boundmodx
  ,const float* ar,const float3* ace,const float4* shiftposfs,const float3* indirvel,const float4* nopenshift
  ,double dt,double dt2,float rhopzero,float rhopoutmin,float rhopoutmax
  ,tfloat3 gravity,typecode* code,double2* movxy,double* movz,float4* velrhonew,cudaStream_t stm);
//<vs_staggerfsi_ini>
void ComputeStepVerlet_Stag(bool floating,bool shift,bool inout,bool mdbc2x,bool bcnopen
  ,unsigned np,unsigned npb,float4* velrho1,float4* velrho2,const byte* boundmodx
  ,const float* ar,const float3* ace,const float4* shiftposfs,const float3* indirvel,const float4* nopenshift
  ,double dt,double dt2,float rhopzero,float rhopoutmin,float rhopoutmax
  ,tfloat3 gravity,typecode* code,double2* movxy,double* movz,float4* velrhonew,bool staggerfsi,cudaStream_t stm);
//<vs_staggerfsi_end>
void ComputeStepSymplecticPre(bool floating,bool shift,bool inout,bool mdbc2x
  ,unsigned np,unsigned npb,const float4* velrhopre,const byte* boundmodx
  ,const float* ar,const float3* ace,const float4* shiftposfs,const float3* indirvel
  ,double dtm,float rhopzero,float rhopoutmin,float rhopoutmax,tfloat3 gravity
  ,typecode* code,double2* movxy,double* movz,float4* velrho
  ,float* psiclean,const float* psicleanpre,const float* psicleanrhs,bool divclean //<vs_divclean>
  ,cudaStream_t stm);
void ComputeStepSymplecticCor(bool floating,bool shift,bool shiftadv,bool inout,bool mdbc2x,bool bcnopen
  ,unsigned np,unsigned npb,const float4* velrhopre,const byte* boundmodx
  ,const float* ar,const float3* ace,const float4* shiftposfs,const float3* indirvel,const float4* nopenshift
  ,const float4* shiftvel //<vs_advshift>
  ,double dtm,double dt,float rhopzero
  ,float rhopoutmin,float rhopoutmax,tfloat3 gravity
  ,typecode* code,double2* movxy,double* movz,float4* velrho
  ,float* psiclean,const float* psicleanpre,const float* psicleanrhs,bool divclean //<vs_divclean>
  ,cudaStream_t stm);
//<vs_staggerfsi_ini>
void ComputeStepSymplecticCor_Stag(bool floating,bool shift,bool shiftadv,bool inout,bool mdbc2x,bool bcnopen
  ,unsigned np,unsigned npb,const float4* velrhopre,const byte* boundmodx
  ,const float* ar,const float3* ace,const float4* shiftposfs,const float3* indirvel,const float4* nopenshift
  ,const float4* shiftvel //<vs_advshift>
  ,double dtm,double dt,float rhopzero
  ,float rhopoutmin,float rhopoutmax,tfloat3 gravity
  ,typecode* code,double2* movxy,double* movz,float4* velrho
  ,float* psiclean,const float* psicleanpre,const float* psicleanrhs,bool divclean //<vs_divclean>
  ,bool staggerfsi //<vs_staggerfsi>
  ,cudaStream_t stm);
//<vs_staggerfsi_end>

//<vs_flexstruc_ini>
void CopyMotionVelFlexStruc(unsigned npfs,const typecode* code,const unsigned* flexstrucridp
    ,const float3* motionvel,float4* velrhop);
void ComputeStepFlexStrucSemiImplicitEuler(unsigned npfs,const float4* velrhop,const typecode* code,const unsigned* flexstrucridp
      ,const float3* ace,double dt,tfloat3 gravity
      ,double2* movxy,double* movz,float4* velrhopnew,cudaStream_t stm);
void ComputeStepFlexStrucSymplecticPre(unsigned npfs,const float4* velrhoppre,const typecode* code,const unsigned* flexstrucridp
    ,const float3* ace,double dtm,tfloat3 gravity
    ,double2* movxy,double* movz,float4* velrhop,cudaStream_t stm);
void ComputeStepFlexStrucSymplecticCor(unsigned npfs,const float4* velrhoppre,const typecode* code,const unsigned* flexstrucridp
    ,const float3* ace,double dtm,double dt,tfloat3 gravity
    ,double2* movxy,double* movz,float4* velrhop,cudaStream_t stm);
//<vs_flexstruc_end>
}


#endif


