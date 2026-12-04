//HEAD_DSPH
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

/// \file JSphGpu_flexstruc_iker.h \brief Declares functions and CUDA kernels for FlexStruc.

#ifndef _JSphGpu_flexstruc_iker_
#define _JSphGpu_flexstruc_iker_

#include "DualSphDef.h"
#include "JCellDivDataGpu.h"
#include <cuda_runtime_api.h>

//<vs_flexstruc_ini>
///Structure with the parameters for flexible structure interaction on GPU.
typedef struct StrInterParmsFlexStrucg{
  //-Configuration options.
  bool simulate2d;
  TpKernel tkernel;
  TpVisco tvisco;
  TpMdbc2Mode tmdbc2;              //<vs_m2dbc>
  //-Execution values.
  float viscob;
  unsigned vnpfs;
  StDivDataGpu divdatag;
  //-Input data arrays.
  const unsigned* dcell;
  const float4* poscell;
  const float4* velrhop;
  const typecode* code;
  const byte* boundmode;
  const float3* tangenvel;
  const StFlexStrucData* flexstrucdata;
  const unsigned* flexstrucridp;
  const float4* poscell0;
  const unsigned* numpairs;
  const unsigned* const* pairidx;
  const tmatrix3f* kercorr;
  const float3* boundnor0;
  //-Output data arrays.
  tmatrix3f* defgrad;
  float3* boundnor;
  float* flexstrucdt;
  float3* ace;
  //-Other values and objects.
  cudaStream_t stm;

  ///Structure constructor.
  StrInterParmsFlexStrucg(
       bool simulate2d,TpKernel tkernel,TpVisco tvisco,TpMdbc2Mode tmdbc2
      ,float viscob,unsigned vnpfs
      ,const StDivDataGpu& divdatag
      ,const unsigned* dcell
      ,const float4* poscell,const float4* velrhop,const typecode* code
      ,const byte* boundmode,const float3* tangenvel
      ,const StFlexStrucData* flexstrucdata
      ,const unsigned* flexstrucridp,const float4* poscell0
      ,const unsigned* numpairs,const unsigned* const* pairidx
      ,const tmatrix3f* kercorr,const float3* boundnor0
      ,tmatrix3f* defgrad,float3* boundnor,float* flexstrucdt,float3* ace
      ,cudaStream_t stm)
  {
    //-Configuration options.
    this->simulate2d=simulate2d; this->tkernel=tkernel; this->tvisco=tvisco;
    this->tmdbc2=tmdbc2;    //<vs_m2dbc>
    //-Execution values.
    this->viscob=viscob;
    this->vnpfs=vnpfs;
    this->divdatag=divdatag;
    //-Input data arrays.
    this->dcell=dcell;
    this->poscell=poscell; this->velrhop=velrhop; this->code=code;
    this->boundmode=boundmode; this->tangenvel=tangenvel;
    this->flexstrucdata=flexstrucdata;
    this->flexstrucridp=flexstrucridp; this->poscell0=poscell0;
    this->numpairs=numpairs; this->pairidx=pairidx;
    this->kercorr=kercorr; this->boundnor0=boundnor0;
    //-Output data arrays.
    this->defgrad=defgrad; this->boundnor=boundnor; this->flexstrucdt=flexstrucdt; this->ace=ace;
    //-Other values and objects.
    this->stm=stm;
  }
}StInterParmsFlexStrucg;
//<vs_flexstruc_end>


/// Implements a set of functions and CUDA kernels for FlexStruc.
namespace cusph{

void SetFlexStrucClampCodes(unsigned npb,const float4* poscell,const StFlexStrucData* flexstrucdata,typecode* code);
unsigned CountFlexStrucParts(unsigned npb,const typecode* code);
void CalcFlexStrucRidp(unsigned npb,const typecode* code,unsigned* flexstrucridp);
void GatherToFlexStrucArray(unsigned npfs,const unsigned* flexstrucridp,const float4* fullarray,float4* flexstrucarray);
void GatherToFlexStrucArray(unsigned npfs,const unsigned* flexstrucridp,const float3* fullarray,float3* flexstrucarray);
unsigned CountFlexStrucPairs(unsigned npfs,const float4* poscell0,unsigned* numpairs);
void SetFlexStrucPairs(unsigned npfs,const float4* poscell0,unsigned** pairidx);
void CalcFlexStrucKerCorr(const StInterParmsFlexStrucg& tfs);
void UpdateFlexStrucGeometry(const StInterParmsFlexStrucg& tfs);
void Interaction_ForcesFlexStruc(const StInterParmsFlexStrucg& tfs);
void ComputeStepPosFlexStruc(unsigned npfs,const unsigned* flexstrucridp
    ,const double2* posxypre,const double* poszpre,const double2* movxy,const double* movz
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code);
bool FlexStrucStepIsValid(unsigned npb,const typecode* code);
//<vs_staggerfsi_ini>
//-Fast staggered-dt structure-only kernels (operate on CaseNflexstruc only; avoid full-Np copies/cell-divides).
void ResetFlexStrucAce(unsigned npfs,const unsigned* flexstrucridp,float3* ace,float* flexstrucdt);
void SaveFlexStrucPre(unsigned npfs,const unsigned* flexstrucridp
    ,const double2* posxy,const double* posz,const float4* velrhop
    ,double2* fs_posxypre,double* fs_poszpre,float4* fs_velrhoppre);
void ComputeStepFlexStrucSymplecticPreFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const double2* fs_posxypre,const double* fs_poszpre,const float4* fs_velrhoppre
    ,const float3* ace,double dtm,tfloat3 gravity,tdouble3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell);
void ComputeStepFlexStrucSymplecticCorFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const double2* fs_posxypre,const double* fs_poszpre,const float4* fs_velrhoppre
    ,const float3* ace,double dtm,double dt,tfloat3 gravity,tdouble3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell);
void ComputeStepFlexStrucSemiImplicitEulerFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const float3* ace,double dt,tfloat3 gravity,tdouble3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell);
//<vs_staggerfsi_end>

}


#endif

