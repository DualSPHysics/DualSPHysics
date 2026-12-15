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

//:#############################################################################
//:# Cambios:
//:# =========
//:# - Gestion de excepciones mejorada.  (15-09-2019)
//:#############################################################################

#ifndef _JRelaxZone_ker_
#define _JRelaxZone_ker_

#include "DualSphDef.h"
#include <cuda_runtime_api.h>

#define WAVEBSIZE 256

namespace curelaxzone{

//# Kernels for JRelaxZone.
void SetFluidVelUniform(unsigned n,unsigned pini
  ,const tfloat3& vt,const tfloat4& cenpla
  ,const tfloat4& dompla1,const tfloat4& dompla2,const tfloat4& dompla3
  ,float domsize1,float domsize2,float domsize3,float widthhalf
  ,float coeff,double falpha,double fbeta,double fsub,double fdiv,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop);

void FindFluidVelMesh(unsigned n,unsigned pini,const tfloat4& cenpla
  ,const tfloat4& dompla1,const tfloat4& dompla2,const tfloat4& dompla3
  ,float domsize1,float domsize2,float domsize3
  ,bool useborderdmp,tfloat3 borderdmp,float widthhalf
  ,float coeff,double falpha,double fbeta,double fsub,double fdiv
  ,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp
  ,byte id1,byte* rzid,float* rzfactor);

void RzMeshIntpVelFr0(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,float4* velrhop);

void RzMeshIntpVelFr1(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3
  ,tplane3d pla1,unsigned cmax1
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop);

void RzMeshIntpVelFr2(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3,unsigned frnum1
  ,tplane3d pla1,unsigned cmax1,tplane3d pla2,unsigned cmax2
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop);

void RzMeshIntpVelFr3(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3,unsigned npt1,unsigned npt12
  ,tplane3d pla1,unsigned cmax1,tplane3d pla2,unsigned cmax2,tplane3d pla3,unsigned cmax3
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop);

void SetFluidVel(unsigned n,unsigned pini,bool order2,bool subdrift
  ,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double timewave,double swl,double kl,double sinhkld
  ,double wpf,double cta,double depth,double framp
  ,double ct2,double sinhkld4
  ,double ctd,double ctd2,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp
  ,float4* velrhop);

void SetFluidVelSpectrumSub(unsigned n,unsigned pini
  ,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double timewave,double swl,double depth,double framp,unsigned wavecount
  ,const double* wavekl,const double* waveamp,const double* wavefang
  ,const double* wavephase,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop
  ,bool subdrift,double fun,double ctd,double ctd2,double ctd_2,double ctd2_2);

void SetFluidVelExternal(unsigned n,unsigned pini
  ,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double pxmin,double pymin,double pzmin
  ,double dpx,double dpy,double dpz
  ,unsigned npx1,unsigned npy1,unsigned npz1
  ,const double* velx,const double* velz
  ,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop
  ,bool subdrift,double fun,double ctd,double ctd2,double ctd_2,double ctd2_2
  ,double bottom);

//# Kernels for JRelaxZoneDrift.
unsigned ComputeDrift(unsigned n,unsigned pini,double xmin,double xmax
  ,const double2* posxy,const typecode* code);


}

#endif


