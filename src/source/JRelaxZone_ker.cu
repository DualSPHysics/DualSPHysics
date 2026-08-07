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

#include "JRelaxZone_ker.h"
#include "JReduSum_ker.h"
#include "Functions.h"
#include "FunctionsCuda.h"
#include <string>
#include <cstdio>
//:#include "JDgKerPrint.h"
//:#include "JDgKerPrint_ker.h"


namespace curelaxzone{
#include "FunctionsBasic_iker.h"
#include "FunctionsMath_iker.h"

//------------------------------------------------------------------------------
/// Returns TRUE when code==NULL or particle is normal and fluid.
//------------------------------------------------------------------------------
__device__ bool KerIsNormalFluid(const typecode* code,unsigned p){
  if(code){//-Descarta particulas floating o periodicas.
    const typecode cod=code[p];
    return(CODE_IsNormal(cod) && CODE_IsFluid(cod));
  }
  return(true);
}

//##############################################################################
//# Kernels for JRelaxZone uniform.
//##############################################################################

//------------------------------------------------------------------------------
/// Sets velocity of fluid to generate waves.
//------------------------------------------------------------------------------
__global__ void KerSetFluidVelUniform(unsigned n,unsigned pini
  ,float3 vt,float4 cenpla,float4 dompla1,float4 dompla2,float4 dompla3
  ,float domsize1,float domsize2,float domsize3,float widthhalf
  ,float coeff,double falpha,double fbeta,double fsub,double fdiv,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x;
  if(p<n){
    const unsigned p1=p+pini;
    if(idp==NULL || idp[p1]>=fluidbeginidp){//-Ignore floating particles.
      const double2 pxy=posxy[p1];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p1]);
      const float pd1=float(cumath::PointPlane(dompla1,ps));
      const float pd2=float(cumath::PointPlane(dompla2,ps));
      const float pd3=float(cumath::PointPlane(dompla3,ps));
      if(pd1>0 && pd1<domsize1 && pd2>0 && pd2<domsize2 && pd3>0 && pd3<domsize3){
        const double pdis=cumath::DistPlaneSign(cenpla,ps);
        const double vdis=pdis/widthhalf;
        const double f1=(( tanh((vdis+falpha)*fbeta) - tanh((vdis-falpha)*fbeta) ) - fsub) / fdiv;
        const double f=f1*coeff;
        float4 v=velrhop[p1];
        v.x=float(f*vt.x+(1.-f)*v.x);
        v.y=float(f*vt.y+(1.-f)*v.y);
        v.z=float(f*vt.z+(1.-f)*v.z);
        velrhop[p1]=v;
      }
    }
  }
}

//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void SetFluidVelUniform(unsigned n,unsigned pini
  ,const tfloat3& vt,const tfloat4& cenpla
  ,const tfloat4& dompla1,const tfloat4& dompla2,const tfloat4& dompla3
  ,float domsize1,float domsize2,float domsize3,float widthhalf
  ,float coeff,double falpha,double fbeta,double fsub,double fdiv,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop)
{
  if(n){
    const dim3 sgrid=GetSimpleGridSize(n,WAVEBSIZE);
    KerSetFluidVelUniform<<<sgrid,WAVEBSIZE>>> (n,pini,Float3(vt),Float4(cenpla)
      ,Float4(dompla1),Float4(dompla2),Float4(dompla3),domsize1,domsize2,domsize3
      ,widthhalf,coeff,falpha,fbeta,fsub,fdiv,fluidbeginidp,posxy,posz,idp,velrhop);
  }
}


//##############################################################################
//# Kernels for JRelaxZone meshdata.
//##############################################################################
//------------------------------------------------------------------------------
/// Sets velocity of fluid to generate waves.
//------------------------------------------------------------------------------
__global__ void KerFindFluidVelMesh(unsigned n,unsigned pini
  ,float4 cenpla,float4 dompla1,float4 dompla2,float4 dompla3
  ,float domsize1,float domsize2,float domsize3
  ,bool useborderdmp,float3 borderdmp,float widthhalf
  ,float coeff,double falpha,double fbeta,double fsub,double fdiv
  ,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp
  ,byte id1,byte* rzid,float* rzfactor)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x;
  if(p<n){
    const unsigned p1=p+pini;
    if(idp==NULL || idp[p1]>=fluidbeginidp){//-Ignore floating particles.
      const double2 pxy=posxy[p1];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p1]);
      const float pd1=float(cumath::PointPlane(dompla1,ps));
      const float pd2=float(cumath::PointPlane(dompla2,ps));
      const float pd3=float(cumath::PointPlane(dompla3,ps));
      if(pd1>0 && pd1<domsize1 && pd2>0 && pd2<domsize2 && pd3>0 && pd3<domsize3){
        float fdmp=1;
        if(useborderdmp){
          const float fr1=(borderdmp.x? (((domsize1-pd1)<borderdmp.x? (domsize1-pd1): pd1)/borderdmp.x): 1);
          const float fr2=(borderdmp.y? (((domsize2-pd2)<borderdmp.y? (domsize2-pd2): pd2)/borderdmp.y): 1);
          const float fr3=(borderdmp.z? (((domsize3-pd3)<borderdmp.z? (domsize3-pd3): pd3)/borderdmp.z): 1);
          fdmp=min(fr1,min(fr2,fr3));
          fdmp*=fdmp;
        }
        const double pdis=cumath::PointPlane(cenpla,ps); //cumath::DistPlaneSign(cenpla,ps);
        const double vdis=pdis/widthhalf;
        const double f1=(( tanh((vdis+falpha)*fbeta) - tanh((vdis-falpha)*fbeta) ) - fsub) / fdiv;
        const float f=float(f1*coeff);
        rzid[p1]=id1;
        rzfactor[p1]=(fdmp>=1? f: f*fdmp);
      }
    }
  }
}
//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void FindFluidVelMesh(unsigned n,unsigned pini,const tfloat4& cenpla
  ,const tfloat4& dompla1,const tfloat4& dompla2,const tfloat4& dompla3
  ,float domsize1,float domsize2,float domsize3
  ,bool useborderdmp,tfloat3 borderdmp,float widthhalf
  ,float coeff,double falpha,double fbeta,double fsub,double fdiv
  ,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp
  ,byte id1,byte* rzid,float* rzfactor)
{
  if(n){
    const dim3 sgrid=GetSimpleGridSize(n,WAVEBSIZE);
    KerFindFluidVelMesh<<<sgrid,WAVEBSIZE>>> (n,pini,Float4(cenpla)
      ,Float4(dompla1),Float4(dompla2),Float4(dompla3),domsize1,domsize2,domsize3
      ,useborderdmp,Float3(borderdmp),widthhalf,coeff,falpha,fbeta,fsub,fdiv
      ,fluidbeginidp,posxy,posz,idp,id1,rzid,rzfactor);
  }
}


//------------------------------------------------------------------------------
/// Interpolate data between positions using a 0-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr0_f1(byte izone,float3 vdir,const float* data1
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      const float f=rzfactor[p],ff=(1.f-f);
      const float fv1=f*data1[0];
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(fv1*vdir.x+ff*v.x, fv1*vdir.y+ff*v.y, fv1*vdir.z+ff*v.z, v.w);
    }
  }
}
//------------------------------------------------------------------------------
/// Interpolate data between positions using a 0-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr0_f3(byte izone,const float3* data3
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      const float f=rzfactor[p],ff=(1.f-f);
      const float3 v3=data3[0];
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(f*v3.x+ff*v.x, f*v3.y+ff*v.y, f*v3.z+ff*v.z, v.w);
    }
  }
}
//==============================================================================
/// Interpolate data between positions using a 0-D mesh data.
//==============================================================================
void RzMeshIntpVelFr0(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,float4* velrhop)
{
  if(np){
    dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
    if(data1)KerRzMeshIntpVelFr0_f1 <<<sgrid,SPHBSIZE>>> (izone,Float3(vdir),data1,np,pini,rzid,rzfactor,velrhop);
    else     KerRzMeshIntpVelFr0_f3 <<<sgrid,SPHBSIZE>>> (izone,             data3,np,pini,rzid,rzfactor,velrhop);
  }
}


//------------------------------------------------------------------------------
/// Computes cell and factor position according to given data.
//------------------------------------------------------------------------------
__device__ float KerInOutIntpPosCellDist(const double3& ps,const double4& pla
  ,unsigned cmax,uint2& cell)
{
  double d=(ps.x*pla.x + ps.y*pla.y + ps.z*pla.z + pla.w);
  d=max(d,0.);
  const unsigned c=unsigned(d);
  cell.x=min(c,cmax);
  cell.y=min(c+1,cmax);
  return(c<cmax? float(d-c): 0);
}
//------------------------------------------------------------------------------
/// Interpolate data between positions using a 1-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr1_f1(byte izone,float3 vdir
  ,const float* data,double4 pla1,unsigned cmax1
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      double2 pxy=posxy[p];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p]);
      uint2 cell;
      const float fdis=KerInOutIntpPosCellDist(ps,pla1,cmax1,cell);
      const float v0=data[cell.x];
      const float v1=data[cell.y];
      const float vv=((v1-v0)*fdis+v0);
      const float f=rzfactor[p],ff=(1.f-f);
      const float fv1=f*vv;
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(fv1*vdir.x+ff*v.x, fv1*vdir.y+ff*v.y, fv1*vdir.z+ff*v.z, v.w);
    }
  }
}
//------------------------------------------------------------------------------
/// Interpolate data between positions using a 1-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr1_f3(byte izone
  ,const float3* data,double4 pla1,unsigned cmax1
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      double2 pxy=posxy[p];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p]);
      uint2 cell;
      const float fdis=KerInOutIntpPosCellDist(ps,pla1,cmax1,cell);
      const float3 v0=data[cell.x];
      const float3 v1=data[cell.y];
      const float vvx=((v1.x-v0.x)*fdis+v0.x);
      const float vvy=((v1.y-v0.y)*fdis+v0.y);
      const float vvz=((v1.z-v0.z)*fdis+v0.z);
      const float f=rzfactor[p],ff=(1.f-f);
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(f*vvx+ff*v.x, f*vvy+ff*v.y, f*vvz+ff*v.z, v.w);
    }
  }
}
//==============================================================================
/// Interpolate data between positions using a 1-D mesh data.
//==============================================================================
void RzMeshIntpVelFr1(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3
  ,tplane3d pla1,unsigned cmax1
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop)
{
  if(np){
    dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
    if(data1)KerRzMeshIntpVelFr1_f1 <<<sgrid,SPHBSIZE>>> (izone,Float3(vdir),data1,Double4(pla1),cmax1,np,pini,rzid,rzfactor,posxy,posz,velrhop);
    else     KerRzMeshIntpVelFr1_f3 <<<sgrid,SPHBSIZE>>> (izone,             data3,Double4(pla1),cmax1,np,pini,rzid,rzfactor,posxy,posz,velrhop);
  }
}


//------------------------------------------------------------------------------
/// Interpolate data between positions using a 2-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr2_f1(byte izone,float3 vdir
  ,const float* data,double4 pla1,unsigned cmax1,double4 pla2,unsigned cmax2
  ,unsigned frnum1
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz
  ,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      const double2 pxy=posxy[p];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p]);
      uint2 cell1,cell2;
      const float fdis1=KerInOutIntpPosCellDist(ps,pla1,cmax1,cell1);
      const float fdis2=KerInOutIntpPosCellDist(ps,pla2,cmax2,cell2);
      const float v000=data[cell1.x + frnum1*cell2.x];
      const float v010=data[cell1.y + frnum1*cell2.x];
      const float v001=data[cell1.x + frnum1*cell2.y];
      const float v011=data[cell1.y + frnum1*cell2.y];
      const float v0x0=(v010-v000)*fdis1+v000;
      const float v0x1=(v011-v001)*fdis1+v001;
      const float vv=((v0x1-v0x0)*fdis2+v0x0);
      const float f=rzfactor[p],ff=(1.f-f);
      const float fv1=f*vv;
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(fv1*vdir.x+ff*v.x, fv1*vdir.y+ff*v.y, fv1*vdir.z+ff*v.z, v.w);
    }
  }
}
//------------------------------------------------------------------------------
/// Interpolate data between positions using a 2-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr2_f3(byte izone
  ,const float3* data,double4 pla1,unsigned cmax1,double4 pla2,unsigned cmax2
  ,unsigned frnum1
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz
  ,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      const double2 pxy=posxy[p];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p]);
      uint2 cell1,cell2;
      const float fdis1=KerInOutIntpPosCellDist(ps,pla1,cmax1,cell1);
      const float fdis2=KerInOutIntpPosCellDist(ps,pla2,cmax2,cell2);
      const float3 v000=data[cell1.x + frnum1*cell2.x];
      const float3 v010=data[cell1.y + frnum1*cell2.x];
      const float3 v001=data[cell1.x + frnum1*cell2.y];
      const float3 v011=data[cell1.y + frnum1*cell2.y];
      const float v0x0_x=(v010.x-v000.x)*fdis1+v000.x;
      const float v0x0_y=(v010.y-v000.y)*fdis1+v000.y;
      const float v0x0_z=(v010.z-v000.z)*fdis1+v000.z;
      const float v0x1_x=(v011.x-v001.x)*fdis1+v001.x;
      const float v0x1_y=(v011.y-v001.y)*fdis1+v001.y;
      const float v0x1_z=(v011.z-v001.z)*fdis1+v001.z;
      const float vvx=((v0x1_x-v0x0_x)*fdis2+v0x0_x);
      const float vvy=((v0x1_y-v0x0_y)*fdis2+v0x0_y);
      const float vvz=((v0x1_z-v0x0_z)*fdis2+v0x0_z);
      const float f=rzfactor[p],ff=(1.f-f);
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(f*vvx+ff*v.x, f*vvy+ff*v.y, f*vvz+ff*v.z, v.w);
    }
  }
}
//==============================================================================
/// Interpolate data between positions using a 2-D mesh data.
//==============================================================================
void RzMeshIntpVelFr2(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3,unsigned frnum1
  ,tplane3d pla1,unsigned cmax1,tplane3d pla2,unsigned cmax2
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop)
{
  if(np){
    dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
    if(data1)KerRzMeshIntpVelFr2_f1 <<<sgrid,SPHBSIZE>>> (izone,Float3(vdir),data1,Double4(pla1),cmax1,Double4(pla2),cmax2,frnum1,np,pini,rzid,rzfactor,posxy,posz,velrhop);
    else     KerRzMeshIntpVelFr2_f3 <<<sgrid,SPHBSIZE>>> (izone,             data3,Double4(pla1),cmax1,Double4(pla2),cmax2,frnum1,np,pini,rzid,rzfactor,posxy,posz,velrhop);
  }
}


//------------------------------------------------------------------------------
/// Interpolate data between positions using a 3-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr3_f1(byte izone,float3 vdir
  ,const float* tdat,double4 pla1,unsigned cmax1,double4 pla2,unsigned cmax2
  ,double4 pla3,unsigned cmax3,unsigned npt1,unsigned npt12
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz
  ,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      const double2 pxy=posxy[p];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p]);
      uint2 cell1,cell2,cell3;
      const float fdis1=KerInOutIntpPosCellDist(ps,pla1,cmax1,cell1);
      const float fdis2=KerInOutIntpPosCellDist(ps,pla2,cmax2,cell2);
      const float fdis3=KerInOutIntpPosCellDist(ps,pla3,cmax3,cell3);
      float resx,resy;
      {
        const unsigned mod3=npt12*cell3.x;
        const float v000=tdat[cell1.x + npt1*cell2.x + mod3];
        const float v100=tdat[cell1.y + npt1*cell2.x + mod3];
        const float v010=tdat[cell1.x + npt1*cell2.y + mod3];
        const float v110=tdat[cell1.y + npt1*cell2.y + mod3];
        const float vx00=(v100-v000)*fdis1+v000;
        const float vx10=(v110-v010)*fdis1+v010;
        resx=(vx10-vx00)*fdis2+vx00;
      }
      {
        const unsigned mod3=npt12*cell3.y;
        const float v000=tdat[cell1.x + npt1*cell2.x + mod3];
        const float v100=tdat[cell1.y + npt1*cell2.x + mod3];
        const float v010=tdat[cell1.x + npt1*cell2.y + mod3];
        const float v110=tdat[cell1.y + npt1*cell2.y + mod3];
        const float vx00=(v100-v000)*fdis1+v000;
        const float vx10=(v110-v010)*fdis1+v010;
        resy=(vx10-vx00)*fdis2+vx00;
      }
      const float vv=((resy-resx)*fdis3+resx);
      const float f=rzfactor[p],ff=(1.f-f);
      const float fv1=f*vv;
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(fv1*vdir.x+ff*v.x, fv1*vdir.y+ff*v.y, fv1*vdir.z+ff*v.z, v.w);
    }
  }
}
//------------------------------------------------------------------------------
/// Interpolate data between positions using a 3-D mesh data.
//------------------------------------------------------------------------------
__global__ void KerRzMeshIntpVelFr3_f3(byte izone
  ,const float3* tdat,double4 pla1,unsigned cmax1,double4 pla2,unsigned cmax2
  ,double4 pla3,unsigned cmax3,unsigned npt1,unsigned npt12
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz
  ,float4* velrhop)
{
  const unsigned cp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of value.
  if(cp<np){
    const unsigned p=cp+pini;
    if(rzid[p]==izone){
      const double2 pxy=posxy[p];
      const double3 ps=make_double3(pxy.x,pxy.y,posz[p]);
      uint2 cell1,cell2,cell3;
      const float fdis1=KerInOutIntpPosCellDist(ps,pla1,cmax1,cell1);
      const float fdis2=KerInOutIntpPosCellDist(ps,pla2,cmax2,cell2);
      const float fdis3=KerInOutIntpPosCellDist(ps,pla3,cmax3,cell3);
      float res0_x,res0_y,res0_z;
      {
        const unsigned mod3=npt12*cell3.x;
        const float3 v000=tdat[cell1.x + npt1*cell2.x + mod3];
        const float3 v100=tdat[cell1.y + npt1*cell2.x + mod3];
        const float3 v010=tdat[cell1.x + npt1*cell2.y + mod3];
        const float3 v110=tdat[cell1.y + npt1*cell2.y + mod3];
        const float vx00_x=(v100.x-v000.x)*fdis1+v000.x;
        const float vx00_y=(v100.y-v000.y)*fdis1+v000.y;
        const float vx00_z=(v100.z-v000.z)*fdis1+v000.z;
        const float vx10_x=(v110.x-v010.x)*fdis1+v010.x;
        const float vx10_y=(v110.y-v010.y)*fdis1+v010.y;
        const float vx10_z=(v110.z-v010.z)*fdis1+v010.z;
        res0_x=(vx10_x-vx00_x)*fdis2+vx00_x;
        res0_y=(vx10_y-vx00_y)*fdis2+vx00_y;
        res0_z=(vx10_z-vx00_z)*fdis2+vx00_z;
      }
      float res1_x,res1_y,res1_z;
      {
        const unsigned mod3=npt12*cell3.y;
        const float3 v000=tdat[cell1.x + npt1*cell2.x + mod3];
        const float3 v100=tdat[cell1.y + npt1*cell2.x + mod3];
        const float3 v010=tdat[cell1.x + npt1*cell2.y + mod3];
        const float3 v110=tdat[cell1.y + npt1*cell2.y + mod3];
        const float vx00_x=(v100.x-v000.x)*fdis1+v000.x;
        const float vx00_y=(v100.y-v000.y)*fdis1+v000.y;
        const float vx00_z=(v100.z-v000.z)*fdis1+v000.z;
        const float vx10_x=(v110.x-v010.x)*fdis1+v010.x;
        const float vx10_y=(v110.y-v010.y)*fdis1+v010.y;
        const float vx10_z=(v110.z-v010.z)*fdis1+v010.z;
        res1_x=(vx10_x-vx00_x)*fdis2+vx00_x;
        res1_y=(vx10_y-vx00_y)*fdis2+vx00_y;
        res1_z=(vx10_z-vx00_z)*fdis2+vx00_z;
      }
      const float vvx=((res1_x-res0_x)*fdis3+res0_x);
      const float vvy=((res1_y-res0_y)*fdis3+res0_y);
      const float vvz=((res1_z-res0_z)*fdis3+res0_z);
      const float f=rzfactor[p],ff=(1.f-f);
      const float4 v=velrhop[p];
      velrhop[p]=make_float4(f*vvx+ff*v.x, f*vvy+ff*v.y, f*vvz+ff*v.z, v.w);
    }
  }
}
//==============================================================================
/// Interpolate data between positions using a 3-D mesh data.
//==============================================================================
void RzMeshIntpVelFr3(byte izone,tfloat3 vdir
  ,const float* data1,const float3* data3,unsigned npt1,unsigned npt12
  ,tplane3d pla1,unsigned cmax1,tplane3d pla2,unsigned cmax2,tplane3d pla3,unsigned cmax3
  ,unsigned np,unsigned pini,const byte* rzid,const float* rzfactor
  ,const double2* posxy,const double* posz,float4* velrhop)
{
  if(np){
    dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
    if(data1)KerRzMeshIntpVelFr3_f1 <<<sgrid,SPHBSIZE>>> (izone,Float3(vdir),data1,Double4(pla1),cmax1,Double4(pla2),cmax2,Double4(pla3),cmax3,npt1,npt12,np,pini,rzid,rzfactor,posxy,posz,velrhop);
    else     KerRzMeshIntpVelFr3_f3 <<<sgrid,SPHBSIZE>>> (izone,             data3,Double4(pla1),cmax1,Double4(pla2),cmax2,Double4(pla3),cmax3,npt1,npt12,np,pini,rzid,rzfactor,posxy,posz,velrhop);
  }
}


//##############################################################################
//# Kernels for JRelaxZone regular.
//##############################################################################
//------------------------------------------------------------------------------
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//------------------------------------------------------------------------------
template <bool order2,bool subdrift> __device__ float KerCalcVelocityX(double x,double z
  ,double kl,double sinhkld,double wpf,double cta,double depth,double framp
  ,double ct2,double sinhkld4,double ctd,double ctd2)
{
  //const double ce=Gravity*WavePeriod/TWOPI*tanh(kl*Depth); //-1st and 2nd order wave celerity.
  //if(order2)vel.x+=3./4.*(PI*WaveHeight/WaveLength)*(PI*WaveHeight/WaveLength)*ce*cosh(2.*kl*(Depth+z))*(cos(4.*PI*f*time-2.*kl*x+2.*InitialPhase))/(sinhkld*sinhkld*sinhkld*sinhkld);
  double vx=(wpf*cosh(kl*(depth+z))*(cos(cta-kl*x))/sinhkld);
  if(order2)vx+=ct2*cosh(2.*kl*(depth+z))*(cos(2.*cta-2.*kl*x))/sinhkld4;
  if(subdrift)vx-=ctd*cosh(ctd2*(depth+z));
  return(float(vx*framp));
}

//------------------------------------------------------------------------------
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//------------------------------------------------------------------------------
template <bool order2> __device__ float KerCalcVelocityZ(double x,double z
  ,double kl,double sinhkld,double wpf,double cta,double depth,double framp
  ,double ct2,double sinhkld4)
{
  //const double ce=Gravity*WavePeriod/TWOPI*tanh(kl*Depth); //-1st and 2nd order wave celerity.
  //if(order2)vel.z-=3./4.*(PI*WaveHeight/WaveLength)*(PI*WaveHeight/WaveLength)*ce*sinh(2.*kl*(Depth+z))*(sin(4.*PI*f*time-2.*kl*x+2.*InitialPhase))/(sinhkld*sinhkld*sinhkld*sinhkld);
  double vz=(wpf*sinh(kl*(depth+z))*(sin(cta-kl*x))/sinhkld);
  if(order2)vz+=ct2*sinh(2.*kl*(depth+z))*(sin(2.*cta-2.*kl*x))/sinhkld4;
  return(-float(vz*framp));
}

//------------------------------------------------------------------------------
/// Sets velocity of fluid to generate waves.
//------------------------------------------------------------------------------
template <bool order2,bool subdrift> __global__ void KerSetFluidVel(unsigned n
  ,unsigned pini,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double timewave,double swl,double kl,double sinhkld
  ,double wpf,double cta,double depth,double framp
  ,double ct2,double sinhkld4
  ,double ctd,double ctd2,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp
  ,float4* velrhop)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x;
  if(p<n){
    const unsigned p1=p+pini;
    if(idp==NULL || idp[p1]>=fluidbeginidp){//-Ignore floating particles.
      const double px=posxy[p1].x-centerx;
      const double vdis=px/widthhalf;
      if(vdis>=-1 && vdis<=1){
        //const float f=((tanh((vdis+FunAlpha)*FunBeta)-tanh((vdis-FunAlpha)*FunBeta)) - (tanh((1+FunAlpha)*FunBeta)-tanh((1-FunAlpha)*FunBeta))) / ((tanh(FunAlpha*FunBeta)-tanh(-FunAlpha*FunBeta)) - (tanh((1+FunAlpha)*FunBeta) - tanh((1-FunAlpha)*FunBeta)));
        const double f=(( tanh((vdis+falpha)*fbeta) - tanh((vdis-falpha)*fbeta) ) - fsub) / fdiv;
        //const double f=cos(vdis*PIHALF);
        const double fx=f*coeffx;
        const double fz=f*coeffz;
        const double pzd=posz[p1]-swl;
        double vtx=KerCalcVelocityX<order2,subdrift>(px,pzd,kl,sinhkld,wpf,cta,depth,framp,ct2,sinhkld4,ctd,ctd2);
        double vtz=KerCalcVelocityZ<order2>(px,pzd,kl,sinhkld,wpf,cta,depth,framp,ct2,sinhkld4);
        float4 v=velrhop[p1];
        v.x=float(fx*vtx+(1.-fx)*v.x);
        v.z=float(fz*vtz+(1.-fz)*v.z);
        velrhop[p1]=v;
      }
    }
  }
}

//==============================================================================
/// Sets velocity of fluid to generate waves.
//==============================================================================
void SetFluidVel(unsigned n,unsigned pini,bool order2,bool subdrift
  ,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double timewave,double swl,double kl,double sinhkld
  ,double wpf,double cta,double depth,double framp
  ,double ct2,double sinhkld4
  ,double ctd,double ctd2,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop)
{
  if(n){
    const dim3 sgrid=GetSimpleGridSize(n,WAVEBSIZE);
    if(!subdrift){ const bool sdrift=false;
      if(!order2)KerSetFluidVel<false,sdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,timewave,swl,kl,sinhkld,wpf,cta,depth,framp,ct2,sinhkld4,ctd,ctd2,fluidbeginidp,posxy,posz,idp,velrhop);
      else       KerSetFluidVel<true ,sdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,timewave,swl,kl,sinhkld,wpf,cta,depth,framp,ct2,sinhkld4,ctd,ctd2,fluidbeginidp,posxy,posz,idp,velrhop);
    }
    else{          const bool sdrift=true;
      if(!order2)KerSetFluidVel<false,sdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,timewave,swl,kl,sinhkld,wpf,cta,depth,framp,ct2,sinhkld4,ctd,ctd2,fluidbeginidp,posxy,posz,idp,velrhop);
      else       KerSetFluidVel<true ,sdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,timewave,swl,kl,sinhkld,wpf,cta,depth,framp,ct2,sinhkld4,ctd,ctd2,fluidbeginidp,posxy,posz,idp,velrhop);
    }
  }
}


//##############################################################################
//# Kernels for JRelaxZone irregular.
//##############################################################################
//------------------------------------------------------------------------------
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//------------------------------------------------------------------------------
__device__ double2 KerCalcVelxzSpectrum(double x,double z,double timewave
  ,double depth,unsigned wavecount
  ,const double* wavekl,const double* waveamp,const double* wavefang
  ,const double* wavephase)
{
  double vx=0,vz=0;
  for(unsigned c=0;c<wavecount;c++){
    const double kl=wavekl[c];  //-Wave number.
    const double wf=wavefang[c];
    const double waf=waveamp[c]*wf;
    const double wft=wf*timewave-kl*x-wavephase[c];
    const double sinhkld=sinh(kl*depth);
    const double kldz=kl*(depth+z);
    vx+=waf*cosh(kldz)*(cos(wft))/sinhkld;
    vz-=waf*sinh(kldz)*(sin(wft))/sinhkld;
  }
  double2 vel=make_double2(vx,vz);
  return(vel);
}

//------------------------------------------------------------------------------
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y depth_z la distancia al fondo.
//------------------------------------------------------------------------------
template <byte subdriftmode> __device__ float KerCalcDriftX(double depth_z
  ,double fun,double ctd,double ctd2,double ctd_2,double ctd2_2)
{
  float corr=0;
  if(subdriftmode==1)corr=float(ctd*cosh(ctd2*(depth_z)));
  if(subdriftmode==2){
    const double corr0=ctd  *cosh(ctd2  *(depth_z));
    const double corr1=ctd_2*cosh(ctd2_2*(depth_z));
    corr=float(corr1*fun+corr*(1.f-fun));
  }
  return(corr);
}

//------------------------------------------------------------------------------
/// Sets velocity of fluid to generate irregular waves.
//------------------------------------------------------------------------------
template <byte subdriftmode> __global__ void KerSetFluidVelSpectrumSub(unsigned n
  ,unsigned pini,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double timewave,double swl,double depth,double framp,unsigned wavecount
  ,const double* wavekl,const double* waveamp,const double* wavefang
  ,const double* wavephase,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop
  ,double fun,double ctd,double ctd2,double ctd_2,double ctd2_2)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x;
  if(p<n){
    const unsigned p1=p+pini;
    if(idp==NULL || idp[p1]>=fluidbeginidp){//-Ignore floating particles.
      const double px=posxy[p1].x-centerx;
      const double vdis=px/widthhalf;
      if(vdis>=-1 && vdis<=1){
        //const float f=((tanh((vdis+FunAlpha)*FunBeta)-tanh((vdis-FunAlpha)*FunBeta)) - (tanh((1+FunAlpha)*FunBeta)-tanh((1-FunAlpha)*FunBeta))) / ((tanh(FunAlpha*FunBeta)-tanh(-FunAlpha*FunBeta)) - (tanh((1+FunAlpha)*FunBeta) - tanh((1-FunAlpha)*FunBeta)));
        const double f=(( tanh((vdis+falpha)*fbeta) - tanh((vdis-falpha)*fbeta) ) - fsub) / fdiv;
        //const double f=cos(vdis*PIHALF);
        const double fx=f*coeffx;
        const double fz=f*coeffz;
        const double pzd=posz[p1]-swl;
        double2 vel=KerCalcVelxzSpectrum(px,pzd,timewave,depth,wavecount,wavekl,waveamp,wavefang,wavephase);
        if(subdriftmode!=0)vel.x-=KerCalcDriftX<subdriftmode>(depth+pzd,fun,ctd,ctd2,ctd_2,ctd2_2);
        //-Applies the initial ramp to theoretical velocity.
        vel.x*=framp;
        vel.y*=framp;
        //-Upadates velocity of particles using function(alfa,beta).
        float4 v=velrhop[p1];
        v.x=float(fx*double(vel.x)+(1.-fx)*v.x);
        v.z=float(fz*double(vel.y)+(1.-fz)*v.z);
        velrhop[p1]=v;
      }
    }
  }
}

//==============================================================================
/// Sets velocity of fluid to generate irregular waves.
//==============================================================================
void SetFluidVelSpectrumSub(unsigned n,unsigned pini
  ,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double timewave,double swl,double depth,double framp,unsigned wavecount
  ,const double* wavekl,const double* waveamp,const double* wavefang
  ,const double* wavephase,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop
  ,bool subdrift,double fun,double ctd,double ctd2,double ctd_2,double ctd2_2)
{
  if(n){
    const dim3 sgrid=GetSimpleGridSize(n,WAVEBSIZE);
    if(!subdrift)KerSetFluidVelSpectrumSub<0> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,timewave,swl,depth,framp,wavecount,wavekl,waveamp,wavefang,wavephase,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2);
    else{
      if(!fun)KerSetFluidVelSpectrumSub<1> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,timewave,swl,depth,framp,wavecount,wavekl,waveamp,wavefang,wavephase,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2);
      else    KerSetFluidVelSpectrumSub<2> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,timewave,swl,depth,framp,wavecount,wavekl,waveamp,wavefang,wavephase,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2);
    }
  }
}


//##############################################################################
//# Kernels for JRelaxZone using external velocity data (SWASH).
//##############################################################################
//------------------------------------------------------------------------------
// Devuelve datos de interpolacion en X, Y o Z.
//------------------------------------------------------------------------------
__device__ void KerGetInterpolationData(double pos,double posmin,double dp
  ,unsigned np1,unsigned& cx,double& fx)
{
  double dx=(pos>posmin? pos-posmin: 0);
  cx=unsigned(dx/dp);
  if(cx>np1){ cx=np1; dx=0; } else dx-=dp*cx;
  fx=dx/dp;
}

//------------------------------------------------------------------------------
// Devuelve la velocidad en un punto por interpolacion de velocidades externas.
//------------------------------------------------------------------------------
template <bool usevelz> __device__ double2 KerCalcVelocityExternalXZ(double x
  ,double y,double z
  ,double pxmin,double pymin,double pzmin
  ,double dpx,double dpy,double dpz
  ,unsigned npx1,unsigned npy1,unsigned npz1
  ,const double* velx,const double* velz)
{
  double2 vel=make_double2(0,0);
  //-Obtiene datos de interpolacion en X, Y, Z.
  unsigned cx=0,cy=0,cz=0;
  double fx=0,fy=0,fz=0;
  if(npx1)KerGetInterpolationData(x,pxmin,dpx,npx1,cx,fx);
  if(npy1)KerGetInterpolationData(y,pymin,dpy,npy1,cy,fy);
  if(npz1)KerGetInterpolationData(z,pzmin,dpz,npz1,cz,fz);
  const unsigned npx=npx1+1;
  const unsigned npz=npz1+1;
  const unsigned npxz=npx*npz;
  const unsigned p000=cy*npxz+cx*npz+cz;
  const unsigned p100=(cx<npx1? p000+npz: p000);
  const unsigned p001=(cz<npz1? p000+1:   p000);
  const unsigned p101=(cx<npx1? p001+npz: p001);
  const unsigned p010=(cy<npy1? p000+npxz: p000);
  const unsigned p110=(cy<npy1? p100+npxz: p100);
  const unsigned p011=(cy<npy1? p001+npxz: p001);
  const unsigned p111=(cy<npy1? p101+npxz: p101);
  //-Interpolacion de velocidad X.
  const double v000=fz*velx[p001]+(1.-fz)*velx[p000];
  const double v100=(npx1? fz*velx[p101]+(1.-fz)*velx[p100]: v000);
  const double v010=(npy1? fz*velx[p011]+(1.-fz)*velx[p010]: v000);
  const double v110=(npy1? fz*velx[p111]+(1.-fz)*velx[p110]: v100);
  const double v00=(npx1? fx*(v100-v000)+v000: v000);
  const double v01=(npx1? fx*(v110-v010)+v010: v010);
  vel.x=(npy1? fy*(v01-v00)+v00: v00);
  //-Interpolacion de velocidad Z.
  if(usevelz){
    const double v000=fz*velz[p001]+(1.-fz)*velz[p000];
    const double v100=(npx1? fz*velz[p101]+(1.-fz)*velz[p100]: v000);
    const double v010=(npy1? fz*velz[p011]+(1.-fz)*velz[p010]: v000);
    const double v110=(npy1? fz*velz[p111]+(1.-fz)*velz[p110]: v100);
    const double v00=(npx1? fx*(v100-v000)+v000: v000);
    const double v01=(npx1? fx*(v110-v010)+v010: v010);
    vel.y=(npy1? fy*(v01-v00)+v00: v00);
  }
  return(vel);
}

//------------------------------------------------------------------------------
/// Sets velocity of fluid to generate waves with external velocity data (SWASH).
//------------------------------------------------------------------------------
template<bool usevelz,byte subdriftmode> __global__ void KerSetFluidVelExternal(
  unsigned n,unsigned pini,double centerx,float widthhalf,float coeffx,float coeffz
  ,double falpha,double fbeta,double fsub,double fdiv
  ,double pxmin,double pymin,double pzmin
  ,double dpx,double dpy,double dpz
  ,unsigned npx1,unsigned npy1,unsigned npz1
  ,const double* velx,const double* velz
  ,unsigned fluidbeginidp
  ,const double2* posxy,const double* posz,const unsigned* idp,float4* velrhop
  ,double fun,double ctd,double ctd2,double ctd_2,double ctd2_2,double bottom)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x;
  if(p<n){
    const unsigned p1=p+pini;
    if(idp==NULL || idp[p1]>=fluidbeginidp){//-Ignore floating particles.
      const double2 psxy=posxy[p1];
      const double px=psxy.x-centerx;
      const double vdis=px/widthhalf;
      if(vdis>=-1 && vdis<=1){
        //const float f=((tanh((vdis+FunAlpha)*FunBeta)-tanh((vdis-FunAlpha)*FunBeta)) - (tanh((1+FunAlpha)*FunBeta)-tanh((1-FunAlpha)*FunBeta))) / ((tanh(FunAlpha*FunBeta)-tanh(-FunAlpha*FunBeta)) - (tanh((1+FunAlpha)*FunBeta) - tanh((1-FunAlpha)*FunBeta)));
        const double f=(( tanh((vdis+falpha)*fbeta) - tanh((vdis-falpha)*fbeta) ) - fsub) / fdiv;
        //const double f=cos(vdis*PIHALF);
        const double fx=f*coeffx;
        const double fz=f*coeffz;
        const double psz=posz[p1];
        double2 vtxz=KerCalcVelocityExternalXZ<usevelz>(psxy.x,psxy.y,psz,pxmin,pymin,pzmin,dpx,dpy,dpz,npx1,npy1,npz1,velx,velz);
        if(subdriftmode!=0)vtxz.x-=KerCalcDriftX<subdriftmode>(psz-bottom,fun,ctd,ctd2,ctd_2,ctd2_2);
        float4 v=velrhop[p1];
        v.x=float(fx*vtxz.x+(1.-fx)*v.x);
        v.z=float(fz*vtxz.y+(1.-fz)*v.z);
        velrhop[p1]=v;
      }
    }
  }
}

//==============================================================================
/// Sets velocity of fluid to generate waves with external velocity data (SWASH).
//==============================================================================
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
  ,double bottom)
{
  if(n){
    const dim3 sgrid=GetSimpleGridSize(n,WAVEBSIZE);
    if(!subdrift){ const byte tdrift=0;
      if(!coeffz || !velz)KerSetFluidVelExternal<false,tdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,pxmin,pymin,pzmin,dpx,dpy,dpz,npx1,npy1,npz1,velx,velz,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2,bottom);
      else                KerSetFluidVelExternal<true ,tdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,pxmin,pymin,pzmin,dpx,dpy,dpz,npx1,npy1,npz1,velx,velz,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2,bottom);
    }
    else if(!fun){ const byte tdrift=1;
      if(!coeffz || !velz)KerSetFluidVelExternal<false,tdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,pxmin,pymin,pzmin,dpx,dpy,dpz,npx1,npy1,npz1,velx,velz,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2,bottom);
      else                KerSetFluidVelExternal<true ,tdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,pxmin,pymin,pzmin,dpx,dpy,dpz,npx1,npy1,npz1,velx,velz,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2,bottom);
    }
    else{          const byte tdrift=2;
      if(!coeffz || !velz)KerSetFluidVelExternal<false,tdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,pxmin,pymin,pzmin,dpx,dpy,dpz,npx1,npy1,npz1,velx,velz,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2,bottom);
      else                KerSetFluidVelExternal<true ,tdrift> <<<sgrid,WAVEBSIZE>>> (n,pini,centerx,widthhalf,coeffx,coeffz,falpha,fbeta,fsub,fdiv,pxmin,pymin,pzmin,dpx,dpy,dpz,npx1,npy1,npz1,velx,velz,fluidbeginidp,posxy,posz,idp,velrhop,fun,ctd,ctd2,ctd_2,ctd2_2,bottom);
    }
  }
}


//##############################################################################
//# Kernels for JRelaxZoneDrift.
//##############################################################################
//------------------------------------------------------------------------------
// Reduccion mediante suma de valores unsigned en memoria shared para un warp.
//------------------------------------------------------------------------------
template <unsigned blockSize> __device__ void KerReduSumUintWarp(volatile unsigned* sddat,unsigned tid){
  if(blockSize>=64)sddat[tid]+=sddat[tid+32];
  if(blockSize>=32)sddat[tid]+=sddat[tid+16];
  if(blockSize>=16)sddat[tid]+=sddat[tid+8];
  if(blockSize>=8) sddat[tid]+=sddat[tid+4];
  if(blockSize>=4) sddat[tid]+=sddat[tid+2];
  if(blockSize>=2) sddat[tid]+=sddat[tid+1];
}

//------------------------------------------------------------------------------
// Cuenta numero de particulas fluid entre xmin y xmax. El resultado se guarda
// en res[] por bloque.
//------------------------------------------------------------------------------
template <unsigned blockSize> __global__ void KerComputeDrift(unsigned n
  ,unsigned pini,double xmin,double xmax,const double2* posxy
  ,const typecode* code,unsigned* res)
{
  extern __shared__ unsigned shcount[];
  const unsigned tid=threadIdx.x;
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x;
  shcount[tid]=0;
  __syncthreads();
  if(p<n){
    const unsigned p1=p+pini;
    const double px=posxy[p1].x;
    if(xmin<=px && px<xmax){
      if(KerIsNormalFluid(code,p1))shcount[tid]=1;
    }
  }
  __syncthreads();
  if(blockSize>=512){ if(tid<256)shcount[tid]+=shcount[tid+256];  __syncthreads(); }
  if(blockSize>=256){ if(tid<128)shcount[tid]+=shcount[tid+128];  __syncthreads(); }
  if(blockSize>=128){ if(tid<64) shcount[tid]+=shcount[tid+64];   __syncthreads(); }
  if(tid<32)KerReduSumUintWarp<blockSize>(shcount,tid);
  if(tid==0)res[blockIdx.x]=shcount[0];
}

//==============================================================================
// Computes drift on CPU. Counts fluid particles between xmin and xmax.
//==============================================================================
unsigned ComputeDrift(unsigned n,unsigned pini,double xmin,double xmax
  ,const double2* posxy,const typecode* code)
{
  unsigned ret=0;
  if(n){
    const dim3 sgrid=GetSimpleGridSize(n,WAVEBSIZE);
    const unsigned smemSize=sizeof(unsigned)*WAVEBSIZE;
    const unsigned nblocks=sgrid.x*sgrid.y;
    //-Allocates memory on GPU.
    unsigned* res=NULL;
    size_t size=sizeof(unsigned)*(nblocks+curedus::GetAuxSize_ReduSumUint(nblocks));
    cudaMalloc((void**)&res,size);
    //-Compute drift.
    KerComputeDrift<WAVEBSIZE><<<sgrid,WAVEBSIZE,smemSize>>>(n,pini,xmin,xmax,posxy,code,res);
    ret=curedus::ReduSumUint(nblocks,0,res,res+nblocks);
    //-Frees memory on GPU.
    cudaFree(res);
  }
  return(ret);
}


}


