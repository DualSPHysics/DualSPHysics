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

/// \file JSphGpu_ker.cu \brief Implements functions and CUDA kernels for the Particle Interaction and System Update.

#include "JSphGpu_ker.h"
#include "Functions.h"
#include "FunctionsCuda.h"
#include "JLog2.h"
#include <cfloat>
#include <math_constants.h>
//:#include "JDgKerPrint.h"
//:#include "JDgKerPrint_ker.h"

#pragma warning(disable : 4267) //Cancels "warning C4267: conversion from 'size_t' to 'int', possible loss of data"
#pragma warning(disable : 4244) //Cancels "warning C4244: conversion from 'unsigned __int64' to 'unsigned int', possible loss of data"
#pragma warning(disable : 4503) //Cancels "warning C4503: decorated name length exceeded, name was truncated"
#include <thrust/device_vector.h>
#include <thrust/sort.h>
#include <thrust/gather.h>   //<vs_flexstruc>
#include <thrust/logical.h>  //<vs_flexstruc>
#include <thrust/count.h>    //<vs_flexstruc>

__constant__ StCteInteraction CTE;
#define CTE_AVAILABLE

namespace cusph{
#include "FunctionsBasic_iker.h"
#include "FunctionsMath_iker.h"
#include "FunctionsGeo3d_iker.h"
#include "FunSphKernel_iker.h"
#include "FunSphEos_iker.h"
#include "JCellSearch_iker.h"


//==============================================================================
/// Reduction using maximum of float values in shared memory for a warp.
/// Reduccion mediante maximo de valores float en memoria shared para un warp.
//==============================================================================
template <unsigned blockSize> __device__ void KerReduMaxFloatWarp(
  volatile float* sdat,unsigned tid)
{
  if(blockSize>=64)sdat[tid]=max(sdat[tid],sdat[tid+32]);
  if(blockSize>=32)sdat[tid]=max(sdat[tid],sdat[tid+16]);
  if(blockSize>=16)sdat[tid]=max(sdat[tid],sdat[tid+8]);
  if(blockSize>=8)sdat[tid]=max(sdat[tid],sdat[tid+4]);
  if(blockSize>=4)sdat[tid]=max(sdat[tid],sdat[tid+2]);
  if(blockSize>=2)sdat[tid]=max(sdat[tid],sdat[tid+1]);
}

//==============================================================================
/// Accumulates the maximum of n values of array dat[], storing the result in 
/// the beginning of res[].(Many positions of res[] are used as blocks, 
/// storing the final result in res[0]).
///
/// Acumula el maximo de n valores del vector dat[], guardando el resultado al 
/// principio de res[] (Se usan tantas posiciones del res[] como bloques, 
/// quedando el resultado final en res[0]).
//==============================================================================
template <unsigned blockSize> __global__ void KerReduMaxFloat(unsigned n
  ,unsigned ini,const float* dat,float* res)
{
  extern __shared__ float sdat[];
  unsigned tid=threadIdx.x;
  unsigned c=blockIdx.x*blockDim.x + threadIdx.x;
  sdat[tid]=(c<n? dat[c+ini]: -FLT_MAX);
  __syncthreads();
  if(blockSize>=512){ if(tid<256)sdat[tid]=max(sdat[tid],sdat[tid+256]);  __syncthreads(); }
  if(blockSize>=256){ if(tid<128)sdat[tid]=max(sdat[tid],sdat[tid+128]);  __syncthreads(); }
  if(blockSize>=128){ if(tid<64) sdat[tid]=max(sdat[tid],sdat[tid+64]);   __syncthreads(); }
  if(tid<32)KerReduMaxFloatWarp<blockSize>(sdat,tid);
  if(tid==0)res[blockIdx.x]=sdat[0];
}

//==============================================================================
/// Returns the maximum of an array, using resu[] as auxiliar array.
/// Size of resu[] must be >= a (N/SPHBSIZE+1)+(N/(SPHBSIZE*SPHBSIZE)+SPHBSIZE)
///
/// Devuelve el maximo de un vector, usando resu[] como vector auxiliar. El tamanho
/// de resu[] debe ser >= a (N/SPHBSIZE+1)+(N/(SPHBSIZE*SPHBSIZE)+SPHBSIZE)
//==============================================================================
float ReduMaxFloat(unsigned ndata,unsigned inidata,float* data,float* resu){
  float resf=0;
  if(ndata>=1){
    unsigned n=ndata,ini=inidata;
    unsigned smemSize=SPHBSIZE*sizeof(float);
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    unsigned n_blocks=sgrid.x*sgrid.y;
    float* dat=data;
    float* resu1=resu;
    float* resu2=resu+n_blocks;
    float* res=resu1;
    while(n>1){
      KerReduMaxFloat<SPHBSIZE><<<sgrid,SPHBSIZE,smemSize>>>(n,ini,dat,res);
      n=n_blocks; ini=0;
      sgrid=GetSimpleGridSize(n,SPHBSIZE);  
      n_blocks=sgrid.x*sgrid.y;
      if(n>1){
        dat=res; res=(dat==resu1? resu2: resu1); 
      }
    }
    if(ndata>1)cudaMemcpy(&resf,res,sizeof(float),cudaMemcpyDeviceToHost);
    else cudaMemcpy(&resf,data,sizeof(float),cudaMemcpyDeviceToHost);
  }
  //else{//-Using Thrust library is slower than ReduMasFloat() with ndata < 5M.
  //  thrust::device_ptr<float> dev_ptr(data);
  //  resf=thrust::reduce(dev_ptr,dev_ptr+ndata,-FLT_MAX,thrust::maximum<float>());
  //}
  return(resf);
}

//==============================================================================
/// Accumulates the sum of n values of array dat[], storing the result in 
/// the beginning of res[].(Many positions of res[] are used as blocks, 
/// storing the final result in res[0]).
///
/// Acumula la suma de n valores del vector dat[].w, guardando el resultado al 
/// principio de res[] (Se usan tantas posiciones del res[] como bloques, 
/// quedando el resultado final en res[0]).
//==============================================================================
template <unsigned blockSize> __global__ void KerReduMaxFloat_w(unsigned n
  ,unsigned ini,const float4* dat,float* res)
{
  extern __shared__ float sdat[];
  unsigned tid=threadIdx.x;
  unsigned c=blockIdx.x*blockDim.x + threadIdx.x;
  sdat[tid]=(c<n? dat[c+ini].w: -FLT_MAX);
  __syncthreads();
  if(blockSize>=512){ if(tid<256)sdat[tid]=max(sdat[tid],sdat[tid+256]);  __syncthreads(); }
  if(blockSize>=256){ if(tid<128)sdat[tid]=max(sdat[tid],sdat[tid+128]);  __syncthreads(); }
  if(blockSize>=128){ if(tid<64) sdat[tid]=max(sdat[tid],sdat[tid+64]);   __syncthreads(); }
  if(tid<32)KerReduMaxFloatWarp<blockSize>(sdat,tid);
  if(tid==0)res[blockIdx.x]=sdat[0];
}

//==============================================================================
/// Returns the maximum of an array, using resu[] as auxiliar array.
/// Size of resu[] must be >= a (N/SPHBSIZE+1)+(N/(SPHBSIZE*SPHBSIZE)+SPHBSIZE).
///
/// Devuelve el maximo de la componente w de un vector float4, usando resu[] como 
/// vector auxiliar. El tamanho de resu[] debe ser >= a (N/SPHBSIZE+1)+(N/(SPHBSIZE*SPHBSIZE)+SPHBSIZE).
//==============================================================================
float ReduMaxFloat_w(unsigned ndata,unsigned inidata,float4* data,float* resu){
  unsigned n=ndata,ini=inidata;
  unsigned smemSize=SPHBSIZE*sizeof(float);
  dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
  unsigned n_blocks=sgrid.x*sgrid.y;
  float* dat=NULL;
  float* resu1=resu;
  float* resu2=resu+n_blocks;
  float* res=resu1;
  while(n>1){
    if(!dat)KerReduMaxFloat_w<SPHBSIZE><<<sgrid,SPHBSIZE,smemSize>>>(n,ini,data,res);
    else KerReduMaxFloat<SPHBSIZE><<<sgrid,SPHBSIZE,smemSize>>>(n,ini,dat,res);
    n=n_blocks; ini=0;
    sgrid=GetSimpleGridSize(n,SPHBSIZE);  
    n_blocks=sgrid.x*sgrid.y;
    if(n>1){
      dat=res; res=(dat==resu1? resu2: resu1); 
    }
  }
  float resf;
  if(ndata>1)cudaMemcpy(&resf,res,sizeof(float),cudaMemcpyDeviceToHost);
  else{
    float4 resf4;
    cudaMemcpy(&resf4,data,sizeof(float4),cudaMemcpyDeviceToHost);
    resf=resf4.w;
  }
  return(resf);
}

//==============================================================================
/// Stores constants for the GPU interaction.
/// Graba constantes para la interaccion a la GPU.
//==============================================================================
void CteInteractionUp(const StCteInteraction* cte){
  cudaMemcpyToSymbol(CTE,cte,sizeof(StCteInteraction));
}

//------------------------------------------------------------------------------
/// Initialises array with the indicated value.
/// Inicializa array con el valor indicado.
//------------------------------------------------------------------------------
__global__ void KerInitArray(unsigned n,float3* v,float3 value)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n)v[p]=value;
}

//==============================================================================
/// Initialises array with the indicated value.
/// Inicializa array con el valor indicado.
//==============================================================================
void InitArray(unsigned n,float3* v,tfloat3 value){
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerInitArray <<<sgrid,SPHBSIZE>>> (n,v,Float3(value));
  }
}

//------------------------------------------------------------------------------
/// Sets v[].y to zero.
/// Pone v[].y a cero.
//------------------------------------------------------------------------------
__global__ void KerResety(unsigned n,unsigned ini,float3* v)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n)v[p+ini].y=0;
}

//==============================================================================
/// Sets v[].y to zero.
/// Pone v[].y a cero.
//==============================================================================
void Resety(unsigned n,unsigned ini,float3* v){
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerResety <<<sgrid,SPHBSIZE>>> (n,ini,v);
  }
}

//------------------------------------------------------------------------------
/// Calculates module^2 of ace.
//------------------------------------------------------------------------------
__global__ void KerComputeAceMod(unsigned n,const float3* ace,float* acemod)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const float3 r=ace[p];
    acemod[p]=r.x*r.x+r.y*r.y+r.z*r.z;
  }
}

//==============================================================================
/// Calculates module^2 of ace.
//==============================================================================
void ComputeAceMod(unsigned n,const float3* ace,float* acemod){
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeAceMod <<<sgrid,SPHBSIZE>>> (n,ace,acemod);
  }
}

//------------------------------------------------------------------------------
/// Calculates module^2 of ace, comprobando que la particula sea normal.
/// Uses zero for periodic particles.
//------------------------------------------------------------------------------
__global__ void KerComputeAceMod(unsigned n,const typecode* code
  ,const float3* ace,float* acemod)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const typecode rcod=code[p];
    const float3 r=(CODE_IsNormal(rcod) && !CODE_IsFluidInout(rcod) && !CODE_IsFluidBuffer(rcod)? ace[p]: make_float3(0,0,0));  //<vs_vrres
    acemod[p]=r.x*r.x+r.y*r.y+r.z*r.z;
  }
}

//==============================================================================
/// Calculates module^2 of ace, comprobando que la particula sea normal.
/// Uses zero for periodic particles.
//==============================================================================
void ComputeAceMod(unsigned n,const typecode* code,const float3* ace
  ,float* acemod)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeAceMod <<<sgrid,SPHBSIZE>>> (n,code,ace,acemod);
  }
}

//<vs_divclean_ini>
//##############################################################################
//# Kernels for the DivClean calculation.
//##############################################################################
//------------------------------------------------------------------------------
/// Calculates cspsiclean values after particle interaction (only normal fluid 
/// particles).
//------------------------------------------------------------------------------
template <unsigned blockSize> __global__ void KerPsiComputeMaxValues(unsigned n
  ,float divcleankp,const typecode* code,const float4* velrho,float* cspsiclean)
{
  extern __shared__ float sdat[];
  const unsigned tid=threadIdx.x;
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  float cspsi=-FLT_MAX;
  if(p<n){
    const typecode rcod=(code? code[p]: 0);
    if(!code || (CODE_IsNormal(rcod) && CODE_IsFluid(rcod))){
      const float rhop1=velrho[p].w;
      const float pressp1=cufsph::ComputePressCte(rhop1);
      const float cs1=divcleankp*sqrt(fabs(pressp1/rhop1));
      cspsi=cs1;
    }
  }
  sdat[tid]=cspsi;
  __syncthreads();
  if(blockSize>=512){ if(tid<256)sdat[tid]=max(sdat[tid],sdat[tid+256]);  __syncthreads(); }
  if(blockSize>=256){ if(tid<128)sdat[tid]=max(sdat[tid],sdat[tid+128]);  __syncthreads(); }
  if(blockSize>=128){ if(tid<64) sdat[tid]=max(sdat[tid],sdat[tid+64]);   __syncthreads(); }
  if(tid<32)KerReduMaxFloatWarp<blockSize>(sdat,tid);
  if(tid==0)cspsiclean[blockIdx.x]=sdat[0];
}

//==============================================================================
/// Calculates cspsiclean values after particle interaction (only normal fluid 
/// particles).
//==============================================================================
unsigned PsiComputeMaxValues(unsigned n,float divcleankp,const typecode* code
  ,const float4* velrho,float* cspsiclean,cudaStream_t stm)
{
  unsigned n_blocks=0;
  if(n){
    const unsigned smemSize=SPHBSIZE*sizeof(float);
    const dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    n_blocks=sgrid.x*sgrid.y;
    KerPsiComputeMaxValues<SPHBSIZE> <<<sgrid,SPHBSIZE,smemSize,stm>>> 
      (n,divcleankp,code,velrho,cspsiclean);
  }
  return(n_blocks);
}
//<vs_divclean_end>


//##############################################################################
//# Other kernels...
//# Otros kernels...
//##############################################################################
//------------------------------------------------------------------------------
/// Calculates module^2 of vel.
//------------------------------------------------------------------------------
__global__ void KerComputeVelMod(unsigned n,const float4* vel,float* velmod)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const float4 r=vel[p];
    velmod[p]=r.x*r.x+r.y*r.y+r.z*r.z;
  }
}

//==============================================================================
/// Calculates module^2 of vel.
//==============================================================================
void ComputeVelMod(unsigned n,const float4* vel,float* velmod){
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeVelMod <<<sgrid,SPHBSIZE>>> (n,vel,velmod);
  }
}


//##############################################################################
//# Kernels para cambiar la posicion.
//# Kernels for changing the position.
//##############################################################################
//------------------------------------------------------------------------------
/// Updates pos, dcell and code from the indicated displacement.
/// The code may be CODE_OUTRHO because in ComputeStepVerlet / Symplectic this is evaluated
/// and is executed before ComputeStepPos.
/// Checks limits depending on maprealposmin and maprealsize, this is valid 
/// for single-GPU because maprealpos and domrealpos are equal. For multi-gpu it is
/// important to mark particles that leave the domain without leaving the map.
///
/// Actualiza pos, dcell y code a partir del desplazamiento indicado.
/// Code puede ser CODE_OUTRHO pq en ComputeStepVerlet/Symplectic se evalua esto 
/// y se ejecuta antes que ComputeStepPos.
/// Comprueba los limites en funcion de maprealposmin y maprealsize esto es valido
/// para single-gpu pq domrealpos y maprealpos son iguales. Para multi-gpu seria 
/// necesario marcar las particulas q salgan del dominio sin salir del mapa.
//------------------------------------------------------------------------------
template<bool periactive> __device__ void KerUpdatePos(
  double2 rxy,double rz,double movx,double movy,double movz
  ,bool outrho,unsigned p,double2* posxy,double* posz,unsigned* dcell
  ,typecode* code)
{
  //-Checks validity of displacement. | Comprueba validez del desplazamiento.
  const bool outmov=(fmaxf(fabsf(float(movx)),fmaxf(fabsf(float(movy)),fabsf(float(movz))))>CTE.movlimit);
  //-Applies diplacement.
  double3 rpos=make_double3(rxy.x,rxy.y,rz);
  rpos.x+=movx; rpos.y+=movy; rpos.z+=movz;
  //-Checks limits of real domain. | Comprueba limites del dominio reales.
  double dx=rpos.x-CTE.maprealposminx;
  double dy=rpos.y-CTE.maprealposminy;
  double dz=rpos.z-CTE.maprealposminz;
  bool out=(dx!=dx || dy!=dy || dz!=dz || dx<0 || dy<0 || dz<0 || dx>=CTE.maprealsizex || dy>=CTE.maprealsizey || dz>=CTE.maprealsizez);
  if(periactive && out){
    bool xperi=(CTE.periactive&1),yperi=(CTE.periactive&2),zperi=(CTE.periactive&4);
    if(xperi){
      if(dx<0)                { dx-=CTE.xperincx; dy-=CTE.xperincy; dz-=CTE.xperincz; }
      if(dx>=CTE.maprealsizex){ dx+=CTE.xperincx; dy+=CTE.xperincy; dz+=CTE.xperincz; }
    }
    if(yperi){
      if(dy<0)                { dx-=CTE.yperincx; dy-=CTE.yperincy; dz-=CTE.yperincz; }
      if(dy>=CTE.maprealsizey){ dx+=CTE.yperincx; dy+=CTE.yperincy; dz+=CTE.yperincz; }
    }
    if(zperi){
      if(dz<0)                { dx-=CTE.zperincx; dy-=CTE.zperincy; dz-=CTE.zperincz; }
      if(dz>=CTE.maprealsizez){ dx+=CTE.zperincx; dy+=CTE.zperincy; dz+=CTE.zperincz; }
    }
    bool outx=!xperi && (dx<0 || dx>=CTE.maprealsizex);
    bool outy=!yperi && (dy<0 || dy>=CTE.maprealsizey);
    bool outz=!zperi && (dz<0 || dz>=CTE.maprealsizez);
    out=(outx||outy||outz);
    rpos=make_double3(dx+CTE.maprealposminx,dy+CTE.maprealposminy,dz+CTE.maprealposminz);
  }
  //-Stores updated position.
  posxy[p]=make_double2(rpos.x,rpos.y);
  posz[p]=rpos.z;
  //-Stores cell and check. | Guarda celda y check.
  if(outrho || outmov || out){//-Particle out. Only brands as excluded normal particles (not periodic). | Particle out. Solo las particulas normales (no periodicas) se pueden marcar como excluidas.
    typecode rcode=code[p];
    if(out)rcode=CODE_SetOutPos(rcode);
    else if(outrho)rcode=CODE_SetOutRho(rcode);
    else rcode=CODE_SetOutMov(rcode);
    code[p]=rcode;
    dcell[p]=DCEL_CodeMapOut;
  }
  else{//-Particle in.
    if(periactive){
      dx=rpos.x-CTE.domposminx;
      dy=rpos.y-CTE.domposminy;
      dz=rpos.z-CTE.domposminz;
    }
    const unsigned cx=unsigned(dx/CTE.scell);
    const unsigned cy=unsigned(dy/CTE.scell);
    const unsigned cz=unsigned(dz/CTE.scell);
    dcell[p]=DCEL_Cell(CTE.cellcode,cx,cy,cz);
  }
}

//------------------------------------------------------------------------------
/// Returns the corrected position after applying periodic conditions.
/// Devuelve la posicion corregida tras aplicar condiciones periodicas.
//------------------------------------------------------------------------------
__device__ double3 KerUpdatePeriodicPos(double3 ps)
{
  double dx=ps.x-CTE.maprealposminx;
  double dy=ps.y-CTE.maprealposminy;
  double dz=ps.z-CTE.maprealposminz;
  const bool out=(dx!=dx || dy!=dy || dz!=dz || dx<0 || dy<0 || dz<0 || dx>=CTE.maprealsizex || dy>=CTE.maprealsizey || dz>=CTE.maprealsizez);
  //-Adjusts position according to periodic conditions and rechecks domain limits.
  //-Ajusta posicion segun condiciones periodicas y vuelve a comprobar los limites del dominio.
  if(out){
    bool xperi=(CTE.periactive&1),yperi=(CTE.periactive&2),zperi=(CTE.periactive&4);
    if(xperi){
      if(dx<0)                { dx-=CTE.xperincx; dy-=CTE.xperincy; dz-=CTE.xperincz; }
      if(dx>=CTE.maprealsizex){ dx+=CTE.xperincx; dy+=CTE.xperincy; dz+=CTE.xperincz; }
    }
    if(yperi){
      if(dy<0)                { dx-=CTE.yperincx; dy-=CTE.yperincy; dz-=CTE.yperincz; }
      if(dy>=CTE.maprealsizey){ dx+=CTE.yperincx; dy+=CTE.yperincy; dz+=CTE.yperincz; }
    }
    if(zperi){
      if(dz<0)                { dx-=CTE.zperincx; dy-=CTE.zperincy; dz-=CTE.zperincz; }
      if(dz>=CTE.maprealsizez){ dx+=CTE.zperincx; dy+=CTE.zperincy; dz+=CTE.zperincz; }
    }
    ps=make_double3(dx+CTE.maprealposminx,dy+CTE.maprealposminy,dz+CTE.maprealposminz);
  }
  return(ps);
}

//------------------------------------------------------------------------------
/// Helper function for No penetration algorithm. //<vs_m2dbcNP>
//------------------------------------------------------------------------------
__device__ void ComputeNoPenVel(const float dv,const float norm,const float dr
  ,byte& nopencount,float& nopenshift)
{
  if(dv*norm<0.f){//-Fluid particle moving towards boundary?
    const float ratio=max(min(abs(dr),0.75f),0.25f);
    //const float factor=-4.f*ratio+3.f; // Linear
    //const float factor = 8.f * ratio * ratio - 12.f * ratio + 4.5f; // Quadratic
    const float factor=32.f*ratio*ratio*ratio-48.f*ratio*ratio+18.f*ratio; // Cubic 
    nopenshift-=factor*dv*norm*norm; //-delta v = sum uij dot (nj cross nj)
    nopencount++; //-boundary particle counter for average
  }
}


//##############################################################################
//# Kernels for calculating forces (Pos-Double).
//# Kernels para calculo de fuerzas (Pos-Double).
//##############################################################################
//------------------------------------------------------------------------------
/// Interaction of a particle with a set of particles. Bound-Fluid/Float
/// Realiza la interaccion de una particula con un conjunto de ellas. Bound-Fluid/Float
//------------------------------------------------------------------------------
template<TpKernel tker,TpFtMode ftmode>
  __device__ void KerInteractionForcesBoundBox
  (unsigned p1,const unsigned& pini,const unsigned& pfin
  ,const float* ftomassp
  ,const float4* poscell,const float4* velrho,const typecode* code,const unsigned* idp
  ,float massf,const float4& pscellp1,const float4& velrhop1,float& arp1,float& visc)
{
  for(int p2=pini;p2<pfin;p2++){
    const float4 pscellp2=poscell[p2];
    const float drx=pscellp1.x-pscellp2.x + CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
    const float dry=pscellp1.y-pscellp2.y + CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
    const float drz=pscellp1.z-pscellp2.z + CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
    const float rr2=drx*drx+dry*dry+drz*drz;
    if(rr2<=CTE.kernelsize2 && rr2>=ALMOSTZERO){
      //-Computes kernel.
      const float fac=cufsph::GetKernel_Fac<tker>(rr2);
      const float frx=fac*drx,fry=fac*dry,frz=fac*drz; //-Gradients.

      const float4 velrhop2=velrho[p2];
      //-Obtains particle mass p2 if there are floating bodies.
      //-Obtiene masa de particula p2 en caso de existir floatings.
      float ftmassp2;    //-Contains mass of floating body or massf if fluid. | Contiene masa de particula floating o massf si es fluid.
      bool compute=true; //-Deactivated when DEM is used and is float-float or float-bound. | Se desactiva cuando se usa DEM y es float-float o float-bound.
      if(USE_FLOATING){
        const typecode cod=code[p2];
        bool ftp2=CODE_IsFloating(cod);
        ftmassp2=(ftp2? ftomassp[CODE_GetTypeValue(cod)]: massf);
        compute=!(USE_FTEXTERNAL && ftp2); //-Deactivated when DEM or Chrono is used and is bound-float. | Se desactiva cuando se usa DEM o Chrono y es bound-float.
      }

      if(compute){
        //-Density derivative (Continuity equation).
        const float dvx=velrhop1.x-velrhop2.x, dvy=velrhop1.y-velrhop2.y, dvz=velrhop1.z-velrhop2.z;
        arp1+=(USE_FLOATING? ftmassp2: massf)*(dvx*frx+dvy*fry+dvz*frz)*(velrhop1.w/velrhop2.w);

        {//===== Viscosity ===== 
          const float dot=drx*dvx + dry*dvy + drz*dvz;
          const float dot_rr2=dot/(rr2+CTE.eta2);
          visc=max(dot_rr2,visc); 
        }
      }
    }
  }
}

//------------------------------------------------------------------------------
/// Particle interaction. Bound-Fluid/Float
/// Realiza interaccion entre particulas. Bound-Fluid/Float
//------------------------------------------------------------------------------
template<TpKernel tker,TpFtMode ftmode> 
  __global__ void KerInteractionForcesBound(unsigned n,unsigned pinit
  ,int scelldiv,int4 nc,int3 cellzero,const int2* beginendcellfluid,const unsigned* dcell
  ,const float* ftomassp
  ,const float4* poscell,const float4* velrho,const typecode* code,const unsigned* idp
  ,float* viscdt,float* ar)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of thread.
  if(p<n){
    const unsigned p1=p+pinit;      //-Number of particle.
    float visc=0,arp1=0;

    //-Loads particle p1 data.
    const float4 pscellp1=poscell[p1];
    const float4 velrhop1=velrho[p1];
    
    //-Obtains neighborhood search limits.
    int ini1,fin1,ini2,fin2,ini3,fin3;
    cunsearch::InitCte(dcell[p1],scelldiv,nc,cellzero,ini1,fin1,ini2,fin2,ini3,fin3);

    //-Boundary-Fluid interaction.
    for(int c3=ini3;c3<fin3;c3+=nc.w)for(int c2=ini2;c2<fin2;c2+=nc.x){
      unsigned pini,pfin=0;  cunsearch::ParticleRange(c2,c3,ini1,fin1,beginendcellfluid,pini,pfin);
      if(pfin){
        KerInteractionForcesBoundBox<tker,ftmode> (p1,pini,pfin,ftomassp,poscell
          ,velrho,code,idp,CTE.massf,pscellp1,velrhop1,arp1,visc);
      }
    }

    //-Stores results.
    if(arp1 || visc){
      ar[p1]+=arp1;
      if(visc>viscdt[p1])viscdt[p1]=visc;
    }
  }
}

//------------------------------------------------------------------------------
/// Interaction of a particle with a set of particles. (Fluid/Float-Fluid/Float/Bound)
/// Realiza la interaccion de una particula con un conjunto de ellas. (Fluid/Float-Fluid/Float/Bound)
//------------------------------------------------------------------------------
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity
  ,bool shift,TpMdbc2Mode tmdbc2x,bool bcnopen
  ,bool shiftadv,bool aleform,bool ncpress //<vs_advshift>
  ,bool divclean> //<vs_divclean>
  __device__ void KerInteractionForcesFluidBox
  (bool boundp2,unsigned p1,const unsigned& pini,const unsigned& pfin,float visco
  ,const float* ftomassp,const float2* tauff,const float3* dengradcorr
  ,const float4* poscell,const float4* velrho,const typecode* code,const unsigned* idp
  ,const byte* boundmodx,const float3* tangenvel     //<vs_m2dbc>
  ,const float3* motionvel,const float3* boundnor    //<vs_m2dbcNP>
  ,float massp2,bool ftp1
  ,const float4& pscellp1,const float4& velrhop1,float pressp1
  ,const float2& taup1_xx_xy,const float2& taup1_xz_yy,const float2& taup1_yz_zz
  ,float2& two_strainp1_xx_xy,float2& two_strainp1_xz_yy,float2& two_strainp1_yz_zz
  ,float3& acep1,float& arp1,float& visc,float& deltap1
  ,float3& nopenshift,uchar3& nopencount             //<vs_m2dbcNP>
  ,TpShifting shiftmode,float4& shiftposfsp1
  ,float& fs_treshold,unsigned& neigh,float& pou                  //<vs_advshift>
  ,const float4* shiftvel,float3& presssym,float3& pressasym      //<vs_advshift>
  ,tmatrix3f& lcorr,const float3 shiftp1                          //<vs_advshift>
  ,const float* psiclean,const float psicleanp1,float& psicleanr) //<vs_divclean>
{
  for(int p2=pini;p2<pfin;p2++){
    const float4 pscellp2=poscell[p2];
    const float drx=pscellp1.x-pscellp2.x + CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
    const float dry=pscellp1.y-pscellp2.y + CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
    const float drz=pscellp1.z-pscellp2.z + CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
    const float rr2=drx*drx+dry*dry+drz*drz;
    if(rr2<=CTE.kernelsize2 && rr2>=ALMOSTZERO){
      //-Computes kernel.
      const float fac=cufsph::GetKernel_Fac<tker>(rr2);
      const float frx=fac*drx,fry=fac*dry,frz=fac*drz; //-Gradients.

      //-Obtains mass of particle p2 if any floating bodies exist.
      //-Obtiene masa de particula p2 en caso de existir floatings.
      bool ftp2=false;         //-Indicates if it is floating. | Indica si es floating.
      float ftmassp2;    //-Contains mass of floating body or massf if fluid. | Contiene masa de particula floating o massp2 si es bound o fluid.
      bool compute=true; //-Deactivated when DEM is used and is float-float or float-bound. | Se desactiva cuando se usa DEM y es float-float o float-bound.
      if(USE_FLOATING){
        const typecode cod=code[p2];
        ftp2=CODE_IsFloating(cod);
        ftmassp2=(ftp2? ftomassp[CODE_GetTypeValue(cod)]: massp2);
        if(ftp2 && shift && shiftmode==SHIFT_NoBound)shiftposfsp1.x=FLT_MAX; //-Cancels shifting with floating bodies. | Con floatings anula shifting.
        compute=!(USE_FTEXTERNAL && ftp1 && (boundp2 || ftp2)); //-Deactivated when DEM or Chrono is used and is float-float or float-bound. | Se desactiva cuando se usa DEM o Chrono y es float-float o float-bound.
      }
      //-Changing the mass of boundary particle with boundmodx. //<vs_m2dbc_ini>
      if(tmdbc2x>=MDBC2_TanVel0 && boundp2 && !ftp2){
        if(BCM_IsMassOff(boundmodx[p2]))massp2=0;
      } //<vs_m2dbc_end>

      const float4 velrhop2=velrho[p2];
      //-Velocity derivative (Momentum equation).
      if(compute && !ncpress){
        const float pressp2=cufsph::ComputePressCte(velrhop2.w);
        const float prs=(pressp1+pressp2)/(velrhop1.w*velrhop2.w);
        const float p_vpm=-prs*(USE_FLOATING? ftmassp2: massp2);
        acep1.x+=p_vpm*frx; acep1.y+=p_vpm*fry; acep1.z+=p_vpm*frz;
      }

      if(ncpress && compute){ //<vs_advshift_ini>
        const float pressp2=cufsph::ComputePressCte(velrhop2.w);
        const float prs=(pressp1+pressp2)/(velrhop1.w*velrhop2.w);
        const float p_vpm=-prs*(USE_FLOATING? ftmassp2: massp2);
        const float ncprs=(-pressp1+pressp2)/(velrhop1.w*velrhop2.w);
        const float ncp_vpm=-ncprs*(USE_FLOATING? ftmassp2: massp2);
        presssym.x+=p_vpm*frx; presssym.y+=p_vpm*fry; presssym.z+=p_vpm*frz;
        pressasym.x+=ncp_vpm*frx; pressasym.y+=ncp_vpm*fry; pressasym.z+=ncp_vpm*frz;
      } //<vs_advshift_end>    

      //-Density derivative (Continuity equation).
      float dvx=velrhop1.x-velrhop2.x, dvy=velrhop1.y-velrhop2.y, dvz=velrhop1.z-velrhop2.z;
      const float massdvfr=(compute? (USE_FLOATING? ftmassp2: massp2)*(dvx*frx+dvy*fry+dvz*frz): 0);
      if(compute)arp1+=massdvfr*(velrhop1.w/velrhop2.w);

      //-Divergence cleaning correction. //<vs_divclean_ini>
      if(divclean && compute){
        //psicleanr+=CTE.cs0*CTE.cs0*massdvfr/(velrhop2.w);
        psicleanr+=massdvfr/(velrhop2.w);
        const float psicleanp2=(boundp2? psicleanp1: psiclean[p2]);
        const float dvpsiclean=-(psicleanp1+psicleanp2)*(USE_FLOATING? ftmassp2: massp2)/(velrhop2.w);
        acep1.x+=dvpsiclean*frx; acep1.y+=dvpsiclean*fry; acep1.z+=dvpsiclean*frz;
      }//<vs_divclean_end>

      if(aleform && compute){ //<vs_advshift_ini>
        float4 shiftp2=make_float4(0.f,0.f,0.f,0.f);
        if(!boundp2 && !ftp2 && !ftp1)shiftp2=shiftvel[p2];      

        float massrhop=(USE_FLOATING? ftmassp2: massp2)/velrhop2.w;
        float rhozeroover1=CTE.rhopzero/velrhop1.w;
        float divshiftp1=shiftp1.x*frx+shiftp1.y*fry+shiftp1.z*frz;
        float divshiftp2=shiftp2.x*frx+shiftp2.y*fry+shiftp2.z*frz;
        float div_pm1=divshiftp1*massrhop*rhozeroover1;
        float div_pm2=divshiftp2*massrhop*rhozeroover1;
        float dvx=shiftp1.x-shiftp2.x, dvy=shiftp1.y-shiftp2.y, dvz=shiftp1.z-shiftp2.z;

        acep1.x+=velrhop1.x*div_pm1;  acep1.y+=velrhop1.y*div_pm1;  acep1.z+=velrhop1.z*div_pm1;
        acep1.x+=velrhop2.x*div_pm2;  acep1.y+=velrhop2.y*div_pm2;  acep1.z+=velrhop2.z*div_pm2;

        float dotdv=massrhop*(-dvx*frx-dvy*fry-dvz*frz);
        acep1.x-= velrhop1.x*dotdv;   acep1.y-= velrhop1.y*dotdv; acep1.z-= velrhop1.z*dotdv;

        float dvx1=shiftp1.x*velrhop1.w+shiftp2.x*velrhop2.w, dvy1=shiftp1.y*velrhop1.w+shiftp2.y*velrhop2.w, dvz1=shiftp1.z*velrhop1.w+shiftp2.z*velrhop2.w;
        arp1+=massrhop*(dvx1*frx+dvy1*fry+dvz1*frz);
        // //-Density derivative (Continuity equation).
        arp1+=massrhop*(dvx*frx+dvy*fry+dvz*frz)*velrhop1.w;
        if(divclean){ //<vs_divclean_ini>
          //-ALE terms are divided by Cs0^2 since psicleanr is multiplied by Cs0^2 at the end.
          const float ovcs02=1.f/(CTE.cs0*CTE.cs0);
          const float psicleanp2=(boundp2? psicleanp1: psiclean[p2]);
          const float dvpsix=shiftp1.x*psicleanp1+shiftp2.x*psicleanp2;
          const float dvpsiy=shiftp1.y*psicleanp1+shiftp2.y*psicleanp2;
          const float dvpsiz=shiftp1.z*psicleanp1+shiftp2.z*psicleanp2;
          psicleanr+=ovcs02*massrhop*(psicleanp1*(dvx*frx+dvy*fry+dvz*frz)+(dvpsix*frx+dvpsiy*fry+dvpsiz*frz));
        }//<vs_divclean_end>
      }//<vs_advshift_end>

      const float cbar=CTE.cs0;
      const float dot3=(tdensity!=DDT_None || shift? drx*frx+dry*fry+drz*frz: 0);
      //-Density Diffusion Term (Fourtakas et al 2019).
      if(tdensity==DDT_Fourt && !boundp2 && deltap1!=FLT_MAX && !ftp2){
        const float rh=1.f+CTE.ddtgz*drz;
        const float drho=CTE.rhopzero*pow(rh,1.f/CTE.gamma)-CTE.rhopzero;  
        const float visc_densi=CTE.ddtkh*cbar*((velrhop2.w-velrhop1.w)-drho)/(rr2+CTE.eta2);
        const float delta=visc_densi*dot3*massp2/velrhop2.w;
        deltap1-=delta;
      }

      //-Shifting correction.
      if(shift && shiftposfsp1.x!=FLT_MAX){
        const float massrho=(USE_FLOATING? ftmassp2: massp2)/velrhop2.w;
        const bool noshift=(boundp2 && (shiftmode==SHIFT_NoBound || (shiftmode==SHIFT_NoFixed && CODE_IsFixed(code[p2]))));
        shiftposfsp1.x=(noshift? FLT_MAX: shiftposfsp1.x+massrho*frx); //-Removes shifting for the boundaries. | Con boundary anula shifting.
        shiftposfsp1.y+=massrho*fry;
        shiftposfsp1.z+=massrho*frz;
        shiftposfsp1.w-=massrho*dot3;
      }

      //-mDBC No-Penetration correction.
      if(bcnopen && (boundp2 || ftp2)){//<vs_m2dbcNP_ini>
        if(rr2<CTE.nopendp125p && BCM_IsNoPen(boundmodx[p2])){ //-if fluid particle is less than 1.25dp from a boundary particle
          const float3 bnor=boundnor[p2];
          const float norm=sqrt(bnor.x*bnor.x + bnor.y*bnor.y + bnor.z*bnor.z);
          const float normx=bnor.x/norm,normy=bnor.y/norm,normz=bnor.z/norm;
          const float normdist=abs(normx*drx + normy*dry + normz*drz);
          if(normdist<0.75f*norm && norm<CTE.nopendp175){//-if normal distance is less than 0.75 boundary normal size and only first layer of bound
            const float3 movvelp2=motionvel[p2];
            //-Decompose the normal and apply correction in each direction separately.
            if(abs(drx*normx)<0.75f*abs(bnor.x) && abs(bnor.x)>0.001f*CTE.dp)
              cusph::ComputeNoPenVel(velrhop1.x-movvelp2.x,normx,drx/bnor.x,nopencount.x,nopenshift.x);
            if(abs(dry*normy)<0.75f*abs(bnor.y) && abs(bnor.y)>0.001f*CTE.dp)
              cusph::ComputeNoPenVel(velrhop1.y-movvelp2.y,normy,dry/bnor.y,nopencount.y,nopenshift.y);
            if(abs(drz*normz)<0.75f*abs(bnor.z) && abs(bnor.z)>0.001f*CTE.dp)
              cusph::ComputeNoPenVel(velrhop1.z-movvelp2.z,normz,drz/bnor.z,nopencount.z,nopenshift.z);
          }
        }
      }//<vs_m2dbcNP_end>

      //-Advanced shifting. //<vs_advshift_ini>
      if(shiftadv && compute){
        const float massrho=(USE_FLOATING? ftmassp2: massp2)/velrhop2.w;        
        const float wab=cufsph::GetKernel_Wab<KERNEL_Wendland>(rr2);
        if(!boundp2)pou+=wab*massrho;
        fs_treshold-=massrho*(drx*frx+dry*fry+drz*frz);
        if(ncpress && compute){
          float vfrx=frx*massrho; float vfry=fry*massrho; float vfrz=frz*massrho;
          lcorr.a11+=-drx*vfrx; lcorr.a12+=-drx*vfry; lcorr.a13+=-drx*vfrz;
          lcorr.a21+=-dry*vfrx; lcorr.a22+=-dry*vfry; lcorr.a23+=-dry*vfrz;
          lcorr.a31+=-drz*vfrx; lcorr.a32+=-drz*vfry; lcorr.a33+=-drz*vfrz;
        }
      } //<vs_advshift_end>

      //===== Viscosity ===== 
      if(compute){
        if(tmdbc2x==MDBC2_NoSlipOrFree  && (boundp2 || ftp2) && BCM_IsMDBC2_NSFR(boundmodx[p2])){//<vs_m2dbc_ini>
          const float3 tangentvelp2=tangenvel[p2];
          dvx=velrhop1.x-tangentvelp2.x;
          dvy=velrhop1.y-tangentvelp2.y;
          dvz=velrhop1.z-tangentvelp2.z;
        } //<vs_m2dbc_end>
        const float dot=drx*dvx + dry*dvy + drz*dvz;
        const float dot_rr2=dot/(rr2+CTE.eta2);
        visc=max(dot_rr2,visc);  //ViscDt=max(dot/(rr2+Eta2),ViscDt);
        if(tvisco==VISCO_Artificial){//-Artificial viscosity.
          if(dot<0){
            const float amubar=CTE.kernelh*dot_rr2;  //amubar=CTE.kernelh*dot/(rr2+CTE.eta2);
            const float robar=(velrhop1.w+velrhop2.w)*0.5f;
            const float pi_visc=(-visco*cbar*amubar/robar)*(USE_FLOATING? ftmassp2: massp2);
            acep1.x-=pi_visc*frx; acep1.y-=pi_visc*fry; acep1.z-=pi_visc*frz;
          }
        }
        if(tvisco==VISCO_Laminar || tvisco==VISCO_LaminarSPS){//-Laminar and Laminar+SPS viscosity.
          const float robar2=(velrhop1.w+velrhop2.w);
          const float temp=4.f*visco/((rr2+CTE.eta2)*robar2);  //-Simplication of temp=2.0f*visco/((rr2+CTE.eta2)*robar); robar=(rhopp1+velrhop2.w)*0.5f;
          const float vtemp=(USE_FLOATING? ftmassp2: massp2)*temp*(drx*frx+dry*fry+drz*frz);  
          acep1.x+=vtemp*dvx; acep1.y+=vtemp*dvy; acep1.z+=vtemp*dvz;
        }
        if(tvisco==VISCO_LaminarSPS){//-SPS contribution for Laminar viscosity. 
          //-SPS turbulence model.
          //-Note that taup1 is tau_a/rho_a^2 for interaction of particle a and b.
          //-And taup1 is always zero when p1 is not a fluid particle.
          float2 stau_xx_xy=taup1_xx_xy;
          float2 stau_xz_yy=taup1_xz_yy;
          float2 stau_yz_zz=taup1_yz_zz;
          if(!boundp2 && (USE_NOFLOATING || !ftp2)){//-When p2 is fluid.
            //-Note that taup2 is tau_b/rho_b^2 for interaction of particle a and b.
            float2 taup2=tauff[p2*3];     stau_xx_xy.x+=taup2.x; stau_xx_xy.y+=taup2.y;
                   taup2=tauff[p2*3+1];   stau_xz_yy.x+=taup2.x; stau_xz_yy.y+=taup2.y;
                   taup2=tauff[p2*3+2];   stau_yz_zz.x+=taup2.x; stau_yz_zz.y+=taup2.y;
          }
          acep1.x+=(USE_FLOATING? ftmassp2: massp2)*(stau_xx_xy.x*frx + stau_xx_xy.y*fry + stau_xz_yy.x*frz);
          acep1.y+=(USE_FLOATING? ftmassp2: massp2)*(stau_xx_xy.y*frx + stau_xz_yy.y*fry + stau_yz_zz.x*frz);
          acep1.z+=(USE_FLOATING? ftmassp2: massp2)*(stau_xz_yy.x*frx + stau_yz_zz.x*fry + stau_yz_zz.y*frz);
          //-Velocity gradients.
          if(USE_NOFLOATING || !ftp1){//-When p1 is fluid.
            const float volp2=-(USE_FLOATING? ftmassp2: massp2)/velrhop2.w;
            float dv=dvx*volp2; two_strainp1_xx_xy.x+=dv*frx; two_strainp1_xx_xy.y+=dv*fry; two_strainp1_xz_yy.x+=dv*frz;
                  dv=dvy*volp2; two_strainp1_xx_xy.y+=dv*frx; two_strainp1_xz_yy.y+=dv*fry; two_strainp1_yz_zz.x+=dv*frz;
                  dv=dvz*volp2; two_strainp1_xz_yy.x+=dv*frx; two_strainp1_yz_zz.x+=dv*fry; two_strainp1_yz_zz.y+=dv*frz;
            // to compute tau terms we assume that two_strain.xy=dudy+dvdx, two_strain.xz=dudz+dwdx, two_strain.yz=dvdz+dwdy
            // so only 6 elements are needed instead of 3x3.
          }
        }
      }
    }
  }
}

//------------------------------------------------------------------------------
/// Interaction between particles. Fluid/Float-Fluid/Float or Fluid/Float-Bound.
/// Includes artificial/laminar viscosity and normal/DEM floating bodies.
///
/// Realiza interaccion entre particulas. Fluid/Float-Fluid/Float or Fluid/Float-Bound
/// Incluye visco artificial/laminar y floatings normales/dem.
//------------------------------------------------------------------------------
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity
  ,bool shift,TpMdbc2Mode tmdbc2x,bool bcnopen
  ,bool shiftadv,bool aleform,bool ncpress //<vs_advshift>
  ,bool divclean> //<vs_divclean>
  __global__ void KerInteractionForcesFluid
  (unsigned n,unsigned pinit,float viscob,float viscof
  ,int scelldiv,int4 nc,int3 cellzero,const int2* begincell,unsigned cellfluid
  ,const unsigned* dcell,const float* ftomassp,const float2* tauff,float2* two_strain
  ,const float3* dengradcorr,const float4* poscell,const float4* velrho
  ,const typecode* code,const unsigned* idp
  ,const byte* boundmodx,const float3* tangenvel     //<vs_m2dbc>
  ,const float3* motionvel,const float3* boundnor    //<vs_m2dbcNP>
  ,float* viscdt,float* ar,float3* ace
  ,float4* nopenshift                                //<vs_m2dbcNP>
  ,TpShifting shiftmode,float4* shiftposfs
  ,unsigned* fstype,const float4* shiftvel,bool corrector,bool simulate2d       //<vs_advshift>
  ,const float* psiclean,float* psicleanrhs) //<vs_divclean>
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned p1=p+pinit;      //-Number of particle.
    float visc=0,arp1=0,deltap1=0;
    float3 acep1=make_float3(0,0,0);

    //-Variables for Shifting.
    float4 shiftposfsp1;
    if(shift)shiftposfsp1=shiftposfs[p1];

    //-Variables for mDBC No-Penetration correction.
    float3 nopenshiftp1=make_float3(0,0,0);
    uchar3 nopencountp1=make_uchar3(0,0,0);

    //-Variables for Advanced Shifting. //<vs_advshift_ini>
    unsigned neigh=0;
    float fs_treshold=0;
    float pou=0;
    float3 presssym=make_float3(0,0,0);
    float3 pressasym=make_float3(0,0,0);
    tmatrix3f LCorr;      cumath::Tmatrix3fReset(LCorr);
    tmatrix3f LCorr_inv;  cumath::Tmatrix3fReset(LCorr_inv);
    float3 shiftp1=make_float3(0,0,0);
    if(aleform && !CODE_IsFloating(code[p1]))shiftp1=make_float3(shiftvel[p1].x,shiftvel[p1].y,shiftvel[p1].z);
    //<vs_advshift_end>

    //-Variables for divergence cleaning. //<vs_divclean_ini>
    float psicleanp1;
    float psicleanr=0;
    if(divclean)psicleanp1=psiclean[p1];
    //<vs_divclean_end>

    //-Obtains data of particle p1 in case there are floating bodies.
    bool ftp1=false;   //-Indicates if it is floating. | Indica si es floating.
    if(USE_FLOATING){
      const typecode cod=code[p1];
      ftp1=CODE_IsFloating(cod);
      if(ftp1 && tdensity!=DDT_None)deltap1=FLT_MAX; //-DDT is not applied to floating particles.
      if(ftp1 && shift)shiftposfsp1.x=FLT_MAX; //-Shifting is not calculated for floating bodies. | Para floatings no se calcula shifting.
    }

    //-Obtains basic data of particle p1.
    const float4 pscellp1=poscell[p1];
    const float4 velrhop1=velrho[p1];
    const float pressp1=cufsph::ComputePressCte(velrhop1.w);

    //-Variables for Laminar+SPS.
    float2 taup1_xx_xy,taup1_xz_yy,taup1_yz_zz; //-Note that taup1 is tau_a/rho_a^2.
    if(tvisco==VISCO_LaminarSPS){
      taup1_xx_xy=tauff[p1*3];
      taup1_xz_yy=tauff[p1*3+1];
      taup1_yz_zz=tauff[p1*3+2];
    }
    //-Variables for Laminar+SPS (computation).
    float2 two_strainp1_xx_xy,two_strainp1_xz_yy,two_strainp1_yz_zz;
    if(tvisco==VISCO_LaminarSPS){
      two_strainp1_xx_xy=make_float2(0,0);
      two_strainp1_xz_yy=make_float2(0,0);
      two_strainp1_yz_zz=make_float2(0,0);
    }

    //-Obtains neighborhood search limits.
    int ini1,fin1,ini2,fin2,ini3,fin3;
    cunsearch::InitCte(dcell[p1],scelldiv,nc,cellzero,ini1,fin1,ini2,fin2,ini3,fin3);

    //-Interaction with fluids.
    ini3+=cellfluid; fin3+=cellfluid;
    for(int c3=ini3;c3<fin3;c3+=nc.w)for(int c2=ini2;c2<fin2;c2+=nc.x){
      unsigned pini,pfin=0;  cunsearch::ParticleRange(c2,c3,ini1,fin1,begincell,pini,pfin);
      if(pfin){
        KerInteractionForcesFluidBox<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,shiftadv,aleform,ncpress,divclean>
          (false,p1,pini,pfin,viscof,ftomassp,tauff,dengradcorr,poscell,velrho,code,idp
          ,boundmodx,tangenvel,motionvel,boundnor //<vs_m2dbc>
          ,CTE.massf,ftp1,pscellp1,velrhop1,pressp1,taup1_xx_xy,taup1_xz_yy,taup1_yz_zz
          ,two_strainp1_xx_xy,two_strainp1_xz_yy,two_strainp1_yz_zz,acep1,arp1,visc
          ,deltap1,nopenshiftp1,nopencountp1,shiftmode,shiftposfsp1
          ,fs_treshold,neigh,pou,shiftvel,presssym,pressasym,LCorr,shiftp1 //<vs_advshift>
          ,psiclean,psicleanp1,psicleanr); //<vs_divclean>
      }
    }
    //-Interaction with boundaries.
    ini3-=cellfluid; fin3-=cellfluid;
    for(int c3=ini3;c3<fin3;c3+=nc.w)for(int c2=ini2;c2<fin2;c2+=nc.x){
      unsigned pini,pfin=0;  cunsearch::ParticleRange(c2,c3,ini1,fin1,begincell,pini,pfin);
      if(pfin){
        KerInteractionForcesFluidBox<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,shiftadv,aleform,ncpress,divclean>
          (true,p1,pini,pfin,viscob,ftomassp,tauff,NULL,poscell,velrho,code,idp
          ,boundmodx,tangenvel,motionvel,boundnor //<vs_m2dbc>
          ,CTE.massb,ftp1,pscellp1,velrhop1,pressp1,taup1_xx_xy,taup1_xz_yy,taup1_yz_zz
          ,two_strainp1_xx_xy,two_strainp1_xz_yy,two_strainp1_yz_zz,acep1,arp1,visc
          ,deltap1,nopenshiftp1,nopencountp1,shiftmode,shiftposfsp1
          ,fs_treshold,neigh,pou,shiftvel,presssym,pressasym,LCorr,shiftp1 //<vs_advshift>
          ,psiclean,psicleanp1,psicleanr); //<vs_divclean>
      }
    }

    //<vs_advshift_ini>
    pou+=cufsph::GetKernel_Wab<tker>(0.f)*CTE.massf/velrhop1.w;
    if(ncpress){
      if(fstype[p1]==0 && pou>0.95f){
        if(simulate2d){
          tmatrix2f Lcorr2D;
          tmatrix2f Lcorr2D_inv;
          Lcorr2D.a11=LCorr.a11; Lcorr2D.a12=LCorr.a13;
          Lcorr2D.a21=LCorr.a31; Lcorr2D.a22=LCorr.a33;
          float lcorr_det=(Lcorr2D.a11*Lcorr2D.a22-Lcorr2D.a12*Lcorr2D.a21);
          Lcorr2D_inv.a11=Lcorr2D.a22/lcorr_det; Lcorr2D_inv.a12=-Lcorr2D.a12/lcorr_det; Lcorr2D_inv.a22=Lcorr2D.a11/lcorr_det; Lcorr2D_inv.a21=-Lcorr2D.a21/lcorr_det;
          LCorr_inv.a11=Lcorr2D_inv.a11;  LCorr_inv.a13=Lcorr2D_inv.a12;
          LCorr_inv.a31=Lcorr2D_inv.a21;  LCorr_inv.a33=Lcorr2D_inv.a22;
        }
        else{
          const float determ = cumath::Determinant3x3(LCorr);
          LCorr_inv = cumath::InverseMatrix3x3(LCorr, determ);
        }
        acep1.x+=pressasym.x*LCorr_inv.a11 + pressasym.y*LCorr_inv.a12 + pressasym.z*LCorr_inv.a13;
        acep1.y+=pressasym.x*LCorr_inv.a21 + pressasym.y*LCorr_inv.a22 + pressasym.z*LCorr_inv.a23;
        acep1.z+=pressasym.x*LCorr_inv.a31 + pressasym.y*LCorr_inv.a32 + pressasym.z*LCorr_inv.a33;
      }
      else{
        acep1.x+=presssym.x; acep1.y+=presssym.y; acep1.z+=presssym.z;
      }
    }

    if(corrector && shiftadv){
      float Nzero=0;
      if(simulate2d)Nzero=float((3.141592)*CTE.kernelsize2/(CTE.dp*CTE.dp));
      else          Nzero=float((4.f/3.f)*(3.141592)*CTE.kernelsize2*CTE.kernelsize/(CTE.dp*CTE.dp*CTE.dp));
      unsigned fstypep1=0;
      if(simulate2d){
        if(fs_treshold<1.7) fstypep1=2;
        if(fs_treshold<1.1 && Nzero/float(neigh)<0.4f) fstypep1=3;
      } else {
        if(fs_treshold<2.75) fstypep1=2;
        if(fs_treshold<1.8 && Nzero/float(neigh)<0.4f) fstypep1=3;
      }
      fstype[p1]=fstypep1;
    }
    //<vs_advshift_end>

    //-Stores results.
    if(shift||arp1||acep1.x||acep1.y||acep1.z||visc){
      if(tdensity!=DDT_None && deltap1!=FLT_MAX)arp1+=deltap1;
      ar[p1]+=arp1;
      float3 r=ace[p1]; r.x+=acep1.x; r.y+=acep1.y; r.z+=acep1.z; ace[p1]=r;
      if(visc>viscdt[p1])viscdt[p1]=visc;
      if(tvisco==VISCO_LaminarSPS){
        float2 rg;
        rg=two_strain[p1*3  ];  rg=make_float2(rg.x+two_strainp1_xx_xy.x,rg.y+two_strainp1_xx_xy.y);  two_strain[p1*3  ]=rg;
        rg=two_strain[p1*3+1];  rg=make_float2(rg.x+two_strainp1_xz_yy.x,rg.y+two_strainp1_xz_yy.y);  two_strain[p1*3+1]=rg;
        rg=two_strain[p1*3+2];  rg=make_float2(rg.x+two_strainp1_yz_zz.x,rg.y+two_strainp1_yz_zz.y);  two_strain[p1*3+2]=rg;
      }
      if(shift)shiftposfs[p1]=shiftposfsp1;
    }

    //-mDBC No-Penetration correction.
    if(bcnopen){ //<vs_m2dbcNP_ini>
      if(nopencountp1.x || nopencountp1.y || nopencountp1.z){
        //-Average correction velocity over number of boundary particles
        if(nopencountp1.x)nopenshiftp1.x=nopenshiftp1.x/nopencountp1.x;
        if(nopencountp1.y)nopenshiftp1.y=nopenshiftp1.y/nopencountp1.y;
        if(nopencountp1.z)nopenshiftp1.z=nopenshiftp1.z/nopencountp1.z;
        nopenshift[p1]=make_float4(nopenshiftp1.x,nopenshiftp1.y,nopenshiftp1.z,10);
      }
    }//<vs_m2dbcNP_end>

    //-Divergence cleaning correction.      //<vs_divclean>
    if(divclean)psicleanrhs[p1]+=psicleanr; //<vs_divclean> 
  }
}

#ifndef DISABLE_BSMODES
//==============================================================================
/// Collects kernel information.
//==============================================================================
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity
  ,bool shift,TpMdbc2Mode tmdbc2x,bool bcnopen
  ,bool shiftadv,bool aleform,bool ncpress,bool divclean> 
  void Interaction_ForcesT_KerInfo(StKerInfo* kerinfo)
{
 #if CUDART_VERSION >= 6050
  {
    typedef void (*fun_ptr)(unsigned,unsigned,float,float,int,int4,int3
      ,const int2*,unsigned,const unsigned*,const float*,const float2*
      ,float2*,const float3*,const float4*,const float4*,const typecode*
      ,const unsigned*
      ,const byte*,const float3*          //<vs_m2dbc>
      ,const float3*,const float3*        //<vs_m2dbcNP>
      ,float*,float*,float3*
      ,float4*                            //<vs_m2dbcNP>
      ,TpShifting,float4*
      ,unsigned*,const float4*,bool,bool  //<vs_advshift>
      ,const float*,float*);              //<vs_divclean>
    fun_ptr ptr=&KerInteractionForcesFluid<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,shiftadv,aleform,ncpress,divclean>;
    int qblocksize=0,mingridsize=0;
    cudaOccupancyMaxPotentialBlockSize(&mingridsize,&qblocksize,(void*)ptr,0,0);
    struct cudaFuncAttributes attr;
    cudaFuncGetAttributes(&attr,(void*)ptr);
    kerinfo->forcesfluid_aux=StrKerDataInfo(attr.numRegs,qblocksize,attr.maxThreadsPerBlock);
    //printf(">> KerInteractionForcesFluid  blocksize:%u (%u)\n",qblocksize,0);
  }
  {
    typedef void (*fun_ptr)(unsigned,unsigned,int,int4,int3,const int2*
      ,const unsigned*,const float*,const float4*,const float4*
      ,const typecode*,const unsigned*,float*,float*);
    fun_ptr ptr=&KerInteractionForcesBound<tker,ftmode>;
    int qblocksize=0,mingridsize=0;
    cudaOccupancyMaxPotentialBlockSize(&mingridsize,&qblocksize,(void*)ptr,0,0);
    struct cudaFuncAttributes attr;
    cudaFuncGetAttributes(&attr,(void*)ptr);
    kerinfo->forcesbound_aux=StrKerDataInfo(attr.numRegs,qblocksize,attr.maxThreadsPerBlock);
    //printf(">> KerInteractionForcesBound  blocksize:%u (%u)\n",qblocksize,0);
  }
  fcuda::Check_CudaErroorFun("Error collecting kernel information.");
 #endif
}
#endif

//==============================================================================
/// Interaction for the force computation.
/// Interaccion para el calculo de fuerzas.
//==============================================================================
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity
  ,bool shift,TpMdbc2Mode tmdbc2x,bool bcnopen
  ,bool shiftadv,bool aleform,bool ncpress,bool divclean> 
  void Interaction_ForcesGpuT(const StInterParmsg& t)
{
  //-Collects kernel information.
#ifndef DISABLE_BSMODES
  if(t.kerinfo){
    Interaction_ForcesT_KerInfo<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,shiftadv,aleform,ncpress,divclean>(t.kerinfo);
    return;
  }
#endif
  const StDivDataGpu& dvd=t.divdatag;
  //-Interaction Fluid-Fluid & Fluid-Bound.
  if(t.fluidnum){
    dim3 sgridf=GetSimpleGridSize(t.fluidnum,t.bsfluid);
    KerInteractionForcesFluid<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,shiftadv,aleform,ncpress,divclean> <<<sgridf,t.bsfluid,0,t.stm>>> 
      (t.fluidnum,t.fluidini,t.viscob,t.viscof,dvd.scelldiv,dvd.nc,dvd.cellzero,dvd.beginendcell,dvd.cellfluid,t.dcell
      ,t.ftomassp,(const float2*)t.spstaurho2,(float2*)t.sps2strain,t.dengradcorr,t.poscell,t.velrho,t.code,t.idp
      ,t.boundmodx,t.tangenvel,t.motionvel,t.boundnor       //<vs_m2dbc>
      ,t.viscdt,t.ar,t.ace,t.nopenshift,t.shiftmode,t.shiftposfs
      ,t.fstype,t.shiftvel,t.corrector,t.simulate2d         //<vs_advshift>
      ,t.psiclean,t.psicleanrhs); //<vs_divclean>
  }
  //-Interaction Boundary-Fluid.
  if(t.boundnum){
    const int2* beginendcellfluid=dvd.beginendcell+dvd.cellfluid;
    dim3 sgridb=GetSimpleGridSize(t.boundnum,t.bsbound);
    //printf("bsbound:%u\n",bsbound);
    KerInteractionForcesBound<tker,ftmode> <<<sgridb,t.bsbound,0,t.stm>>> 
      (t.boundnum,t.boundini,dvd.scelldiv,dvd.nc,dvd.cellzero,beginendcellfluid,t.dcell
      ,t.ftomassp,t.poscell,t.velrho,t.code,t.idp,t.viscdt,t.ar);
  }
}

//==============================================================================
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity
  ,bool shift,TpMdbc2Mode tmdbc2x,bool bcnopen,bool divclean>
  void Interaction_Forces_shiftadv(const StInterParmsg& t)
{
#ifndef FAST_CUCOMPILE
  if(t.shiftadv==true){
    if(t.aleform){ const bool ale=true;
      if(t.ncpress)Interaction_ForcesGpuT<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,true,ale,true ,divclean>(t);
      else         Interaction_ForcesGpuT<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,true,ale,false,divclean>(t);
    }
    else{          const bool ale=false;
      if(t.ncpress)Interaction_ForcesGpuT<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,true,ale,true ,divclean>(t);
      else         Interaction_ForcesGpuT<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,true,ale,false,divclean>(t);
    }    
  }else
#endif
  if(t.shiftadv==false)Interaction_ForcesGpuT<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,false,false,false,divclean>(t);  else
  throw "SHIFTADV option not included in the GPU compilation...";
}
//==============================================================================
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity
  ,bool shift,TpMdbc2Mode tmdbc2x,bool bcnopen>
  void Interaction_Forces_dclean(const StInterParmsg& t)
{
  const bool divcleaning=(t.psiclean!=NULL);
  if( divcleaning)Interaction_Forces_shiftadv<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,true >(t);  else 
  if(!divcleaning)Interaction_Forces_shiftadv<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,bcnopen,false>(t);  else 
  throw "DIVCLEAN option not included in the GPU compilation...";
#ifndef FAST_CUCOMPILE
#endif
}
//==============================================================================
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity,bool shift>
  void Interaction_Forces_mdbc(const StInterParmsg& t)
{
  switch(t.tmdbc2x){
    case MDBC2_None:{         const TpMdbc2Mode tmdbc2x=MDBC2_None;
                   Interaction_Forces_dclean<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,false>(t);
    }break;
    case MDBC2_TanVel0:{      const TpMdbc2Mode tmdbc2x=MDBC2_TanVel0;       //<vs_m2dbc>
      if(t.bcnopen)Interaction_Forces_dclean<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,true >(t);
      else         Interaction_Forces_dclean<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,false>(t);
    }break;
    case MDBC2_NoSlipOrFree:{ const TpMdbc2Mode tmdbc2x=MDBC2_NoSlipOrFree;  //<vs_m2dbc>
      if(t.bcnopen)Interaction_Forces_dclean<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,true >(t);
      else         Interaction_Forces_dclean<tker,ftmode,tvisco,tdensity,shift,tmdbc2x,false>(t);
    }break;
#ifndef FAST_CUCOMPILE
#endif
    default: throw "MDBC option not included in the GPU compilation...";
  }
}
//==============================================================================
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco,TpDensity tdensity>
  void Interaction_Forces_shift(const StInterParmsg& t)
{
  switch(t.shiftmode){
    case SHIFT_None:     Interaction_Forces_mdbc<tker,ftmode,tvisco,tdensity,false>(t);  break;
#ifndef FAST_CUCOMPILE
    case SHIFT_NoBound:  Interaction_Forces_mdbc<tker,ftmode,tvisco,tdensity,true >(t);  break;
    case SHIFT_NoFixed:  Interaction_Forces_mdbc<tker,ftmode,tvisco,tdensity,true >(t);  break;
    case SHIFT_Full:     Interaction_Forces_mdbc<tker,ftmode,tvisco,tdensity,true >(t);  break;
#endif
    default: throw "SHIFT option not included in the GPU compilation...";
  }
}
//==============================================================================
template<TpKernel tker,TpFtMode ftmode,TpVisco tvisco>
  void Interaction_Forces_ddt(const StInterParmsg& t)
{
#ifndef FAST_CUCOMPILE
#endif
  switch(t.tdensity){
    case DDT_None:   Interaction_Forces_shift<tker,ftmode,tvisco,DDT_None >(t);  break;
    case DDT_Fourt:  Interaction_Forces_shift<tker,ftmode,tvisco,DDT_Fourt>(t);  break;
    default: throw "DDT option not included in the GPU compilation...";
  }
}
//==============================================================================
template<TpKernel tker,TpFtMode ftmode> 
  void Interaction_Forces_tvisco(const StInterParmsg& t)
{
  switch(t.tvisco){
    case VISCO_Artificial:  Interaction_Forces_ddt<tker,ftmode,VISCO_Artificial>(t);  break;
    case VISCO_Laminar:     Interaction_Forces_ddt<tker,ftmode,VISCO_Laminar>   (t);  break;
#ifndef FAST_CUCOMPILE
    case VISCO_LaminarSPS:  Interaction_Forces_ddt<tker,ftmode,VISCO_LaminarSPS>(t);  break;
#endif
    default: throw "VISCO option not included in the GPU compilation...";
  }
}
//==============================================================================
template<TpKernel tker> void Interaction_Forces_ftmode(const StInterParmsg& t){
  switch(t.ftmode){
    case FTMODE_None: Interaction_Forces_tvisco<tker,FTMODE_None>(t);  break;
    case FTMODE_Sph:  Interaction_Forces_tvisco<tker,FTMODE_Sph> (t);  break;
    case FTMODE_Ext:  Interaction_Forces_tvisco<tker,FTMODE_Ext> (t);  break;
#ifndef FAST_CUCOMPILE
#endif
    default: throw "FTMODE option not included in the GPU compilation...";
  }
}
//==============================================================================
void Interaction_Forces(const StInterParmsg& t){
  switch(t.tkernel){
    case KERNEL_Wendland:    Interaction_Forces_ftmode<KERNEL_Wendland  >(t);  break;
#ifndef DISABLE_KERNELS_EXTRA
    case KERNEL_WendlandC6:  Interaction_Forces_ftmode<KERNEL_WendlandC6>(t);  break;
#endif
    default: throw "KERNEL option not included in the GPU compilation...";
  }
}

//------------------------------------------------------------------------------
/// Returns the corrected position after applying periodic conditions.
/// Devuelve la posicion corregida tras aplicar condiciones periodicas.
//------------------------------------------------------------------------------
__device__ float4 KerComputePosCell(const double3& ps,const double3& mapposmin
  ,float poscellsize)
{
  const double dx=ps.x-mapposmin.x;
  const double dy=ps.y-mapposmin.y;
  const double dz=ps.z-mapposmin.z;
  int cx=int(dx/poscellsize);
  int cy=int(dy/poscellsize);
  int cz=int(dz/poscellsize);
  cx=(cx>=0? cx: 0);
  cy=(cy>=0? cy: 0);
  cz=(cz>=0? cz: 0);
  const float px=float(dx-(double(poscellsize)*cx));
  const float py=float(dy-(double(poscellsize)*cy));
  const float pz=float(dz-(double(poscellsize)*cz));
  const float pw=__uint_as_float(PSCEL_Code(cx,cy,cz));
  return(make_float4(px,py,pz,pw));
}


//##############################################################################
//# Kernels for DEM interaction.
//# Kernels para interaccion DEM.
//##############################################################################
//------------------------------------------------------------------------------
/// DEM interaction of a particle with a set of particles. (Float-Float/Bound)
/// Realiza la interaccion DEM de una particula con un conjunto de ellas. (Float-Float/Bound)
//------------------------------------------------------------------------------
__device__ void KerInteractionForcesDemBox(
  bool boundp2,const unsigned& pini,const unsigned& pfin
  ,const float4* demdata,float dtforce
  ,const float4* poscell,const float4* velrho,const typecode* code
  ,const unsigned* idp,const float4& pscellp1,const float4& velp1
  ,typecode tavp1,float masstotp1,float ftmassp1,float taup1,float kfricp1
  ,float restitup1,float3& acep1,float& demdtp1)
{
  for(int p2=pini;p2<pfin;p2++){
    const typecode codep2=code[p2];
    if(CODE_IsNotFluid(codep2) && tavp1!=CODE_GetTypeAndValue(codep2)){
      const float4 pscellp2=poscell[p2];
      const float drx=pscellp1.x-pscellp2.x + CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
      const float dry=pscellp1.y-pscellp2.y + CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
      const float drz=pscellp1.z-pscellp2.z + CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
      const float rr2=drx*drx+dry*dry+drz*drz;
      if(rr2<=CTE.kernelsize2 && rr2>=ALMOSTZERO){
        const float rad=sqrt(rr2);

        //-Computes maximum value of demdt.
        float4 demdatap2=demdata[CODE_GetTypeAndValue(codep2)];
        const float nu_mass=(boundp2? masstotp1/2: masstotp1*demdatap2.x/(masstotp1+demdatap2.x)); //-With boundary takes the actual mass of floating 1. | Con boundary toma la propia masa del floating 1.
        const float kn=4.f/(3.f*(taup1+demdatap2.y))*sqrt(CTE.dp/4); //-Generalized rigidity - Lemieux 2008.
        const float dvx=velp1.x-velrho[p2].x, dvy=velp1.y-velrho[p2].y, dvz=velp1.z-velrho[p2].z; //vji
        const float nx=drx/rad, ny=dry/rad, nz=drz/rad; //-normal_ji             
        const float vn=dvx*nx+dvy*ny+dvz*nz; //-vji.nji    
        const float demvisc=0.2f/(3.21f*(pow(nu_mass/kn,0.4f)*pow(fabs(vn),-0.2f))/40.f);
        if(demdtp1<demvisc)demdtp1=demvisc;

        const float over_lap=1.0f*CTE.dp-rad; //-(ri+rj)-|dij|
        if(over_lap>0.0f){ //-Contact.
          //-Normal.
          const float eij=(restitup1+demdatap2.w)/2;
          const float gn=-(2.f*log(eij)*sqrt(nu_mass*kn))/(sqrt(float(PI)+log(eij)*log(eij))); //-Generalized damping - Cummins 2010.
          //const float gn=0.08f*sqrt(nu_mass*sqrt(CTE.dp/2)/((taup1+demdatap2.y)/2)); //-generalized damping - Lemieux 2008.
          const float rep=kn*pow(over_lap,1.5f);
          const float fn=rep-gn*pow(over_lap,0.25f)*vn;
          float acef=fn/ftmassp1; //-Divides by the mass of particle to obtain the acceleration.
          acep1.x+=(acef*nx); acep1.y+=(acef*ny); acep1.z+=(acef*nz); //-Force is applied in the normal between the particles.
          //-Tangencial.
          const float dvxt=dvx-vn*nx, dvyt=dvy-vn*ny, dvzt=dvz-vn*nz; //Vji_t
          const float vt=sqrt(dvxt*dvxt + dvyt*dvyt + dvzt*dvzt);
          const float tx=(vt!=0? dvxt/vt: 0), ty=(vt!=0? dvyt/vt: 0), tz=(vt!=0? dvzt/vt: 0); //-Tang vel unit vector.
          const float ft_elast=(kn*dtforce-gn)*vt/3.5f; //-Elastic frictional string -->  ft_elast=2*(kn*fdispl-gn*vt)/7; fdispl=dtforce*vt;
          const float kfric_ij=(kfricp1+demdatap2.z)/2;
          float ft=kfric_ij*fn*tanh(vt*8);  //-Coulomb.
          ft=(ft<ft_elast? ft: ft_elast);   //-Not above yield criteria, visco-elastic model.
          acef=ft/ftmassp1; //-Divides by the mass of particle to obtain the acceleration.
          acep1.x+=(acef*tx); acep1.y+=(acef*ty); acep1.z+=(acef*tz);
        }
      }
    }
  }
}

//------------------------------------------------------------------------------
/// Interaction between particles. Fluid/Float-Fluid/Float or Fluid/Float-Bound.
/// Includes artificial/laminar viscosity and normal/DEM floating bodies.
///
/// Realiza interaccion entre particulas. Fluid/Float-Fluid/Float or Fluid/Float-Bound
/// Incluye visco artificial/laminar y floatings normales/dem.
//------------------------------------------------------------------------------
__global__ void KerInteractionForcesDem(unsigned nfloat
  ,int scelldiv,int4 nc,int3 cellzero,const int2* begincell,unsigned cellfluid
  ,const unsigned* dcell,const unsigned* ftridp,const float4* demdata
  ,const float* ftomassp,float dtforce,const float4* poscell,const float4* velrho
  ,const typecode* code,const unsigned* idp,float* viscdt,float3* ace)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<nfloat){
    const unsigned p1=ftridp[p]; //-Number of particle.
    if(p1!=UINT_MAX){
      float demdtp1=0;
      float3 acep1=make_float3(0,0,0);

      //-Obtains basic data of particle p1.
      const float4 pscellp1=poscell[p1];
      const float4 velp1=velrho[p1];
      const typecode cod=code[p1];
      const typecode tavp1=CODE_GetTypeAndValue(cod);
      const float4 rdata=demdata[tavp1];
      const float masstotp1=rdata.x;
      const float taup1=rdata.y;
      const float kfricp1=rdata.z;
      const float restitup1=rdata.w;
      const float ftmassp1=ftomassp[CODE_GetTypeValue(cod)];

      //-Obtains neighborhood search limits.
      int ini1,fin1,ini2,fin2,ini3,fin3;
      cunsearch::InitCte(dcell[p1],scelldiv,nc,cellzero,ini1,fin1,ini2,fin2,ini3,fin3);

      //-Interaction with boundaries.
      for(int c3=ini3;c3<fin3;c3+=nc.w)for(int c2=ini2;c2<fin2;c2+=nc.x){
        unsigned pini,pfin=0;  cunsearch::ParticleRange(c2,c3,ini1,fin1,begincell,pini,pfin);
        if(pfin)KerInteractionForcesDemBox (true ,pini,pfin,demdata,dtforce,poscell,velrho,code,idp
          ,pscellp1,velp1,tavp1,masstotp1,ftmassp1,taup1,kfricp1,restitup1,acep1,demdtp1);
      }

      //-Interaction with fluids.
      ini3+=cellfluid; fin3+=cellfluid;
      for(int c3=ini3;c3<fin3;c3+=nc.w)for(int c2=ini2;c2<fin2;c2+=nc.x){
        unsigned pini,pfin=0;  cunsearch::ParticleRange(c2,c3,ini1,fin1,begincell,pini,pfin);
        if(pfin)KerInteractionForcesDemBox (false,pini,pfin,demdata,dtforce,poscell,velrho,code,idp
          ,pscellp1,velp1,tavp1,masstotp1,ftmassp1,taup1,kfricp1,restitup1,acep1,demdtp1);
      }

      //-Stores results.
      if(acep1.x || acep1.y || acep1.z || demdtp1){
        float3 r=ace[p1]; r.x+=acep1.x; r.y+=acep1.y; r.z+=acep1.z; ace[p1]=r;
        if(viscdt[p1]<demdtp1)viscdt[p1]=demdtp1;
      }
    }
  }
}

#ifndef DISABLE_BSMODES
//==============================================================================
/// Collects kernel information.
//==============================================================================
void Interaction_ForcesDemT_KerInfo(StKerInfo* kerinfo)
{
#if CUDART_VERSION >= 6050
  {
    typedef void (*fun_ptr)(unsigned,int,int4,int3,const int2*,unsigned
      ,const unsigned*,const unsigned*,const float4*,const float*,float
      ,const float4*,const float4*,const typecode*,const unsigned*,float*,float3*);
    fun_ptr ptr=&KerInteractionForcesDem;
    int qblocksize=0,mingridsize=0;
    cudaOccupancyMaxPotentialBlockSize(&mingridsize,&qblocksize,(void*)ptr,0,0);
    struct cudaFuncAttributes attr;
    cudaFuncGetAttributes(&attr,(void*)ptr);
    kerinfo->forcesdem=StrKerDataInfo(attr.numRegs,qblocksize,attr.maxThreadsPerBlock);
    //printf(">> KerInteractionForcesDem  blocksize:%u (%u)\n",qblocksize,0);
  }
  fcuda::Check_CudaErroorFun("Error collecting kernel information.");
#endif
}
#endif

//==============================================================================
/// Interaction for the force computation.
/// Interaccion para el calculo de fuerzas.
//==============================================================================
void Interaction_ForcesDem(unsigned bsize,unsigned nfloat
  ,const StDivDataGpu& dvd,const unsigned* dcell
  ,const unsigned* ftridp,const float4* demdata,const float* ftomassp
  ,float dtforce,const float4* poscell,const float4* velrho
  ,const typecode* code,const unsigned* idp,float* viscdt,float3* ace
  ,StKerInfo* kerinfo,cudaStream_t stm)
{
  const int2* beginendcell=dvd.beginendcell;
  //-Collects kernel information.
#ifndef DISABLE_BSMODES
  if(kerinfo){
    Interaction_ForcesDemT_KerInfo(kerinfo);
    return;
  }
#endif
  //-Interaction Fluid-Fluid & Fluid-Bound.
  if(nfloat){
    dim3 sgrid=GetSimpleGridSize(nfloat,bsize);
    KerInteractionForcesDem <<<sgrid,bsize,0,stm>>> (nfloat
      ,dvd.scelldiv,dvd.nc,dvd.cellzero,beginendcell,dvd.cellfluid,dcell
      ,ftridp,demdata,ftomassp,dtforce,poscell,velrho,code,idp,viscdt,ace);
  }
}


//##############################################################################
//# Kernels for Laminar+SPS.
//##############################################################################
//------------------------------------------------------------------------------
/// Computes sub-particle stress tensor (Tau) for SPS turbulence model.
//------------------------------------------------------------------------------
__global__ void KerComputeSpsTau(unsigned n,unsigned pini,float smag,float blin
  ,const float4* velrho,const float2* sps2strain,float2* tau_rho2)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; 
  if(p<n){
    const unsigned p1=p+pini;
    float2 rr=sps2strain[p1*3];   const float two_strain_xx=rr.x,two_strain_xy=rr.y;
           rr=sps2strain[p1*3+1]; const float two_strain_xz=rr.x,two_strain_yy=rr.y;
           rr=sps2strain[p1*3+2]; const float two_strain_yz=rr.x,two_strain_zz=rr.y;
    const float pow1=two_strain_xx*two_strain_xx
                   + two_strain_yy*two_strain_yy
                   + two_strain_zz*two_strain_zz;
    const float prr= two_strain_xy*two_strain_xy
                   + two_strain_xz*two_strain_xz
                   + two_strain_yz*two_strain_yz + pow1+pow1;
    const float visc_sps=smag*sqrt(prr);
    const float div_u=two_strain_xx+two_strain_yy+two_strain_zz;
    const float sps_k=visc_sps*div_u; //-Factor 2/3 is included in smag constant.
    const float sps_blin=blin*prr;
    const float sumsps=-(sps_k+sps_blin);
    const float twovisc_sps=(visc_sps+visc_sps);
    float one_rho=1.0f/velrho[p1].w;
    //-Computes new values of tau/rho^2.
    const float tau_xx=one_rho*(twovisc_sps*two_strain_xx +sumsps);
    const float tau_xy=one_rho*(visc_sps   *two_strain_xy);
    tau_rho2[p1*3]=make_float2(tau_xx,tau_xy);
    const float tau_xz=one_rho*(visc_sps   *two_strain_xz);
    const float tau_yy=one_rho*(twovisc_sps*two_strain_yy +sumsps);
    tau_rho2[p1*3+1]=make_float2(tau_xz,tau_yy);
    const float tau_yz=one_rho*(visc_sps   *two_strain_yz);
    const float tau_zz=one_rho*(twovisc_sps*two_strain_zz +sumsps);
    tau_rho2[p1*3+2]=make_float2(tau_yz,tau_zz);
  }
}

//==============================================================================
/// Computes sub-particle stress tensor divided by rho^2 (tau/rho^2) for SPS 
/// turbulence model.   
//==============================================================================
void ComputeSpsTau(unsigned np,unsigned npb,float smag,float blin
  ,const float4* velrho,const tsymatrix3f* sps2strain,tsymatrix3f* tau_rho2
  ,cudaStream_t stm)
{
  const unsigned npf=np-npb;
  if(npf){
    dim3 sgridf=GetSimpleGridSize(npf,SPHBSIZE);
    KerComputeSpsTau <<<sgridf,SPHBSIZE,0,stm>>> (npf,npb,smag,blin,velrho
      ,(const float2*)sps2strain,(float2*)tau_rho2);
  }
}


//##############################################################################
//# Kernels para ComputeStep (position)
//# Kernels for ComputeStep (position)
//##############################################################################
//------------------------------------------------------------------------------
/// Updates particle position according to displacement.
/// Actualizacion de posicion de particulas segun desplazamiento.
//------------------------------------------------------------------------------
template<bool periactive,bool floatings> __global__ void KerComputeStepPos(
  unsigned n,unsigned pini,const double2* movxy,const double* movz
  ,double2* posxy,double* posz,unsigned* dcell,typecode* code)
{
  unsigned pt=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pt<n){
    unsigned p=pt+pini;
    const typecode rcode=code[p];
    const bool outrhop=CODE_IsOutRho(rcode);
    const bool fluid=(!floatings || CODE_IsFluid(rcode));
    const bool normal=(!periactive || outrhop || CODE_IsNormal(rcode));
    if(normal && fluid){ //-Does not apply to periodic or floating particles. | No se aplica a particulas periodicas o floating.
      const double2 rmovxy=movxy[p];
      KerUpdatePos<periactive>(posxy[p],posz[p],rmovxy.x,rmovxy.y,movz[p],outrhop,p,posxy,posz,dcell,code);
    }
    //-In case of floating maintains the original position.
    //-En caso de floating mantiene la posicion original.
  }
}

//==============================================================================
/// Updates particle position according to displacement.
/// Actualizacion de posicion de particulas segun desplazamiento.
//==============================================================================
void ComputeStepPos(byte periactive,bool floatings,unsigned np,unsigned npb
  ,const double2* movxy,const double* movz
  ,double2* posxy,double* posz,unsigned* dcell,typecode* code)
{
  const unsigned pini=npb;
  const unsigned npf=np-pini;
  if(npf){
    dim3 sgrid=GetSimpleGridSize(npf,SPHBSIZE);
    if(periactive){ const bool peri=true;
      if(floatings)KerComputeStepPos<peri,true>  <<<sgrid,SPHBSIZE>>> (npf,pini,movxy,movz,posxy,posz,dcell,code);
      else         KerComputeStepPos<peri,false> <<<sgrid,SPHBSIZE>>> (npf,pini,movxy,movz,posxy,posz,dcell,code);
    }
    else{ const bool peri=false;
      if(floatings)KerComputeStepPos<peri,true>  <<<sgrid,SPHBSIZE>>> (npf,pini,movxy,movz,posxy,posz,dcell,code);
      else         KerComputeStepPos<peri,false> <<<sgrid,SPHBSIZE>>> (npf,pini,movxy,movz,posxy,posz,dcell,code);
    }
  }
}

//------------------------------------------------------------------------------
/// Updates particle position according to displacement.
/// Actualizacion de posicion de particulas segun desplazamiento.
//------------------------------------------------------------------------------
template<bool periactive,bool floatings> __global__ void KerComputeStepPos2(
  unsigned n,unsigned pini,const double2* posxypre,const double* poszpre
  ,const double2* movxy,const double* movz,double2* posxy,double* posz
  ,unsigned* dcell,typecode* code)
{
  unsigned pt=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pt<n){
    unsigned p=pt+pini;
    const typecode rcode=code[p];
    const bool outrhop=CODE_IsOutRho(rcode);
    const bool fluid=(!floatings || CODE_IsFluid(rcode));
    const bool normal=(!periactive || outrhop || CODE_IsNormal(rcode));
    if(normal){//-Does not apply to periodic particles. | No se aplica a particulas periodicas
      if(fluid){//-Only applied for fluid displacement. | Solo se aplica desplazamiento al fluido.
        const double2 rmovxy=movxy[p];
        KerUpdatePos<periactive>(posxypre[p],poszpre[p],rmovxy.x,rmovxy.y,movz[p],outrhop,p,posxy,posz,dcell,code);
      }
      else{ //-Copy position of floating particles.
        posxy[p]=posxypre[p];
        posz[p]=poszpre[p];
      }
    }
  }
}

//==============================================================================
/// Updates particle position according to displacement.
/// Actualizacion de posicion de particulas segun desplazamiento.
//==============================================================================
void ComputeStepPos2(byte periactive,bool floatings,unsigned np,unsigned npb
  ,const double2* posxypre,const double* poszpre,const double2* movxy
  ,const double* movz,double2* posxy,double* posz,unsigned* dcell,typecode* code)
{
  const unsigned pini=npb;
  const unsigned npf=np-pini;
  if(npf){
    dim3 sgrid=GetSimpleGridSize(npf,SPHBSIZE);
    if(periactive){ const bool peri=true;
      if(floatings)KerComputeStepPos2<peri,true>  <<<sgrid,SPHBSIZE>>> (npf,pini,posxypre,poszpre,movxy,movz,posxy,posz,dcell,code);
      else         KerComputeStepPos2<peri,false> <<<sgrid,SPHBSIZE>>> (npf,pini,posxypre,poszpre,movxy,movz,posxy,posz,dcell,code);
    }
    else{ const bool peri=false;
      if(floatings)KerComputeStepPos2<peri,true>  <<<sgrid,SPHBSIZE>>> (npf,pini,posxypre,poszpre,movxy,movz,posxy,posz,dcell,code);
      else         KerComputeStepPos2<peri,false> <<<sgrid,SPHBSIZE>>> (npf,pini,posxypre,poszpre,movxy,movz,posxy,posz,dcell,code);
    }
  }
}



//##############################################################################
//# Kernels for motion.
//# Kernels para Motion
//##############################################################################
//------------------------------------------------------------------------------
/// Computes for a range of particles, their position according to idp[].
/// Calcula para un rango de particulas calcula su posicion segun idp[].
//------------------------------------------------------------------------------
__global__ void KerCalcRidp(unsigned n,unsigned ini,unsigned idini,unsigned idfin
  ,const typecode* code,const unsigned* idp,unsigned* ridp)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    p+=ini;
    unsigned id=idp[p];
    if(idini<=id && id<idfin){
      if(CODE_IsNormal(code[p]))ridp[id-idini]=p;
    }
  }
}
//------------------------------------------------------------------------------
__global__ void KerCalcRidp(unsigned n,unsigned ini,unsigned idini,unsigned idfin
  ,const unsigned* idp,unsigned* ridp)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    p+=ini;
    const unsigned id=idp[p];
    if(idini<=id && id<idfin)ridp[id-idini]=p;
  }
}

//==============================================================================
/// Calculate particle position according to idp[]. When it does not find UINT_MAX.
/// When periactive is false it means there are no duplicate particles (periodic)
/// and all are CODE_NORMAL.
///
/// Calcula posicion de particulas segun idp[]. Cuando no la encuentra es UINT_MAX.
/// Cuando periactive es False sumpone que no hay particulas duplicadas (periodicas)
/// y todas son CODE_NORMAL.
//==============================================================================
void CalcRidp(bool periactive,unsigned np,unsigned pini,unsigned idini
  ,unsigned idfin,const typecode* code,const unsigned* idp,unsigned* ridp
  ,cudaStream_t stm)
{
  //-Assigns values UINT_MAX
  const unsigned nsel=idfin-idini;
  cudaMemset(ridp,255,sizeof(unsigned)*nsel); 
  //-Computes position according to id. | Calcula posicion segun id.
  if(np){
    dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
    if(periactive)KerCalcRidp <<<sgrid,SPHBSIZE,0,stm>>> (np,pini,idini,idfin,code,idp,ridp);
    else          KerCalcRidp <<<sgrid,SPHBSIZE,0,stm>>> (np,pini,idini,idfin,idp,ridp);
  }
}


//------------------------------------------------------------------------------
/// Load current reference position data from particle data.
//------------------------------------------------------------------------------
__global__ void KerLoadPosRef(unsigned pscount,unsigned casenfixed,unsigned np
  ,const double2* posxy,const double* posz,const unsigned* ridpmot
  ,const unsigned* idpref,double3* posref)
{
  unsigned cp=blockIdx.x*blockDim.x + threadIdx.x;
  if(cp<pscount){
    const unsigned iref0=idpref[cp]; //-When object.nid<3 idpref[cp]=UINT_MAX.
    if(iref0<UINT_MAX){
      const unsigned iref=iref0-casenfixed;
      const unsigned p=ridpmot[iref];
      if(p<np){
        const double2 rxy=posxy[p];
        const double rz=posz[p];
        posref[cp]=make_double3(rxy.x,rxy.y,rz);
      }
      else posref[cp]=make_double3(DBL_MAX,DBL_MAX,DBL_MAX);
    }
    else posref[cp]=make_double3(DBL_MAX,DBL_MAX,DBL_MAX);
  }
}

//==============================================================================
/// Load current reference position data from particle data.
//==============================================================================
void LoadPosRef(unsigned pscount,unsigned casenfixed,unsigned np
  ,const double2* posxy,const double* posz,const unsigned* ridpmot
  ,const unsigned* idpref,double3* posref)
{
  //-Computes position according to id. | Calcula posicion segun id.
  if(pscount){
    const dim3 sgrid=GetSimpleGridSize(pscount,SPHBSIZE);
    KerLoadPosRef <<<sgrid,SPHBSIZE>>> (pscount,casenfixed,np,posxy,posz
      ,ridpmot,idpref,posref);
  }
}


//------------------------------------------------------------------------------
/// Applies a linear movement to a set of particles.
/// Aplica un movimiento lineal a un conjunto de particulas.
//------------------------------------------------------------------------------
template<bool periactive> __global__ void KerMoveLinBound(unsigned n,unsigned ini
  ,double3 mvpos,float3 mvvel,const unsigned* ridpmot,double2* posxy,double* posz
  ,unsigned* dcell,float4* velrho,typecode* code)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    int pid=ridpmot[p+ini];
    if(pid>=0){
      //-Computes displacement and updates position.
      KerUpdatePos<periactive>(posxy[pid],posz[pid],mvpos.x,mvpos.y,mvpos.z,false,pid,posxy,posz,dcell,code);
      //-Computes velocity.
      velrho[pid]=make_float4(mvvel.x,mvvel.y,mvvel.z,velrho[pid].w);
    }
  }
}

//==============================================================================
/// Applies a linear movement to a set of particles.
/// Aplica un movimiento lineal a un conjunto de particulas.
//==============================================================================
void MoveLinBound(byte periactive,unsigned np,unsigned ini,tdouble3 mvpos
  ,tfloat3 mvvel,const unsigned* ridpmot,double2* posxy,double* posz
  ,unsigned* dcell,float4* velrho,typecode* code)
{
  dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
  if(periactive)KerMoveLinBound<true>  <<<sgrid,SPHBSIZE>>> (np,ini,Double3(mvpos),Float3(mvvel),ridpmot,posxy,posz,dcell,velrho,code);
  else          KerMoveLinBound<false> <<<sgrid,SPHBSIZE>>> (np,ini,Double3(mvpos),Float3(mvvel),ridpmot,posxy,posz,dcell,velrho,code);
}


//------------------------------------------------------------------------------
/// Applies a matrix movement to a set of particles.
/// Aplica un movimiento matricial a un conjunto de particulas.
//------------------------------------------------------------------------------
template<bool periactive,bool simulate2d> __global__ void KerMoveMatBound(
  unsigned n,unsigned ini,tmatrix4d m,double dt,const unsigned* ridmot
  ,double2* posxy,double* posz,unsigned* dcell,float4* velrho,typecode* code
  ,float3* boundnor)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    int pid=ridmot[p+ini];
    if(pid>=0){
      double2 rxy=posxy[pid];
      double3 rpos=make_double3(rxy.x,rxy.y,posz[pid]);
      //-Computes new position.
      double3 rpos2;
      rpos2.x= rpos.x*m.a11 + rpos.y*m.a12 + rpos.z*m.a13 + m.a14;
      rpos2.y= rpos.x*m.a21 + rpos.y*m.a22 + rpos.z*m.a23 + m.a24;
      rpos2.z= rpos.x*m.a31 + rpos.y*m.a32 + rpos.z*m.a33 + m.a34;
      if(simulate2d)rpos2.y=rpos.y;
      //-Computes displacement and updates position.
      const double dx=rpos2.x-rpos.x;
      const double dy=rpos2.y-rpos.y;
      const double dz=rpos2.z-rpos.z;
      KerUpdatePos<periactive>(make_double2(rpos.x,rpos.y),rpos.z,dx,dy,dz,false,pid,posxy,posz,dcell,code);
      //-Computes velocity.
      velrho[pid]=make_float4(float(dx/dt),float(dy/dt),float(dz/dt),velrho[pid].w);
      //-Computes normal.
      if(boundnor){
        const float3 bnor=boundnor[pid];
        const double3 gs=make_double3(rpos.x+bnor.x,rpos.y+bnor.y,rpos.z+bnor.z);
        const double gs2x=gs.x*m.a11 + gs.y*m.a12 + gs.z*m.a13 + m.a14;
        const double gs2y=gs.x*m.a21 + gs.y*m.a22 + gs.z*m.a23 + m.a24;
        const double gs2z=gs.x*m.a31 + gs.y*m.a32 + gs.z*m.a33 + m.a34;
        boundnor[pid]=make_float3(gs2x-rpos2.x,gs2y-rpos2.y,gs2z-rpos2.z);
      }
    }
  }
}

//==============================================================================
/// Applies a matrix movement to a set of particles.
/// Aplica un movimiento matricial a un conjunto de particulas.
//==============================================================================
void MoveMatBound(byte periactive,bool simulate2d,unsigned np,unsigned ini
  ,tmatrix4d m,double dt,const unsigned* ridpmot,double2* posxy,double* posz
  ,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor)
{
  dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
  if(periactive){ const bool peri=true;
    if(simulate2d)KerMoveMatBound<peri,true>  <<<sgrid,SPHBSIZE>>> (np,ini,m,dt,ridpmot,posxy,posz,dcell,velrho,code,boundnor);
    else          KerMoveMatBound<peri,false> <<<sgrid,SPHBSIZE>>> (np,ini,m,dt,ridpmot,posxy,posz,dcell,velrho,code,boundnor);
  }
  else{ const bool peri=false;
    if(simulate2d)KerMoveMatBound<peri,true>  <<<sgrid,SPHBSIZE>>> (np,ini,m,dt,ridpmot,posxy,posz,dcell,velrho,code,boundnor);
    else          KerMoveMatBound<peri,false> <<<sgrid,SPHBSIZE>>> (np,ini,m,dt,ridpmot,posxy,posz,dcell,velrho,code,boundnor);
  }
}

//<vs_chronofea_ini>
//##############################################################################
//# Kernels for FEA particles motion.
//##############################################################################
//------------------------------------------------------------------------------
/// Applies a matrix movement to a set of particles.
/// Aplica un movimiento matricial a un conjunto de particulas.
//------------------------------------------------------------------------------
template<bool periactive,bool simulate2d> __global__ void KerMovePartsFea(unsigned n
  ,unsigned ini,double dt,const unsigned *ftridp,const unsigned *idp,const unsigned idbegin
  ,const double2 *cpyposxy,const double *cpyposz,const float3 *cpyboundnor
  ,double2 *posxy,double *posz,unsigned *dcell,float4 *velrho,typecode* code
  ,float3 *boundnor)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    int pid=ftridp[p+ini];
    if(pid>=0){
      const unsigned id=idp[pid];
      if(id<idbegin || id>=idbegin+n)return;
      const unsigned cid=id-idbegin;
      const double2 rxy=posxy[pid];
      const double  rz =posz [pid];
      const double2 cxy=cpyposxy[cid];
      const double  cz =cpyposz [cid];
      //-Computes displacement and updates position.
      const double dx=cxy.x-rxy.x;
      const double dy=(simulate2d?0:cxy.y-rxy.y);
      const double dz=cz-rz;
      KerUpdatePos<periactive>(rxy,rz,dx,dy,dz,false,pid,posxy,posz,dcell,code);
      //-Computes velocity.
      velrho[pid]=make_float4(float(dx/dt),float(dy/dt),float(dz/dt),velrho[pid].w);
      //-Computes normal.
      if(boundnor)boundnor[pid]=cpyboundnor[cid];
    }
  }
}

//==============================================================================
/// Applies a matrix movement to a set of particles.
/// Aplica un movimiento matricial a un conjunto de particulas.
//==============================================================================
void MovePartsFea(byte periactive,bool simulate2d,unsigned np,unsigned ini
  ,unsigned idbegin,double dt,const unsigned *ftridp,const unsigned *idp
  ,const double2 *cpyposxy,const double *cpyposz,const float3 *cpyboundnor
  ,double2 *posxy,double *posz,unsigned *dcell,float4 *velrho,typecode* code
  ,float3 *boundnor)
{
  dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
  if(periactive){ const bool peri=true;
    if(simulate2d)KerMovePartsFea<peri,true > <<<sgrid,SPHBSIZE>>> (np,ini,dt,ftridp,idp,idbegin,cpyposxy,cpyposz,cpyboundnor,posxy,posz,dcell,velrho,code,boundnor);
    else          KerMovePartsFea<peri,false> <<<sgrid,SPHBSIZE>>> (np,ini,dt,ftridp,idp,idbegin,cpyposxy,cpyposz,cpyboundnor,posxy,posz,dcell,velrho,code,boundnor);
  }
  else{ const bool peri=false;
    if(simulate2d)KerMovePartsFea<peri,true > <<<sgrid,SPHBSIZE>>> (np,ini,dt,ftridp,idp,idbegin,cpyposxy,cpyposz,cpyboundnor,posxy,posz,dcell,velrho,code,boundnor);
    else          KerMovePartsFea<peri,false> <<<sgrid,SPHBSIZE>>> (np,ini,dt,ftridp,idp,idbegin,cpyposxy,cpyposz,cpyboundnor,posxy,posz,dcell,velrho,code,boundnor);
  }
}

//------------------------------------------------------------------------------
/// Projects a section vector onto the plane normal to the beam tangent.
//------------------------------------------------------------------------------
__device__ inline double3 KerProjectSectionVector(const double3 v,const double3 tangent){
  const double projection=cumath::DotDouble3(v,tangent);
  const double3 parallel=cumath::MulDouble3(tangent,projection);
  const double3 projected=cumath::SubDouble3(v,parallel);
  return(cumath::UnitDouble3(projected));
}

//------------------------------------------------------------------------------
/// Rotates a vector around a unit axis.
//------------------------------------------------------------------------------
__device__ inline double3 KerRotateAroundAxis(const double3 v,const double3 axis,const double angle){
  const double c=cos(angle);
  const double s=sin(angle);
  const double3 termcos=cumath::MulDouble3(v,c);
  const double3 termsin=cumath::MulDouble3(cumath::CrossDouble3(axis,v),s);
  const double3 termaxis=cumath::MulDouble3(axis,cumath::DotDouble3(axis,v)*(1.-c));
  const double3 rotatedplane=cumath::AddDouble3(termcos,termsin);
  return(cumath::AddDouble3(rotatedplane,termaxis));
}

//------------------------------------------------------------------------------
/// Returns the signed angle from a to b around the beam tangent.
//------------------------------------------------------------------------------
__device__ inline double KerSignedAngleAroundTangent(const double3 a,const double3 b,const double3 tangent){
  const double sinang=cumath::DotDouble3(tangent,cumath::CrossDouble3(a,b));
  const double cosang=cumath::DotDouble3(a,b);
  return(atan2(sinang,cosang));
}

//------------------------------------------------------------------------------
/// Computes a particle point from beam local coordinates using precomputed frames.
//------------------------------------------------------------------------------
template<bool simulate2d> __device__ double3 KerFeaBeamFramePoint(unsigned seg
  ,const float3 local,unsigned nodecount,bool userot,const double3* nodpos
  ,const double3* nodvec1,const double3* nodvec2,const double3* segtan0
  ,const double3* segtan1,const double* seglen)
{
  if(seg+1>=nodecount)return(nodpos[seg<nodecount?seg:nodecount-1]);
  const double s=cumath::Clamp01(double(local.z));
  const double3 p0=nodpos[seg];
  const double3 p1=nodpos[seg+1];
  double3 chord=cumath::SubDouble3(p1,p0);
  double3 tangent=cumath::UnitDouble3(chord);
  if(!cumath::IsValidDouble3(tangent))tangent=make_double3(1,0,0);
  double3 center=cumath::AddDouble3(p0,cumath::MulDouble3(chord,s));

  //-Use cubic Hermite data when node rotations are available.
  if(userot && segtan0 && segtan1 && seglen){
    const double len=seglen[seg];
    if(len>1e-12){
      const double3 t0=segtan0[seg];
      const double3 t1=segtan1[seg];
      const double s2=s*s;
      const double s3=s2*s;
      const double h00= 2.*s3-3.*s2+1.;
      const double h10=    s3-2.*s2+s;
      const double h01=-2.*s3+3.*s2;
      const double h11=    s3-   s2;
      const double3 c0=cumath::MulDouble3(p0,h00);
      const double3 c1=cumath::MulDouble3(t0,h10*len);
      const double3 c2=cumath::MulDouble3(p1,h01);
      const double3 c3=cumath::MulDouble3(t1,h11*len);
      const double3 c01=cumath::AddDouble3(c0,c1);
      const double3 c23=cumath::AddDouble3(c2,c3);
      center=cumath::AddDouble3(c01,c23);

      const double3 d0=cumath::MulDouble3(p0,6.*s2-6.*s);
      const double3 d1=cumath::MulDouble3(t0,(3.*s2-4.*s+1.)*len);
      const double3 d2=cumath::MulDouble3(p1,-6.*s2+6.*s);
      const double3 d3=cumath::MulDouble3(t1,(3.*s2-2.*s)*len);
      const double3 d01=cumath::AddDouble3(d0,d1);
      const double3 d23=cumath::AddDouble3(d2,d3);
      const double3 deriv=cumath::AddDouble3(d01,d23);
      const double3 htangent=cumath::UnitDouble3(deriv);
      if(cumath::IsValidDouble3(htangent))tangent=htangent;
    }
  }

  //-Reconstruct the local section axes and keep fallbacks for degenerate vectors.
  double3 v10=KerProjectSectionVector(nodvec1[seg],tangent);
  double3 v11=KerProjectSectionVector(nodvec1[seg+1],tangent);
  double3 v1=make_double3(0,0,0);
  if(simulate2d){
    const double3 v10w=cumath::MulDouble3(v10,1.-s);
    const double3 v11w=cumath::MulDouble3(v11,s);
    const double3 vblend=cumath::AddDouble3(v10w,v11w);
    v1=KerProjectSectionVector(vblend,tangent);
  }
  else if(cumath::IsValidDouble3(v10) && cumath::IsValidDouble3(v11)){
    const double twist=KerSignedAngleAroundTangent(v10,v11,tangent);
    v1=KerProjectSectionVector(KerRotateAroundAxis(v10,tangent,twist*s),tangent);
  }
  if(!cumath::IsValidDouble3(v1)){
    const double3 v0w=cumath::MulDouble3(nodvec1[seg],1.-s);
    const double3 v1w=cumath::MulDouble3(nodvec1[seg+1],s);
    const double3 vblend=cumath::AddDouble3(v0w,v1w);
    v1=KerProjectSectionVector(vblend,tangent);
  }
  if(!cumath::IsValidDouble3(v1))v1=KerProjectSectionVector(nodvec1[seg],tangent);
  if(!cumath::IsValidDouble3(v1))v1=nodvec1[seg];
  const double3 localx=cumath::MulDouble3(v1,double(local.x));
  if(simulate2d)return(cumath::AddDouble3(center,localx));
  double3 v2=cumath::UnitDouble3(cumath::CrossDouble3(v1,tangent));
  if(!cumath::IsValidDouble3(v2)){
    const double3 v0w=cumath::MulDouble3(nodvec2[seg],1.-s);
    const double3 v1w=cumath::MulDouble3(nodvec2[seg+1],s);
    const double3 vblend=cumath::AddDouble3(v0w,v1w);
    v2=KerProjectSectionVector(vblend,tangent);
    if(!cumath::IsValidDouble3(v2))v2=nodvec2[seg];
  }
  const double3 localy=cumath::MulDouble3(v2,double(local.y));
  const double3 localxy=cumath::AddDouble3(localx,localy);
  return(cumath::AddDouble3(center,localxy));
}

//------------------------------------------------------------------------------
/// Updates FEA particles computing beam-frame motion directly on GPU.
//------------------------------------------------------------------------------
template<bool periactive,bool simulate2d> __global__ void KerMovePartsFeaBeam(unsigned n,unsigned ini,unsigned idbegin,double dt
  ,unsigned nodecount,bool userot,const unsigned* ftridp,const unsigned* idp
  ,const unsigned* partnodnum,const float3* partnodpos,const float3* partnodnor
  ,const double3* nodpos,const double3* nodvec1,const double3* nodvec2
  ,const double3* segtan0,const double3* segtan1,const double* seglen
  ,double2* posxy,double* posz,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor)
{
  const unsigned cp=blockIdx.x*blockDim.x+threadIdx.x;
  if(cp<n){
    const unsigned pid=ftridp[cp+ini];
    if(pid!=UINT_MAX){
      const unsigned id=idp[pid];
      if(id<idbegin || id>=idbegin+n)return;
      const unsigned cid=id-idbegin;
      const unsigned cn=partnodnum[cid];
      if(cn+1>=nodecount)return;
      const double2 rxy=posxy[pid];
      const double rz=posz[pid];
      const double3 ps=KerFeaBeamFramePoint<simulate2d>(cn,partnodpos[cid],nodecount,userot,nodpos,nodvec1,nodvec2,segtan0,segtan1,seglen);
      const double dx=ps.x-rxy.x;
      const double dy=(simulate2d?0.:ps.y-rxy.y);
      const double dz=ps.z-rz;
      KerUpdatePos<periactive>(rxy,rz,dx,dy,dz,false,pid,posxy,posz,dcell,code);
      const double invdt=(dt>1e-12?1./dt:0.);
      velrho[pid]=make_float4(float(dx*invdt),float(dy*invdt),float(dz*invdt),velrho[pid].w);
      if(boundnor && partnodnor){
        const float3 pn=partnodnor[cid];
        if(pn.x!=FLT_MAX){
          const double3 psg=KerFeaBeamFramePoint<simulate2d>(cn,pn,nodecount,userot,nodpos,nodvec1,nodvec2,segtan0,segtan1,seglen);
          boundnor[pid]=make_float3(float(psg.x-ps.x),float(psg.y-ps.y),float(psg.z-ps.z));
        }
        else boundnor[pid]=make_float3(0,0,0);
      }
    }
  }
}

//==============================================================================
/// Updates FEA particles computing beam-frame motion directly on GPU.
//==============================================================================
void MovePartsFeaBeam(byte periactive,bool simulate2d,bool userot,unsigned np,unsigned ini,unsigned idbegin,double dt
  ,unsigned nodecount,const unsigned* ftridp,const unsigned* idp
  ,const unsigned* partnodnum,const float3* partnodpos,const float3* partnodnor
  ,const double3* nodpos,const double3* nodvec1,const double3* nodvec2
  ,const double3* segtan0,const double3* segtan1,const double* seglen
  ,double2* posxy,double* posz,unsigned* dcell,float4* velrho,typecode* code,float3* boundnor)
{
  dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
  if(periactive){ const bool peri=true;
    if(simulate2d)KerMovePartsFeaBeam<peri,true ><<<sgrid,SPHBSIZE>>>(np,ini,idbegin,dt,nodecount,userot,ftridp,idp,partnodnum,partnodpos,partnodnor,nodpos,nodvec1,nodvec2,segtan0,segtan1,seglen,posxy,posz,dcell,velrho,code,boundnor);
    else          KerMovePartsFeaBeam<peri,false><<<sgrid,SPHBSIZE>>>(np,ini,idbegin,dt,nodecount,userot,ftridp,idp,partnodnum,partnodpos,partnodnor,nodpos,nodvec1,nodvec2,segtan0,segtan1,seglen,posxy,posz,dcell,velrho,code,boundnor);
  }
  else{ const bool peri=false;
    if(simulate2d)KerMovePartsFeaBeam<peri,true ><<<sgrid,SPHBSIZE>>>(np,ini,idbegin,dt,nodecount,userot,ftridp,idp,partnodnum,partnodpos,partnodnor,nodpos,nodvec1,nodvec2,segtan0,segtan1,seglen,posxy,posz,dcell,velrho,code,boundnor);
    else          KerMovePartsFeaBeam<peri,false><<<sgrid,SPHBSIZE>>>(np,ini,idbegin,dt,nodecount,userot,ftridp,idp,partnodnum,partnodpos,partnodnor,nodpos,nodvec1,nodvec2,segtan0,segtan1,seglen,posxy,posz,dcell,velrho,code,boundnor);
  }
}
//<vs_chronofea_end>


//##############################################################################
//# Kernels for normal vector motion.
//##############################################################################
//------------------------------------------------------------------------------
/// Applies a matrix movement to a set of particles.
/// Aplica un movimiento matricial a un conjunto de particulas.
//------------------------------------------------------------------------------
__global__ void KerFtNormalsUpdate(unsigned n,unsigned fpini
  ,double a11,double a12,double a13,double a21,double a22,double a23
  ,double a31,double a32,double a33
  ,const unsigned* ridpmot,float3* boundnor)
{
  const unsigned fp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of floating particle.
  if(fp<n){
    const unsigned p=ridpmot[fp+fpini];
    if(p!=UINT_MAX){
      float3 rnor=boundnor[p];
      const double nx=rnor.x;
      const double ny=rnor.y;
      const double nz=rnor.z;
      rnor.x=float(a11*nx + a12*ny + a13*nz);
      rnor.y=float(a21*nx + a22*ny + a23*nz);
      rnor.z=float(a31*nx + a32*ny + a33*nz);
      boundnor[p]=rnor;
    }
  }
}

//==============================================================================
/// Applies a matrix movement to a set of particles.
/// Aplica un movimiento matricial a un conjunto de particulas.
//==============================================================================
void FtNormalsUpdate(unsigned np,unsigned ini,tmatrix4d m,const unsigned* ridpmot
  ,float3* boundnor)
{
  dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
  if(np)KerFtNormalsUpdate <<<sgrid,SPHBSIZE>>> (np,ini,m.a11,m.a12,m.a13
    ,m.a21,m.a22,m.a23,m.a31,m.a32,m.a33,ridpmot,boundnor);
}



//##############################################################################
//# Kernels for MLPistons motion.
//##############################################################################
//------------------------------------------------------------------------------
/// Applies movement and velocity of piston 1D to a group of particles.
/// Aplica movimiento y velocidad de piston 1D a conjunto de particulas.
//------------------------------------------------------------------------------
template<byte periactive> __global__ void KerMovePiston1d(unsigned n,unsigned idini
  ,double dp,double poszmin,unsigned poszcount,const byte* pistonid
  ,const double* movx,const double* velx,const unsigned* ridpmv,double2* posxy
  ,double* posz,unsigned* dcell,float4* velrho,typecode* code)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle
  if(p<n){
    const unsigned id=p+idini;
    int pid=ridpmv[id];
    if(pid>=0){
      const unsigned pisid=pistonid[CODE_GetTypeValue(code[pid])];
      if(pisid<255){
        const double2 rpxy=posxy[pid];
        const double rpz=posz[pid];
        const unsigned cz=unsigned((rpz-poszmin)/dp);
        const double rmovx=(cz<poszcount? movx[pisid*poszcount+cz]: 0);
        const float rvelx=float(cz<poszcount? velx[pisid*poszcount+cz]: 0);
        //-Updates position.
        KerUpdatePos<periactive>(rpxy,rpz,rmovx,0,0,false,pid,posxy,posz,dcell,code);
        //-Updates velocity.
        velrho[pid].x=rvelx;
      }
    }
  }
}

//==============================================================================
/// Applies movement and velocity of piston 1D to a group of particles.
/// Aplica movimiento y velocidad de piston 1D a conjunto de particulas.
//==============================================================================
void MovePiston1d(bool periactive,unsigned np,unsigned idini
  ,double dp,double poszmin,unsigned poszcount,const byte* pistonid
  ,const double* movx,const double* velx,const unsigned* ridpmv,double2* posxy
  ,double* posz,unsigned* dcell,float4* velrho,typecode* code)
{
  if(np){
    dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
    if(periactive)KerMovePiston1d<true>  <<<sgrid,SPHBSIZE>>> (np,idini,dp,poszmin,poszcount,pistonid,movx,velx,ridpmv,posxy,posz,dcell,velrho,code);
    else          KerMovePiston1d<false> <<<sgrid,SPHBSIZE>>> (np,idini,dp,poszmin,poszcount,pistonid,movx,velx,ridpmv,posxy,posz,dcell,velrho,code);
  }
}

//------------------------------------------------------------------------------
/// Applies movement and velocity of piston 2D to a group of particles.
/// Aplica movimiento y velocidad de piston 2D a conjunto de particulas.
//------------------------------------------------------------------------------
template<byte periactive> __global__ void KerMovePiston2d(unsigned n,unsigned idini
  ,double dp,double posymin,double poszmin,unsigned poszcount,const double* movx
  ,const double* velx,const unsigned* ridpmot,double2* posxy,double* posz
  ,unsigned* dcell,float4* velrho,typecode* code)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle
  if(p<n){
    const unsigned id=p+idini;
    int pid=ridpmot[id];
    if(pid>=0){
      const double2 rpxy=posxy[pid];
      const double rpz=posz[pid];
      const unsigned cy=unsigned((rpxy.y-posymin)/dp);
      const unsigned cz=unsigned((rpz-poszmin)/dp);
      const double rmovx=(cz<poszcount? movx[cy*poszcount+cz]: 0);
      const float rvelx=float(cz<poszcount? velx[cy*poszcount+cz]: 0);
      //-Actualiza posicion.
      KerUpdatePos<periactive>(rpxy,rpz,rmovx,0,0,false,pid,posxy,posz,dcell,code);
      //-Actualiza velocidad.
      velrho[pid].x=rvelx;
    }
  }
}

//==============================================================================
/// Applies movement and velocity of piston 2D to a group of particles.
/// Aplica movimiento y velocidad de piston 2D a conjunto de particulas.
//==============================================================================
void MovePiston2d(bool periactive,unsigned np,unsigned idini,double dp
  ,double posymin,double poszmin,unsigned poszcount,const double* movx
  ,const double* velx,const unsigned* ridpmot,double2* posxy,double* posz
  ,unsigned* dcell,float4* velrho,typecode* code)
{
  if(np){
    dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
    if(periactive)KerMovePiston2d<true>  <<<sgrid,SPHBSIZE>>> (np,idini,dp,posymin,poszmin,poszcount,movx,velx,ridpmot,posxy,posz,dcell,velrho,code);
    else          KerMovePiston2d<false> <<<sgrid,SPHBSIZE>>> (np,idini,dp,posymin,poszmin,poszcount,movx,velx,ridpmot,posxy,posz,dcell,velrho,code);
  }
}


//##############################################################################
//# Kernels for Floating bodies.
//##############################################################################
//==============================================================================
/// Computes distance between floating and centre particles according to periodic conditions.
/// Calcula distancia entre pariculas floating y centro segun condiciones periodicas.
//==============================================================================
template<bool periactive> __device__ void KerFtPeriodicDist(double px,double py
  ,double pz,double cenx,double ceny,double cenz,float radius,float& dx
  ,float& dy,float& dz)
{
  if(periactive){
    double ddx=px-cenx;
    double ddy=py-ceny;
    double ddz=pz-cenz;
    const unsigned peri=CTE.periactive;
    if(PERI_AxisX(peri) && fabs(ddx)>radius){
      if(ddx>0){ ddx+=CTE.xperincx; ddy+=CTE.xperincy; ddz+=CTE.xperincz; }
      else{      ddx-=CTE.xperincx; ddy-=CTE.xperincy; ddz-=CTE.xperincz; }
    }
    if(PERI_AxisY(peri) && fabs(ddy)>radius){
      if(ddy>0){ ddx+=CTE.yperincx; ddy+=CTE.yperincy; ddz+=CTE.yperincz; }
      else{      ddx-=CTE.yperincx; ddy-=CTE.yperincy; ddz-=CTE.yperincz; }
    }
    if(PERI_AxisZ(peri) && fabs(ddz)>radius){
      if(ddz>0){ ddx+=CTE.zperincx; ddy+=CTE.zperincy; ddz+=CTE.zperincz; }
      else{      ddx-=CTE.zperincx; ddy-=CTE.zperincy; ddz-=CTE.zperincz; }
    }
    dx=float(ddx);
    dy=float(ddy);
    dz=float(ddz);
  }
  else{
    dx=float(px-cenx);
    dy=float(py-ceny);
    dz=float(pz-cenz);
  }
}

//------------------------------------------------------------------------------
/// Calculate summation: face, fomegaace in ftoforcessum[].
/// Calcula suma de face y fomegaace a partir de particulas floating en ftoforcessum[].
//------------------------------------------------------------------------------
template<bool periactive> __global__ void KerFtPartsSumAce( //ftodatp={pini-CaseNfixed,np,radius,massp}
  const float4* ftodatp,const double3* ftocenter,const unsigned* ridpmot
  ,const double2* posxy,const double* posz,const float3* ace
  ,float3* ftoacelinang)
{
  extern __shared__ float racelinx[];
  float* raceliny=racelinx+blockDim.x;
  float* racelinz=raceliny+blockDim.x;
  float* raceangx=racelinz+blockDim.x;
  float* raceangy=raceangx+blockDim.x;
  float* raceangz=raceangy+blockDim.x;

  const unsigned tid=threadIdx.x;  //-Thread number.
  const unsigned cf=blockIdx.x;    //-Floating number.
  
  //-Loads floating data.
  const float4 rfdata=ftodatp[cf];
  const unsigned fpini=(unsigned)__float_as_int(rfdata.x);
  const unsigned fnp=(unsigned)__float_as_int(rfdata.y);
  const float fradius=rfdata.z;
  //const float fmassp=rfdata.w;
  const double3 rcenter=ftocenter[cf];

  //-Initialises shared memory to zero.
  const unsigned ntid=(fnp<blockDim.x? fnp: blockDim.x); //-Number of used threads. | Numero de threads utilizados.
  if(tid<ntid){
    racelinx[tid]=raceliny[tid]=racelinz[tid]=0;
    raceangx[tid]=raceangy[tid]=raceangz[tid]=0;
  }

  //-Computes data in shared memory. | Calcula datos en memoria shared.
  const unsigned nfor=unsigned((fnp+blockDim.x-1)/blockDim.x);
  for(unsigned cfor=0;cfor<nfor;cfor++){
    unsigned p=cfor*blockDim.x+tid;
    if(p<fnp){
      const unsigned rp=ridpmot[p+fpini];
      if(rp!=UINT_MAX){
        const float3 acep=ace[rp];
        racelinx[tid]+=acep.x; raceliny[tid]+=acep.y; racelinz[tid]+=acep.z;
        //-Computes distance from the centre. | Calcula distancia al centro.
        const double2 rposxy=posxy[rp];
        float dx,dy,dz;
        KerFtPeriodicDist<periactive>(rposxy.x,rposxy.y,posz[rp],rcenter.x,rcenter.y,rcenter.z,fradius,dx,dy,dz);
        //-Computes omegaace.
        raceangx[tid]+=(acep.z*dy - acep.y*dz);
        raceangy[tid]+=(acep.x*dz - acep.z*dx);
        raceangz[tid]+=(acep.y*dx - acep.x*dy);
      }
    }
  }

  //-Reduces data in shared memory and stores results.
  //-Reduce datos de memoria shared y guarda resultados.
  __syncthreads();
  if(!tid){
    float3 acelin=make_float3(0,0,0);
    float3 aceang=make_float3(0,0,0);
    for(unsigned c=0;c<ntid;c++){
      acelin.x+=racelinx[c];  acelin.y+=raceliny[c];  acelin.z+=racelinz[c];
      aceang.x+=raceangx[c];  aceang.y+=raceangy[c];  aceang.z+=raceangz[c];
    }
    //-Stores results in ftoacelinang[].
    const unsigned cf2=cf*2;
    ftoacelinang[cf2  ]=acelin;
    ftoacelinang[cf2+1]=aceang;
  }
}

//==============================================================================
/// Calculate summation: face, fomegaace in ftoforcessum[].
/// Calcula suma de face y fomegaace a partir de particulas floating en ftoforcessum[].
//==============================================================================
void FtPartsSumAce(bool periactive,unsigned ftcount
  ,const float4* ftodatp,const double3* ftocenter,const unsigned* ridpmot
  ,const double2* posxy,const double* posz,const float3* ace
  ,float3* ftoacelinang,cudaStream_t stm)
{
  if(ftcount){
    const unsigned bsize=256;
    const unsigned smem=sizeof(float)*(3+3)*bsize;
    dim3 sgrid=GetSimpleGridSize(ftcount*bsize,bsize);
    if(periactive)KerFtPartsSumAce<true>  <<<sgrid,bsize,smem,stm>>> (ftodatp,ftocenter,ridpmot,posxy,posz,ace,ftoacelinang);
    else          KerFtPartsSumAce<false> <<<sgrid,bsize,smem,stm>>> (ftodatp,ftocenter,ridpmot,posxy,posz,ace,ftoacelinang);
  }
}

//------------------------------------------------------------------------------
/// Updates information and particles of floating bodies.
//------------------------------------------------------------------------------
template<bool periactive,bool mdbc2> __global__ void KerFtPartsUpdate(double dt
  ,bool updatenormals,unsigned np,unsigned fpini,float fradius,tmatrix4d mat
  ,float3 fvel,float3 fomega,double3 fcenter
  ,const unsigned* ridpmot,double2* posxy,double* posz,float4* velrho
  ,unsigned* dcell,typecode* code,float3* boundnor,float3* motionvel
  ,float3* motionace)
{
  const unsigned fp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(fp<np){
    const int p=ridpmot[fp+fpini];
    if(p>=0){
      float4 vr=velrho[p];
      //-Computes displacement and updates position.
      const double dx=dt*double(vr.x);
      const double dy=dt*double(vr.y);
      const double dz=dt*double(vr.z);
      const double2 rxy=posxy[p];
      KerUpdatePos<periactive>(rxy,posz[p],dx,dy,dz,false,p,posxy,posz,dcell,code);
      //-Computes and updates velocity.
      const double2 rposxy=posxy[p];
      float distx,disty,distz;
      KerFtPeriodicDist<periactive>(rposxy.x,rposxy.y,posz[p],fcenter.x,fcenter.y,fcenter.z,fradius,distx,disty,distz);
      vr.x=fvel.x+(fomega.y*distz - fomega.z*disty);
      vr.y=fvel.y+(fomega.z*distx - fomega.x*distz);
      vr.z=fvel.z+(fomega.x*disty - fomega.y*distx);
      velrho[p]=vr;
      //-Updates motionvel and motionace for mDBC2.
      if(mdbc2){ //<vs_m2dbc_ini>
        const float3 mvel0=motionvel[p];
        motionace[p]=make_float3(float((double(vr.x)-mvel0.x)/dt),
                                 float((double(vr.y)-mvel0.y)/dt),
                                 float((double(vr.z)-mvel0.z)/dt));
        motionvel[p]=make_float3(vr.x,vr.y,vr.z);
      } //<vs_m2dbc_end>
      //-Updates floating normals for mDBC.
      if(updatenormals){
        const float3 norf=boundnor[p];
        const double norx=norf.x;
        const double nory=norf.y;
        const double norz=norf.z;
        const float nx=float( mat.a11*norx + mat.a12*nory + mat.a13*norz );
        const float ny=float( mat.a21*norx + mat.a22*nory + mat.a23*norz );
        const float nz=float( mat.a31*norx + mat.a32*nory + mat.a33*norz );
        boundnor[p]=make_float3(nx,ny,nz);
      }
    }
  }
}

//==============================================================================
/// Updates information and particles of floating bodies.
//==============================================================================
void FtPartsUpdate(bool periactive,double dt,bool updatenormals
  ,unsigned np,unsigned fpini,float fradius,tmatrix4d mat
  ,tfloat3 fto_vellin,tfloat3 fto_velang,tdouble3 fto_center
  ,const unsigned* ridpmot,double2* posxy,double* posz,float4* velrho
  ,unsigned* dcell,typecode* code,float3* boundnor,float3* motionvel
  ,float3* motionace,cudaStream_t stm)
{
  if(np){
    const unsigned bsize=128; 
    dim3 sgrid=GetSimpleGridSize(np,bsize);
    if(updatenormals && motionvel!=NULL && motionace!=NULL){
      const bool mdbc2=true;
      if(periactive)KerFtPartsUpdate<true ,mdbc2> <<<sgrid,bsize,0,stm>>> (dt,updatenormals,np,fpini,fradius,mat,Float3(fto_vellin),Float3(fto_velang),Double3(fto_center),ridpmot,posxy,posz,velrho,dcell,code,boundnor,motionvel,motionace);
      else          KerFtPartsUpdate<false,mdbc2> <<<sgrid,bsize,0,stm>>> (dt,updatenormals,np,fpini,fradius,mat,Float3(fto_vellin),Float3(fto_velang),Double3(fto_center),ridpmot,posxy,posz,velrho,dcell,code,boundnor,motionvel,motionace); 
    }
    else{
      const bool mdbc2=false;
      if(periactive)KerFtPartsUpdate<true ,mdbc2> <<<sgrid,bsize,0,stm>>> (dt,updatenormals,np,fpini,fradius,mat,Float3(fto_vellin),Float3(fto_velang),Double3(fto_center),ridpmot,posxy,posz,velrho,dcell,code,boundnor,motionvel,motionace);
      else          KerFtPartsUpdate<false,mdbc2> <<<sgrid,bsize,0,stm>>> (dt,updatenormals,np,fpini,fradius,mat,Float3(fto_vellin),Float3(fto_velang),Double3(fto_center),ridpmot,posxy,posz,velrho,dcell,code,boundnor,motionvel,motionace); 
    
    }
  }
}



//##############################################################################
//# Kernels for Periodic conditions
//# Kernels para Periodic conditions
//##############################################################################
//------------------------------------------------------------------------------
/// Marks current periodics to be ignored.
/// Marca las periodicas actuales como ignorar.
//------------------------------------------------------------------------------
__global__ void KerPeriodicIgnore(unsigned n,typecode* code)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    //-Checks code of particles.
    //-Comprueba codigo de particula.
    const typecode rcode=code[p];
    if(CODE_IsPeriodic(rcode))code[p]=CODE_SetOutIgnore(rcode);
  }
}

//==============================================================================
/// Marks current periodics to be ignored.
/// Marca las periodicas actuales como ignorar.
//==============================================================================
void PeriodicIgnore(unsigned n,typecode* code){
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerPeriodicIgnore <<<sgrid,SPHBSIZE>>> (n,code);
  }
}

//------------------------------------------------------------------------------
/// Create list of new periodic particles to be duplicated and 
/// marks old periodics to be ignored.
///
/// Crea lista de nuevas particulas periodicas a duplicar y con delper activado
/// marca las periodicas viejas para ignorar.
//------------------------------------------------------------------------------
__global__ void KerPeriodicMakeList(unsigned n,unsigned pini,unsigned nmax
  ,double3 mapposmin,double3 mapposmax,double3 perinc
  ,const double2* posxy,const double* posz,const typecode* code,unsigned* listp)
{
  extern __shared__ unsigned slist[];
  if(!threadIdx.x)slist[0]=0;
  __syncthreads();
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned p2=p+pini;
    //-Inteacts with normal or periodic particles.
    //-Se queda con particulas normales o periodicas.
    if(CODE_GetSpecialValue(code[p2])<=CODE_PERIODIC){
      //-Obtains particle position.
      const double2 rxy=posxy[p2];
      const double rx=rxy.x,ry=rxy.y;
      const double rz=posz[p2];
      double rx2=rx+perinc.x,ry2=ry+perinc.y,rz2=rz+perinc.z;
      if(mapposmin.x<=rx2 && mapposmin.y<=ry2 && mapposmin.z<=rz2 && rx2<mapposmax.x && ry2<mapposmax.y && rz2<mapposmax.z){
        unsigned cp=atomicAdd(slist,1);  slist[cp+1]=p2;
      }
      rx2=rx-perinc.x; ry2=ry-perinc.y; rz2=rz-perinc.z;
      if(mapposmin.x<=rx2 && mapposmin.y<=ry2 && mapposmin.z<=rz2 && rx2<mapposmax.x && ry2<mapposmax.y && rz2<mapposmax.z){
        unsigned cp=atomicAdd(slist,1);  slist[cp+1]=(p2|0x80000000);
      }
    }
  }
  __syncthreads();
  const unsigned ns=slist[0];
  __syncthreads();
  if(!threadIdx.x && ns)slist[0]=atomicAdd((listp+nmax),ns);
  __syncthreads();
  if(threadIdx.x<ns){
    unsigned cp=slist[0]+threadIdx.x;
    if(cp<nmax)listp[cp]=slist[threadIdx.x+1];
  }
  if(blockDim.x+threadIdx.x<ns){ //-There may be twice as many periodics per thread. | Puede haber el doble de periodicas que threads.
    unsigned cp=blockDim.x+slist[0]+threadIdx.x;
    if(cp<nmax)listp[cp]=slist[blockDim.x+threadIdx.x+1];
  }
}

//==============================================================================
/// Create list of new periodic particles to be duplicated.
/// With stable activated reorders perioc list.
///
/// Crea lista de nuevas particulas periodicas a duplicar.
/// Con stable activado reordena lista de periodicas.
//==============================================================================
unsigned PeriodicMakeList(unsigned n,unsigned pini,bool stable,unsigned nmax
  ,tdouble3 mapposmin,tdouble3 mapposmax,tdouble3 perinc
  ,const double2* posxy,const double* posz,const typecode* code,unsigned* listp)
{
  unsigned count=0;
  if(n){
    //-lspg size list initialized to zero.
    //-Inicializa tamanho de lista lspg a cero.
    cudaMemset(listp+nmax,0,sizeof(unsigned));
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    const unsigned smem=(SPHBSIZE*2+1)*sizeof(unsigned); //-Each particle can leave two new periodic over the counter position. | De cada particula pueden salir 2 nuevas periodicas mas la posicion del contador.
    KerPeriodicMakeList <<<sgrid,SPHBSIZE,smem>>> (n,pini,nmax,Double3(mapposmin),Double3(mapposmax),Double3(perinc),posxy,posz,code,listp);
    cudaMemcpy(&count,listp+nmax,sizeof(unsigned),cudaMemcpyDeviceToHost);
    //-Reorders list if it is valid and stable has been activated.
    //-Reordena lista si es valida y stable esta activado.
    if(stable && count && count<=nmax){
      thrust::device_ptr<unsigned> dev_list(listp);
      thrust::sort(dev_list,dev_list+count);
    }
  }
  return(count);
}

//------------------------------------------------------------------------------
/// Doubles the position of the indicated particle using a displacement.
/// Duplicate particles are considered valid and are always within
/// the domain.
/// This kernel applies to single-GPU and multi-GPU because the calculations are made
/// from domposmin.
/// It controls the cell coordinates not exceed the maximum.
///
/// Duplica la posicion de la particula indicada aplicandole un desplazamiento.
/// Las particulas duplicadas se considera que siempre son validas y estan dentro
/// del dominio.
/// Este kernel vale para single-gpu y multi-gpu porque los calculos se hacen 
/// a partir de domposmin.
/// Se controla que las coordendas de celda no sobrepasen el maximo.
//------------------------------------------------------------------------------
__device__ void KerPeriodicDuplicatePos(unsigned pnew,unsigned pcopy
  ,bool inverse,double dx,double dy,double dz,uint3 cellmax
  ,double2* posxy,double* posz,unsigned* dcell)
{
  //-Obtains position of the particle to be duplicated.
  //-Obtiene pos de particula a duplicar.
  double2 rxy=posxy[pcopy];
  double rz=posz[pcopy];
  //-Applies displacement.
  rxy.x+=(inverse? -dx: dx);
  rxy.y+=(inverse? -dy: dy);
  rz+=(inverse? -dz: dz);
  //-Computes cell coordinates within the domain.
  //-Calcula coordendas de celda dentro de dominio.
  unsigned cx=unsigned((rxy.x-CTE.domposminx)/CTE.scell);
  unsigned cy=unsigned((rxy.y-CTE.domposminy)/CTE.scell);
  unsigned cz=unsigned((rz-CTE.domposminz)/CTE.scell);
  //-Adjust cell coordinates if they exceed the maximum.
  //-Ajusta las coordendas de celda si sobrepasan el maximo.
  cx=(cx<=cellmax.x? cx: cellmax.x);
  cy=(cy<=cellmax.y? cy: cellmax.y);
  cz=(cz<=cellmax.z? cz: cellmax.z);
  //-Stores position and cell of the new particles.
  //-Graba posicion y celda de nuevas particulas.
  posxy[pnew]=rxy;
  posz[pnew]=rz;
  dcell[pnew]=DCEL_Cell(CTE.cellcode,cx,cy,cz);
}

//------------------------------------------------------------------------------
/// Creates periodic particles from a list of particles to duplicate.
/// It is assumed that all particles are valid.
/// This kernel applies to single-GPU and multi-GPU because it uses domposmin.
///
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
/// Se presupone que todas las particulas son validas.
/// Este kernel vale para single-gpu y multi-gpu porque usa domposmin. 
//------------------------------------------------------------------------------
__global__ void KerPeriodicDuplicateVerlet(unsigned n,unsigned pini,uint3 cellmax
  ,double3 perinc,const unsigned* listp,unsigned* idp,typecode* code,unsigned* dcell
  ,double2* posxy,double* posz,float4* velrho,tsymatrix3f* spstau,float4* velrhom1)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned pnew=p+pini;
    const unsigned rp=listp[p];
    const unsigned pcopy=(rp&0x7FFFFFFF);
    //-Adjusts cell position of the new particles.
    //-Ajusta posicion y celda de nueva particula.
    KerPeriodicDuplicatePos(pnew,pcopy,(rp>=0x80000000)
      ,perinc.x,perinc.y,perinc.z,cellmax,posxy,posz,dcell);
    //-Copies the remaining data.
    //-Copia el resto de datos.
    idp     [pnew]=idp[pcopy];
    code    [pnew]=CODE_SetPeriodic(code[pcopy]);
    velrho  [pnew]=velrho[pcopy];
    velrhom1[pnew]=velrhom1[pcopy];
    if(spstau)spstau[pnew]=spstau[pcopy];
  }
}

//==============================================================================
/// Creates periodic particles from a list of particles to duplicate.
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
//==============================================================================
void PeriodicDuplicateVerlet(unsigned n,unsigned pini,tuint3 domcells
  ,tdouble3 perinc,const unsigned* listp,unsigned* idp,typecode* code
  ,unsigned* dcell,double2* posxy,double* posz,float4* velrho
  ,tsymatrix3f* spstau,float4* velrhom1)
{
  if(n){
    uint3 cellmax=make_uint3(domcells.x-1,domcells.y-1,domcells.z-1);
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerPeriodicDuplicateVerlet <<<sgrid,SPHBSIZE>>> (n,pini,cellmax,Double3(perinc)
      ,listp,idp,code,dcell,posxy,posz,velrho,spstau,velrhom1);
  }
}

//------------------------------------------------------------------------------
/// Creates periodic particles from a list of particles to duplicate.
/// It is assumed that all particles are valid.
/// This kernel applies to single-GPU and multi-GPU because it uses domposmin.
///
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
/// Se presupone que todas las particulas son validas.
/// Este kernel vale para single-gpu y multi-gpu porque usa domposmin. 
//------------------------------------------------------------------------------
template<bool varspre> __global__ void KerPeriodicDuplicateSymplectic(unsigned n
  ,unsigned pini,uint3 cellmax,double3 perinc,const unsigned* listp,unsigned* idp
  ,typecode* code,unsigned* dcell,double2* posxy,double* posz,float4* velrho
  ,tsymatrix3f* spstau,double2* posxypre,double* poszpre,float4* velrhopre)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned pnew=p+pini;
    const unsigned rp=listp[p];
    const unsigned pcopy=(rp&0x7FFFFFFF);
    //-Adjusts cell position of the new particles.
    //-Ajusta posicion y celda de nueva particula.
    KerPeriodicDuplicatePos(pnew,pcopy,(rp>=0x80000000),perinc.x,perinc.y,perinc.z,cellmax,posxy,posz,dcell);
    //-Copies the remaining data.
    //-Copia el resto de datos.
    idp   [pnew]=idp[pcopy];
    code  [pnew]=CODE_SetPeriodic(code[pcopy]);
    velrho[pnew]=velrho[pcopy];
    if(varspre){
      posxypre [pnew]=posxypre[pcopy];
      poszpre  [pnew]=poszpre[pcopy];
      velrhopre[pnew]=velrhopre[pcopy];
    }
    if(spstau)spstau[pnew]=spstau[pcopy];
  }
}

//==============================================================================
/// Creates periodic particles from a list of particles to duplicate.
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
//==============================================================================
void PeriodicDuplicateSymplectic(unsigned n,unsigned pini
  ,tuint3 domcells,tdouble3 perinc,const unsigned* listp,unsigned* idp
  ,typecode* code,unsigned* dcell,double2* posxy,double* posz,float4* velrho
  ,tsymatrix3f* spstau,double2* posxypre,double* poszpre,float4* velrhopre)
{
  if(n){
    uint3 cellmax=make_uint3(domcells.x-1,domcells.y-1,domcells.z-1);
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    if(posxypre!=NULL)KerPeriodicDuplicateSymplectic<true>  <<<sgrid,SPHBSIZE>>> 
      (n,pini,cellmax,Double3(perinc),listp,idp,code,dcell,posxy,posz,velrho,spstau
        ,posxypre,poszpre,velrhopre);
    else              KerPeriodicDuplicateSymplectic<false> <<<sgrid,SPHBSIZE>>> 
      (n,pini,cellmax,Double3(perinc),listp,idp,code,dcell,posxy,posz,velrho,spstau
        ,posxypre,poszpre,velrhopre);
  }
}

//<vs_divclean_ini>
//------------------------------------------------------------------------------
/// Creates periodic particles from a list of particles to duplicate.
/// It is assumed that all particles are valid.
/// This kernel applies to single-GPU and multi-GPU because it uses domposmin.
///
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
/// Se presupone que todas las particulas son validas.
/// Este kernel vale para single-gpu y multi-gpu porque usa domposmin. 
//------------------------------------------------------------------------------
__global__ void KerPeriodicDuplicatePsiClean(unsigned n,unsigned pini
  ,const unsigned* listp,float* psiclean,float* psicleanpre)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned pnew=p+pini;
    const unsigned rp=listp[p];
    const unsigned pcopy=(rp&0x7FFFFFFF);
    psiclean[pnew]=psiclean[pcopy];
    if(psicleanpre)psicleanpre[pnew]=psicleanpre[pcopy];
  }
}

//==============================================================================
/// Creates periodic particles from a list of particles to duplicate.
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
//==============================================================================
void PeriodicDuplicatePsiClean(unsigned n,unsigned pini,const unsigned* listp
  ,float* psiclean,float* psicleanpre)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerPeriodicDuplicatePsiClean <<<sgrid,SPHBSIZE>>> (n,pini,listp
      ,psiclean,psicleanpre);
  }
}
//<vs_divclean_end>

//------------------------------------------------------------------------------
/// Creates periodic particles from a list of particles to duplicate.
/// It is assumed that all particles are valid.
/// This kernel applies to single-GPU and multi-GPU because it uses domposmin.
///
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
/// Se presupone que todas las particulas son validas.
/// Este kernel vale para single-gpu y multi-gpu porque usa domposmin. 
//------------------------------------------------------------------------------
__global__ void KerPeriodicDuplicateNormals(unsigned n,unsigned pini
  ,const unsigned* listp,float3* normals,float3* motionvel,float3* motionace)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned pnew=p+pini;
    const unsigned rp=listp[p];
    const unsigned pcopy=(rp&0x7FFFFFFF);
    normals[pnew]=normals[pcopy];
    if(motionvel)motionvel[pnew]=motionvel[pcopy]; //<vs_m2dbc>
    if(motionace)motionace[pnew]=motionace[pcopy]; //<vs_m2dbc>
  }
}

//==============================================================================
/// Creates periodic particles from a list of particles to duplicate.
/// Crea particulas periodicas a partir de una lista con las particulas a duplicar.
//==============================================================================
void PeriodicDuplicateNormals(unsigned n,unsigned pini,const unsigned* listp
  ,float3* normals,float3* motionvel,float3* motionace)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerPeriodicDuplicateNormals <<<sgrid,SPHBSIZE>>> (n,pini,listp,normals
      ,motionvel,motionace);
  }
}

//------------------------------------------------------------------------------
/// Saves particle index to access to the parent of periodic particles.
//------------------------------------------------------------------------------
__global__ void KerPeriodicSaveParent(unsigned n,unsigned pini
  ,const unsigned* listp,unsigned* periidx)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned pnew=p+pini;
    const unsigned rp=listp[p];
    const unsigned pcopy=(rp&0x7FFFFFFF);
    periidx[pnew]=pcopy;
  }
}
//==============================================================================
/// Saves particle index to access to the parent of periodic particles.
//==============================================================================
void PeriodicSaveParent(unsigned n,unsigned pini,const unsigned* listp
  ,unsigned* periidx)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerPeriodicSaveParent <<<sgrid,SPHBSIZE>>> (n,pini,listp,periidx);
  }
}


//##############################################################################
//# Kernels for Damping.
//##############################################################################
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
//------------------------------------------------------------------------------
/// Checks position is inside box limits.
/// Comprueba si la posicion esta dentro de los limites.
//------------------------------------------------------------------------------
__device__ bool KerPointInBox(double px,double py,double pz,const double3& p1
  ,const double3& p2)
{
  return(p1.x<=px && p1.y<=py && p1.z<=pz && px<=p2.x && py<=p2.y && pz<=p2.z);
}
//------------------------------------------------------------------------------
/// Solves point on the plane.
/// Resuelve punto en el plano.
//------------------------------------------------------------------------------
__device__ double KerPointPlane(const double4& pla,double px,double py,double pz)
{
  return(pla.x*px+pla.y*py+pla.z*pz+pla.w);
}
//------------------------------------------------------------------------------
/// Solves point on the plane.
/// Resuelve punto en el plano.
//------------------------------------------------------------------------------
__device__ double KerPointPlane(const double4& pla,const double3& pt)
{
  return(pla.x*pt.x+pla.y*pt.y+pla.z*pt.z+pla.w);
}

//------------------------------------------------------------------------------
/// Applies Damping plane.
/// Aplica Damping plane.
//------------------------------------------------------------------------------
__global__ void KerComputeDampingPlane(unsigned n,unsigned pini
  ,double dt,double4 plane,float dist,float over,float3 factorxyz,float redumax
  ,const double2* posxy,const double* posz,const typecode* code
  ,float4* velrho)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned p1=p+pini;
    const bool ok=KerIsNormalFluid(code,p1);//-Ignore floating and periodic particles. | Descarta particulas floating o periodicas.
    if(ok){
      const double2 rposxy=posxy[p1];
      const double rposz=posz[p1];
      double vdis=KerPointPlane(plane,rposxy.x,rposxy.y,rposz);  //fgeo::PlanePoint(plane,ps);
      if(0<vdis && vdis<=dist+over){
        const double fdis=(vdis>=dist? 1.: vdis/dist);
        const double redudt=dt*(fdis*fdis)*redumax;
        double redudtx=(1.-redudt*factorxyz.x);
        double redudty=(1.-redudt*factorxyz.y);
        double redudtz=(1.-redudt*factorxyz.z);
        redudtx=(redudtx<0? 0.: redudtx);
        redudty=(redudty<0? 0.: redudty);
        redudtz=(redudtz<0? 0.: redudtz);
        float4 rvel=velrho[p1];
        rvel.x=float(redudtx*rvel.x); 
        rvel.y=float(redudty*rvel.y); 
        rvel.z=float(redudtz*rvel.z);
        velrho[p1]=rvel;
      }
    }
  }
}
//==============================================================================
/// Applies Damping plane.
/// Aplica Damping plane.
//==============================================================================
void ComputeDampingPlane(double dt,double4 plane,float dist,float over
  ,float3 factorxyz,float redumax,unsigned n,unsigned pini
  ,const double2* posxy,const double* posz,const typecode* code,float4* velrho
  ,cudaStream_t stm)
{
  if(n){
    dim3 sgridf=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeDampingPlane <<<sgridf,SPHBSIZE,0,stm>>> (n,pini,dt,plane,dist,over
      ,factorxyz,redumax,posxy,posz,code,velrho);
  }
}

//------------------------------------------------------------------------------
/// Applies Damping to limited domain.
/// Aplica Damping limitado a un dominio.
//------------------------------------------------------------------------------
__global__ void KerComputeDampingPlaneDom(unsigned n,unsigned pini
  ,double dt,double4 plane,float dist,float over,float3 factorxyz,float redumax
  ,double zmin,double zmax,double4 pla0,double4 pla1,double4 pla2,double4 pla3
  ,const double2* posxy,const double* posz,const typecode* code
  ,float4* velrho)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned p1=p+pini;
    const bool ok=KerIsNormalFluid(code,p1);//-Ignore floating and periodic particles. | Descarta particulas floating o periodicas.
    if(ok){
      const double2 rposxy=posxy[p1];
      const double rposz=posz[p1];
      const double3 ps=make_double3(rposxy.x,rposxy.y,rposz);
      double vdis=KerPointPlane(plane,ps);  //fgeo::PlanePoint(plane,ps);
      if(0<vdis && vdis<=dist+over){
        if(ps.z>=zmin && ps.z<=zmax && KerPointPlane(pla0,ps)<=0 && KerPointPlane(pla1,ps)<=0 && KerPointPlane(pla2,ps)<=0 && KerPointPlane(pla3,ps)<=0){
          const double fdis=(vdis>=dist? 1.: vdis/dist);
          const double redudt=dt*(fdis*fdis)*redumax;
          double redudtx=(1.-redudt*factorxyz.x);
          double redudty=(1.-redudt*factorxyz.y);
          double redudtz=(1.-redudt*factorxyz.z);
          redudtx=(redudtx<0? 0.: redudtx);
          redudty=(redudty<0? 0.: redudty);
          redudtz=(redudtz<0? 0.: redudtz);
          float4 rvel=velrho[p1];
          rvel.x=float(redudtx*rvel.x); 
          rvel.y=float(redudty*rvel.y); 
          rvel.z=float(redudtz*rvel.z); 
          velrho[p1]=rvel;
        }
      }
    }
  }
}
//==============================================================================
/// Applies Damping to limited domain.
/// Aplica Damping limitado a un dominio.
//==============================================================================
void ComputeDampingPlaneDom(double dt,double4 plane,float dist,float over
  ,float3 factorxyz,float redumax
  ,double zmin,double zmax,double4 pla0,double4 pla1,double4 pla2,double4 pla3
  ,unsigned n,unsigned pini,const double2* posxy,const double* posz
  ,const typecode* code,float4* velrho,cudaStream_t stm)
{
  if(n){
    dim3 sgridf=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeDampingPlaneDom <<<sgridf,SPHBSIZE,0,stm>>> (n,pini,dt,plane,dist,over,factorxyz
      ,redumax,zmin,zmax,pla0,pla1,pla2,pla3,posxy,posz,code,velrho);
  }
}


//------------------------------------------------------------------------------
/// Applies Damping according box configuration.
/// Aplica Damping segun cofiguracion de caja.
//------------------------------------------------------------------------------
__global__ void KerComputeDampingBox(unsigned n,unsigned pini
  ,double dt,float3 factorxyz,float redumax
  ,double3 limitmin1,double3 limitmin2,double3 limitmax1,double3 limitmax2
  ,double3 limitover1,double3 limitover2,double3 boxsize1,double3 boxsize2
  ,const double2* posxy,const double* posz,const typecode* code
  ,float4* velrho)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned p1=p+pini;
    const bool ok=KerIsNormalFluid(code,p1);//-Ignore floating and periodic particles. | Descarta particulas floating o periodicas.
    if(ok){
      const double2 rposxy=posxy[p1];
      const double rposz=posz[p1];
      //-Check if it is within the domain. | Comprueba si esta dentro del dominio.
      if(KerPointInBox(rposxy.x,rposxy.y,rposz,limitover1,limitover2)){//-Inside overlimit domain.
        if(!KerPointInBox(rposxy.x,rposxy.y,rposz,limitmin1,limitmin2)){//-Outside free domain.
          double fdis=1.;
          if(KerPointInBox(rposxy.x,rposxy.y,rposz,limitmax1,limitmax2)){//-Compute damping coefficient.
            fdis=0;
            if(boxsize2.z){ const double fdiss=(rposz   -limitmin2.z)/boxsize2.z; fdis=(fdis>=fdiss? fdis: fdiss); }
            if(boxsize2.y){ const double fdiss=(rposxy.y-limitmin2.y)/boxsize2.y; fdis=(fdis>=fdiss? fdis: fdiss); }
            if(boxsize2.x){ const double fdiss=(rposxy.x-limitmin2.x)/boxsize2.x; fdis=(fdis>=fdiss? fdis: fdiss); }
            if(boxsize1.z){ const double fdiss=(limitmin1.z-rposz   )/boxsize1.z; fdis=(fdis>=fdiss? fdis: fdiss); }
            if(boxsize1.y){ const double fdiss=(limitmin1.y-rposxy.y)/boxsize1.y; fdis=(fdis>=fdiss? fdis: fdiss); }
            if(boxsize1.x){ const double fdiss=(limitmin1.x-rposxy.x)/boxsize1.x; fdis=(fdis>=fdiss? fdis: fdiss); }
          }
          const double redudt=dt*(fdis*fdis)*redumax;
          double redudtx=(1.-redudt*factorxyz.x);
          double redudty=(1.-redudt*factorxyz.y);
          double redudtz=(1.-redudt*factorxyz.z);
          redudtx=(redudtx<0? 0.: redudtx);
          redudty=(redudty<0? 0.: redudty);
          redudtz=(redudtz<0? 0.: redudtz);
          float4 rvel=velrho[p1];
          rvel.x=float(redudtx*rvel.x); 
          rvel.y=float(redudty*rvel.y); 
          rvel.z=float(redudtz*rvel.z);
          //rvel.x=rvel.y=rvel.z=0;
          velrho[p1]=rvel;
        }
      }
    }
  }
}
//==============================================================================
/// Applies Damping according box configuration.
/// Aplica Damping segun cofiguracion de caja.
//==============================================================================
void ComputeDampingBox(unsigned n,unsigned pini,double dt,float3 factorxyz,float redumax
  ,double3 limitmin1,double3 limitmin2,double3 limitmax1,double3 limitmax2
  ,double3 limitover1,double3 limitover2,double3 boxsize1,double3 boxsize2
  ,const double2* posxy,const double* posz,const typecode* code,float4* velrho
  ,cudaStream_t stm)
{
  if(n){
    dim3 sgridf=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeDampingBox <<<sgridf,SPHBSIZE,0,stm>>> (n,pini,dt,factorxyz,redumax
      ,limitmin1,limitmin2,limitmax1,limitmax2,limitover1,limitover2,boxsize1,boxsize2
      ,posxy,posz,code,velrho);
  }
}


//------------------------------------------------------------------------------
/// Applies Damping to limited cylinder domain.
/// Aplica Damping limitado a un dominio de cilindro.
//------------------------------------------------------------------------------
__global__ void KerComputeDampingCylinder(unsigned n,unsigned pini
  ,double dt,bool isvertical,double3 point1,double3 point2,double limitmin
  ,float dist,float over,float3 factorxyz,float redumax
  ,const double2* posxy,const double* posz,const typecode* code
  ,float4* velrho)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(p<n){
    const unsigned p1=p+pini;
    const bool ok=KerIsNormalFluid(code,p1);//-Ignore floating and periodic particles. | Descarta particulas floating o periodicas.
    if(ok){
      //-Check if it is within the domain. | Comprueba si esta dentro del dominio.
      const double2 rposxy=posxy[p1];
      const double rposz=posz[p1];
      const double3 ps=make_double3(rposxy.x,rposxy.y,rposz);
      const double vdis=(isvertical? 
        sqrt((ps.x-point1.x)*(ps.x-point1.x)+(ps.y-point1.y)*(ps.y-point1.y)): 
        cugeo::LinePointDist(ps,point1,point2)
        ) - limitmin;
      if(0<vdis && vdis<=dist+over){
        const double fdis=(vdis>=dist? 1.: vdis/dist);
        const double redudt=dt*(fdis*fdis)*redumax;
        double redudtx=(1.-redudt*factorxyz.x);
        double redudty=(1.-redudt*factorxyz.y);
        double redudtz=(1.-redudt*factorxyz.z);
        redudtx=(redudtx<0? 0.: redudtx);
        redudty=(redudty<0? 0.: redudty);
        redudtz=(redudtz<0? 0.: redudtz);
        float4 rvel=velrho[p1];
        rvel.x=float(redudtx*rvel.x); 
        rvel.y=float(redudty*rvel.y); 
        rvel.z=float(redudtz*rvel.z); 
        velrho[p1]=rvel;
      }
    }
  }
}
//==============================================================================
/// Applies Damping to limited cylinder domain.
/// Aplica Damping limitado a un dominio de cilindro.
//==============================================================================
void ComputeDampingCylinder(unsigned n,unsigned pini
  ,double dt,double3 point1,double3 point2,double limitmin
  ,float dist,float over,float3 factorxyz,float redumax
  ,const double2* posxy,const double* posz,const typecode* code
  ,float4* velrho,cudaStream_t stm)
{
  if(n){
    const bool isvertical=(point1.x==point2.x && point1.y==point2.y);
    dim3 sgridf=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeDampingCylinder <<<sgridf,SPHBSIZE,0,stm>>> (n,pini,dt
      ,isvertical,point1,point2,limitmin,dist,over,factorxyz,redumax
      ,posxy,posz,code,velrho);
  }
}

 //<vs_outpaarts_ini>
//##############################################################################
//# Kernels for OutputParts.
//##############################################################################
//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
__global__ void KerComputeOutputPartsInit(unsigned n,unsigned pini
  ,byte resmask,bool selall,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    sel[p]=(selall? psel|resmask: psel&(~resmask));
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsInit(byte resmask,bool selall,unsigned n,unsigned pini
  ,byte* sel)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeOutputPartsInit <<<sgrid,SPHBSIZE>>> (n,pini,resmask,selall,sel);
  }
}

//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
__global__ void KerComputeOutputPartsGroup(unsigned n,unsigned pini
  ,byte resmask,byte resprev,bool cmband,bool inverse,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    bool r=((psel&resprev)!=0);  //-lv=0
    bool ok=((psel&resmask)!=0); //-lv+1
    if(inverse)ok=!ok;
    r=(cmband? r&&ok: r||ok);
    psel=psel&(~resprev);
    if(r)psel=psel|resprev;
    sel[p]=psel;
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsGroup(byte resmask,byte resprev,bool cmband,bool inverse
  ,unsigned n,unsigned pini,byte* sel)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeOutputPartsGroup <<<sgrid,SPHBSIZE>>> (n,pini,resmask,resprev,cmband,inverse,sel);
  }
}

//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
__global__ void KerComputeOutputPartsPos(unsigned n,unsigned pini
  ,byte resmask,bool cmband,bool inverse,double3 pmin,double3 pmax
  ,const double2* posxy,const double* posz,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    bool r=((psel&resmask)!=0);
    if(r==cmband){ //if((r && cmband) || (!r && !cmband)){
      const double2 rposxy=posxy[p];
      const double rposz=posz[p];
      bool ok=(pmin.x<=rposxy.x && rposxy.x <=pmax.x &&
               pmin.z<=rposz    && rposz    <=pmax.z &&
               pmin.y<=rposxy.y && rposxy.y <=pmax.y);
      if(inverse)ok=!ok;
      r=(cmband? r&&ok: r||ok);
      psel=psel&(~resmask);
      if(r)psel=psel|resmask;
      sel[p]=psel;
    }
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsPos(byte resmask,bool cmband,bool inverse
  ,double3 pmin,double3 pmax,unsigned n,unsigned pini
  ,const double2* posxy,const double* posz,byte* sel)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeOutputPartsPos <<<sgrid,SPHBSIZE>>> (n,pini,resmask,cmband,inverse
      ,pmin,pmax,posxy,posz,sel);
  }
}

//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
__global__ void KerComputeOutputPartsPlane(unsigned n,unsigned pini
  ,byte resmask,bool cmband,bool inverse,double4 plane,float maxdist
  ,const double2* posxy,const double* posz,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    bool r=((psel&resmask)!=0);
    if(r==cmband){ //if((r && cmband) || (!r && !cmband)){
      const double2 rposxy=posxy[p];
      const double rposz=posz[p];
      const double dist=KerPointPlane(plane,rposxy.x,rposxy.y,rposz);  //fgeo::PlanePoint(plane,ps);
      bool ok=(dist>=0 && dist<=maxdist);
      if(inverse)ok=!ok;
      r=(cmband? r&&ok: r||ok);
      psel=psel&(~resmask);
      if(r)psel=psel|resmask;
      sel[p]=psel;
    }
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsPlane(byte resmask,bool cmband,bool inverse
  ,double4 plane,float maxdist,unsigned n,unsigned pini
  ,const double2* posxy,const double* posz,byte* sel)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeOutputPartsPlane <<<sgrid,SPHBSIZE>>> (n,pini,resmask,cmband,inverse
      ,plane,maxdist,posxy,posz,sel);
  }
}

//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
__global__ void KerComputeOutputPartsSphere(unsigned n,unsigned pini
  ,byte resmask,bool cmband,bool inverse,double3 pcen,float radius2
  ,const double2* posxy,const double* posz,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    bool r=((psel&resmask)!=0);
    if(r==cmband){ //if((r && cmband) || (!r && !cmband)){
      const double2 rposxy=posxy[p];
      const double rposz=posz[p];
      const float dx=float(pcen.x-rposxy.x);
      const float dy=float(pcen.y-rposxy.y);
      const float dz=float(pcen.z-rposz);
      bool ok=(dx*dx+dy*dy+dz*dz <= radius2);
      if(inverse)ok=!ok;
      r=(cmband? r&&ok: r||ok);
      psel=psel&(~resmask);
      if(r)psel=psel|resmask;
      sel[p]=psel;
    }
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsSphere(byte resmask,bool cmband,bool inverse
  ,double3 pcen,float radius2,unsigned n,unsigned pini
  ,const double2* posxy,const double* posz,byte* sel)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeOutputPartsSphere <<<sgrid,SPHBSIZE>>> (n,pini,resmask,cmband,inverse
      ,pcen,radius2,posxy,posz,sel);
  }
}


//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
template<bool isvertical> __global__ void KerComputeOutputPartsCylinder(unsigned n
  ,unsigned pini,byte resmask,bool cmband,bool inverse
  ,double4 plane,float maxdist,double3 pcen1,double3 pcen2,float radius
  ,const double2* posxy,const double* posz,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    bool r=((psel&resmask)!=0);
    if(r==cmband){ //if((r && cmband) || (!r && !cmband)){
      const double2 rposxy=posxy[p];
      const double rposz=posz[p];
      const double dist=KerPointPlane(plane,rposxy.x,rposxy.y,rposz);  //fgeo::PlanePoint(plane,ps);
      bool ok=(dist>=0 && dist<=maxdist);
      if(ok && isvertical){
        const float dx=float(rposxy.x-pcen1.x);
        const float dy=float(rposxy.y-pcen1.y);
        ok=(dx*dx+dy*dy <= radius*radius);
      }
      if(ok && !isvertical){
        //cugeo::LinePointDist(ps,Point1,Point2)
        const double ar=cugeo::TriangleArea(make_double3(rposxy.x,rposxy.y,rposz),pcen1,pcen2);
        const double dis=(ar*2)/maxdist;
        ok=(dis<=radius);
      }
      if(inverse)ok=!ok;
      r=(cmband? r&&ok: r||ok);
      psel=psel&(~resmask);
      if(r)psel=psel|resmask;
      sel[p]=psel;
    }
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsCylinder(byte resmask,bool cmband,bool inverse
  ,double4 plane,float maxdist,double3 pcen1,double3 pcen2,float radius
  ,unsigned n,unsigned pini,const double2* posxy,const double* posz,byte* sel)
{
  if(n){
    const bool isvertical=(pcen1.x==pcen2.x && pcen1.y==pcen2.y);
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    if(isvertical) KerComputeOutputPartsCylinder<true > <<<sgrid,SPHBSIZE>>> (n,pini
      ,resmask,cmband,inverse,plane,maxdist,pcen1,pcen2,radius,posxy,posz,sel);
    if(!isvertical)KerComputeOutputPartsCylinder<false> <<<sgrid,SPHBSIZE>>> (n,pini
      ,resmask,cmband,inverse,plane,maxdist,pcen1,pcen2,radius,posxy,posz,sel);
  }
}

//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
__global__ void KerComputeOutputPartsType(unsigned n,unsigned pini
  ,byte resmask,bool cmband,bool inverse,byte types
  ,const typecode* code,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    bool r=((psel&resmask)!=0);
    if(r==cmband){ //if((r && cmband) || (!r && !cmband)){
      const typecode codetp=CODE_GetType(code[p]);
      bool ok=((types&1 && codetp==CODE_TYPE_FIXED) ||
               (types&2 && codetp==CODE_TYPE_MOVING) ||
               (types&4 && codetp==CODE_TYPE_FLOATING) ||
               (types&8 && codetp==CODE_TYPE_FLUID) );
      if(inverse)ok=!ok;
      r=(cmband? r&&ok: r||ok);
      psel=psel&(~resmask);
      if(r)psel=psel|resmask;
      sel[p]=psel;
    }
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsType(byte resmask,bool cmband,bool inverse
  ,byte types,unsigned n,unsigned pini,const typecode* code,byte* sel)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeOutputPartsType <<<sgrid,SPHBSIZE>>> (n,pini,resmask,cmband,inverse
      ,types,code,sel);
  }
}

//------------------------------------------------------------------------------
/// Compute filter for particles.
//------------------------------------------------------------------------------
__global__ void KerComputeOutputPartsMk(unsigned n,unsigned pini
  ,byte resmask,bool cmband,bool inverse,typecode mkcode1,typecode mkcode2
  ,const typecode* code,byte* sel)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    byte psel=sel[p];
    bool r=((psel&resmask)!=0);
    if(r==cmband){ //if((r && cmband) || (!r && !cmband)){
      const typecode codetp=CODE_GetTypeAndValue(code[p]);
      bool ok=(mkcode1<=codetp && codetp<=mkcode2);
      if(inverse)ok=!ok;
      r=(cmband? r&&ok: r||ok);
      psel=psel&(~resmask);
      if(r)psel=psel|resmask;
      sel[p]=psel;
    }
  }
}
//==============================================================================
/// Compute filter for particles.
//==============================================================================
void ComputeOutputPartsMk(byte resmask,bool cmband,bool inverse
  ,typecode mkcode1,typecode mkcode2,unsigned n,unsigned pini
  ,const typecode* code,byte* sel)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    KerComputeOutputPartsMk <<<sgrid,SPHBSIZE>>> (n,pini,resmask,cmband,inverse
      ,mkcode1,mkcode2,code,sel);
  }
}

//<vs_outpaarts_end>


//##############################################################################
//# Kernels for gauge interaction.
//##############################################################################
//------------------------------------------------------------------------------
//------------------------------------------------------------------------------
template<TpKernel tker> __global__ void KerInteractionPointVel(float aker
  ,int scelldiv,int4 nc,int3 cellzero,const int2* beginendcellfluid,unsigned axis
  ,unsigned cellcode,double3 domposmin,double3 domposmax,float scell,float poscellsize
  ,float kernelsize2,float kernelh,float massf,float minkersum,const double2* posxy
  ,const double* posz,const typecode* code,const float4* velrhop,unsigned ncount
  ,const double3* npos,float3* ptvel)
{
  unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of node
  
  if(p<ncount){
    const double3 ptpos=npos[p];
    const double px=ptpos.x;
    const double py=ptpos.y;
    const double pz=ptpos.z;

    const bool ptout=(px!=px || py!=py || pz!=pz || 
                      px<domposmin.x  || py<domposmin.y  || pz<domposmin.z || 
                      px>=domposmax.x || py>=domposmax.y || pz>=domposmax.z);
    
   if(!ptout){
      double sumwab=0;
      double3 sumvel=make_double3(0,0,0);

      //-Obtains neighborhood search limits.
      int ini1,fin1,ini2,fin2,ini3,fin3;
      cunsearch::Initsp(px,py,pz,axis,domposmin,scell,scelldiv,nc,cellzero,ini1,fin1,ini2,fin2,ini3,fin3);

      //-Interaction with fluids.
      for(int c3=ini3;c3<fin3;c3+=nc.w)for(int c2=ini2;c2<fin2;c2+=nc.x){
        unsigned pini,pfin=0;  cunsearch::ParticleRange(c2,c3,ini1,fin1,beginendcellfluid,pini,pfin);
        if(pfin)for(int p2=pini;p2<pfin;p2++){
          const double2 pxyp2=posxy[p2];
          const float drx=float(px-pxyp2.x);
          const float dry=float(py-pxyp2.y);
          const float drz=float(pz-posz[p2]);
          const float rr2=(drx*drx + dry*dry + drz*drz);
          //-Interaction with real neighboring fluid particles.
          if(rr2<=kernelsize2 && rr2>=ALMOSTZERO && CODE_IsFluid(code[p2])){
            float wab=cufsph::GetKernel_Wab<tker>(rr2,kernelh,aker);
            const float4 velrhopp2=velrhop[p2];
            wab*=massf/velrhopp2.w;
            sumwab+=wab;
            sumvel.x+=wab*velrhopp2.x;
            sumvel.y+=wab*velrhopp2.y;
            sumvel.z+=wab*velrhopp2.z;
          }
        }
      }
      //-Applies velocity correction.
      if(sumwab<double(minkersum))sumvel=make_double3(0,0,0);

      //-Stores result. | Guarda resultado.
      ptvel[p]=make_float3(float(sumvel.x),float(sumvel.y),float(sumvel.z));
      //printf("  ***[%d] -> pos:(%g,%g,%g) vel:(%g,%g,%g)\n",p,px,py,pz,sumvel.x,sumvel.y,sumvel.z);
    }
  }
}

//==============================================================================
/// Calculates velocity in indicated point.
//==============================================================================
void Interaction_PointVel(const StCteSph& CSP,const StDivDataGpu& dvd
  ,double3 domposmin,double3 domposmax,float minkersum,const double2* posxy
  ,const double* posz,const typecode* code,const float4* velrhop,unsigned ncount
  ,const double3* npos,float3* nvel)
{
  //-Interaction Fluid-Fluid
  const int2* beginendcellfluid=dvd.beginendcell+dvd.cellfluid;
  const unsigned bsize=32;
  dim3 sgrid=GetSimpleGridSize(ncount,bsize);
  switch(CSP.tkernel){
    case KERNEL_WendlandC6:
    case KERNEL_Wendland:{ const float aker=CSP.kwend.awen;
      KerInteractionPointVel<KERNEL_Wendland> <<<sgrid,bsize>>> (aker
        ,dvd.scelldiv,dvd.nc,dvd.cellzero,beginendcellfluid
        ,dvd.axis,dvd.domcellcode,domposmin,domposmax,dvd.scell,dvd.poscellsize
        ,dvd.kernelsize2,CSP.kernelh,CSP.massfluid,minkersum,posxy,posz,code,velrhop
        ,ncount,npos,nvel);
    }break;
    default: throw "Kernel unknown at Interaction_PointVel().";
  }
}


//<vs_divclean_ini>
//##############################################################################
//# Kernels for divergence cleaning model.
//##############################################################################
//------------------------------------------------------------------------------
/// Update values for divergence cleaning model using Symplectic (predictor & corrector).
/// Actualiza los valores del modelo de limpieza de divergencia usando Symplectic.
//------------------------------------------------------------------------------
template<bool floating> __global__ void KerPsiComputeStepSymplectic(unsigned n
  ,unsigned pini,double dtm,float divcleankp,const typecode* code
  ,const float4* velrho,const float* psicleanpre,const float* psicleanrhs
  ,float* psiclean)
{
  unsigned pp=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pp<n){
    const unsigned p=pp+pini;
    float psiclean_new=0;
    const bool fluid=(!floating || CODE_IsFluid(code[p]));
    if(fluid){
      const float rhop1=velrho[p].w;
      const float pressp1=cufsph::ComputePressCte(rhop1);
      const float cs1=divcleankp*sqrt(fabs(pressp1/rhop1));
      //-Damping term is added only once (in Fluid-Fluid interaction).
      const float psicleanp1=psicleanpre[p];
      const float psidamp=psicleanp1*max(cs1,CTE.cs0)/CTE.kernelh;
      //-Compute final PsiCleanRhs value.
      const float psi_rhs=(CTE.cs0*CTE.cs0*psicleanrhs[p])-psidamp;
      //-Compute new value for PsiClean_c array.
      psiclean_new=float(double(psicleanp1)+double(psi_rhs)*dtm); 
    }
    psiclean[p]=psiclean_new;
  }
}
//==============================================================================
/// Update values for divergence cleaning model using Symplectic (predictor & corrector).
/// Actualiza los valores del modelo de limpieza de divergencia usando Symplectic.
//==============================================================================   
void PsiComputeStepSymplectic(bool floating,unsigned n,unsigned pini,double dtm
  ,float divcleankp,const typecode* code,const float4* velrho
  ,const float* psicleanpre,const float* psicleanrhs,float* psiclean
  ,cudaStream_t stm)
{
  if(n){
    dim3 sgrid=GetSimpleGridSize(n,SPHBSIZE);
    if(floating)KerPsiComputeStepSymplectic<true > <<<sgrid,SPHBSIZE,0,stm>>> (n,pini,dtm,divcleankp,code,velrho,psicleanpre,psicleanrhs,psiclean);
    else        KerPsiComputeStepSymplectic<false> <<<sgrid,SPHBSIZE,0,stm>>> (n,pini,dtm,divcleankp,code,velrho,psicleanpre,psicleanrhs,psiclean);
  }
}
//<vs_divclean_end>


}


//<vs_flexstruc_ini>
//##############################################################################
//# Kernels for FlexStruc.
//# Kernels para FlexStruc.
//##############################################################################
#include "JSphGpu_flexstruc_iker.cu"
//<vs_flexstruc_end>


//##############################################################################
//# Kernels for InOut (JSphInOut).
//# Kernels para InOut (JSphInOut).
//##############################################################################
#include "JSphGpu_InOut_iker.cu"


//##############################################################################
//# Kernels for mDBC and mDBC2.
//# Kernels para mDBC y mDBC2.
//##############################################################################
#include "JSphGpu_mdbc_iker.cu"

//<vs_advshift_ini>
//##############################################################################
//# Kernels for PreLoop and Advanced shifting.
//# Kernels para PreLoop y Advanced shifting.
//##############################################################################
#include "JSphGpu_preloop_iker.cu"
//<vs_advshift_end>

//<vs_vrres_ini>
//##############################################################################
//# Kernels for variable resolution (JSphVRes).
//# Kernels para variable resolution (JSphVRes).
//##############################################################################

#include "JSphGpu_VRes_iker.cu"
//<vs_vrres_end>

