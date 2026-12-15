//HEAD_DSPH
/*
<DUALSPHYSICS> Copyright (c) 2026 by I. Martinez-Estevez et al. (see https://doi.org/10.1016/j.cma.2023.115989). 

EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

This file is part of DualSPHysics. 

DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JChronoObjectsFea_ker.cu \brief Implements functions and CUDA kernels for FEA objects.

//<vs_chronofea_ini>
#include "JChronoObjectsFea_ker.h"
#include "Functions.h"
#include "FunctionsCuda.h"


#if defined(__CUDA_ARCH__) && (__CUDA_ARCH__ < 600)
//------------------------------------------------------------------------------
/// Atomic add for double precision numbers for devices with compute capability < 6.0.
/// Suma atomica para numeros de doble precision en dispositivos con capacidad de 
/// computo < 6.0.
//------------------------------------------------------------------------------
/// \param address  Pointer to the value to which the addition is performed.
/// \param val      Value to add.
/// \return         The old value at the address before the addition.
//------------------------------------------------------------------------------
__device__ double atomicAdd(double* address, double val)
{
  unsigned long long int* address_as_ull =
    reinterpret_cast<unsigned long long int*>(address);

  unsigned long long int old = *address_as_ull;
  unsigned long long int assumed;

  do {
    assumed = old;
    old = atomicCAS(
      address_as_ull,
      assumed,
      __double_as_longlong(val + __longlong_as_double(assumed))
    );
  } while (assumed != old);

  return __longlong_as_double(old);
}
#endif 

namespace cuchfea{
#include "FunctionsBasic_iker.h"

  //------------------------------------------------------------------------------
  /// Adds a double3 value atomically.
  //------------------------------------------------------------------------------
  __device__ void KerAtomicAddDouble3(double3* values,unsigned n,const double3 v){
    atomicAdd(&values[n].x,v.x);
    atomicAdd(&values[n].y,v.y);
    atomicAdd(&values[n].z,v.z);
  }

  //------------------------------------------------------------------------------
  /// Updates the position and velocity of each particle.
  /// Actualiza la posicion y velocidad de cada particula.
  ///------------------------------------------------------------------------------
  /// \param idpg            Array of particle ids.
  /// \param posxyg          Array of particle positions for X and Y axis.
  /// \param poszg           Array of particle positions for Z.
  /// \param velrhog         Array of particle velocities.
  /// \param ptpospg         Array of virtual point positions.
  /// \param movpg           Array of particle movements.
  /// \param idb             Begining id of the FEA particles.
  /// \param simulate2d      Indicates if the simulation is in 2D.
  /// \param pcount          Number of FEA particles.
  /// \param np              Number of particles in the domain.
  /// \param dt              Step time of the simulation [s].
  /// \param timestep        The current time of the simulation [s].
  /// \param scell           Cell size: KernelSize/ScellDiv (KernelSize or KernelSize/2).
  /// \param domcellcode     Key for encoding cell position within the Domain.
  /// \param dcellc          Cells inside DomCells coded with DomCellCode.
  /// \param maprealposminx  Real lower limit of simulation in X (without the periodic condition borders).
  /// \param maprealposminy  Real lower limit of simulation in Y (without the periodic condition borders).
  /// \param maprealposminz  Real lower limit of simulation in Z (without the periodic condition borders).
  //------------------------------------------------------------------------------
  __global__ void KerComputeMotion(const unsigned *idpg,double2 *posxyg,double *poszg
    ,float4 *velrhog,double3 *ptpospg,double3 *movpg,const unsigned idb
    ,bool simulate2d,const unsigned pcount,const unsigned np,const double dt
    ,const double timestep,float scell,unsigned domcellcode,unsigned *dcell
    ,double maprealposminx,double maprealposminy,double maprealposminz
  )
  {
    unsigned p=threadIdx.x+blockDim.x*blockIdx.x; //-Number of particle.

    if(p<np){
      const unsigned idx=idpg[p];
      if(idx>=idb && idx<idb+pcount){
        const double2 posxy =posxyg [p];
        const double  posz  =poszg  [p];
        const double3 ptpos =ptpospg[p];
        const double3 ptmov =movpg  [p];

        //-Calculates the new position.
        //-Calcula la nueva posicion.
        double3 pos=make_double3(posxy.x,posxy.y,posz);
        double3 rpos;
        rpos.x=ptpos.x+ptmov.z;
        rpos.y=0;
        rpos.z=ptpos.z-ptmov.x;

        //-Calculates the displacement and velocity.
        //-Calcula el desplazamiento y velocidad.
        const double3 disp=make_double3(rpos.x-pos.x,rpos.y-pos.y,rpos.z-pos.z);
        const double3 vel =timestep>0?make_double3(disp.x/dt,disp.y/dt,disp.z/dt):make_double3(0,0,0);

        //-Update position. 
        //-Actualiza posicion.
        //posxyg[p].x=rpos.x;       
        //posxyg[p].y=rpos.y;       
        //poszg [p]  =rpos.z;

        //-Update velocity.
        //-Actualiza velocidad.
        velrhog[p].x=(float)vel.x;	
        velrhog[p].y=(float)vel.y; 
        velrhog[p].z=(float)vel.z;

        //-Update cell.
        //-Actualiza celda.
        //double dx=rpos.x-maprealposminx;
        //double dy=rpos.y-maprealposminy;
        //double dz=rpos.z-maprealposminz;

        //const unsigned cx=unsigned(dx/scell);
        //const unsigned cy=unsigned(dy/scell);
        //const unsigned cz=unsigned(dz/scell);
        //dcell[p]=PC__Cell(domcellcode,cx,cy,cz);
    }
  }
}

  //------------------------------------------------------------------------------
  /// Computes nodal forces from SPH accelerations.
  /// Calcula fuerzas nodales a partir de aceleraciones SPH.
  //------------------------------------------------------------------------------
  __global__ void KerComputeForcesSph(unsigned count,unsigned fpini,unsigned np,float massp
    ,bool uselinloads,unsigned nodecount,const unsigned* ridpmotg
    ,const unsigned* partnodnumg,const float3* partnodposg,const float3* aceg
    ,double3* forceg)
  {
    const unsigned cp=threadIdx.x+blockDim.x*blockIdx.x;
    if(cp<count){
      const unsigned p=ridpmotg[fpini+cp];
      if(p!=0xffffffffu && p<np){
        const unsigned cn=partnodnumg[cp];
        if(cn+1>=nodecount)return;
        const float3 lpos=partnodposg[cp];
        //-partnodpos format is geometry/load local data: x/y=section offsets, z=s.
        // Stress uses PartRelPos on CPU with format x=s, y=local y, z=local z.
        const double sz=double(lpos.z);
        const double w1=(sz<0.? 0.: (sz>1.? 1.: sz));
        const double w0=1.-w1;
        const float3 ace=aceg[p];
        const double3 face=make_double3(double(ace.x)*double(massp),double(ace.y)*double(massp),double(ace.z)*double(massp));
        if(uselinloads)KerAtomicAddDouble3(forceg,cn,face);
        else{
          const double3 f0=make_double3(face.x*w0,face.y*w0,face.z*w0);
          const double3 f1=make_double3(face.x*w1,face.y*w1,face.z*w1);
          KerAtomicAddDouble3(forceg,cn,f0);
          KerAtomicAddDouble3(forceg,cn+1,f1);
        }
      }
    }
  }

  //==============================================================================
  /// Updates the position and velocity of each particle.
  /// Actualiza la posicion y velocidad de cada particula.
  ///------------------------------------------------------------------------------
  /// \param idpg            Array of particle ids.
  /// \param posxyg          Array of particle positions for X and Y axis.
  /// \param poszg           Array of particle positions for Z.
  /// \param velangpg        Array of particle angular velocities.
  /// \param ptpospg         Array of virtual point positions.
  /// \param movpg           Array of particle movements.
  /// \param idb             Begining id of the FEA particles.
  /// \param simulate2d      Indicates if the simulation is in 2D.
  /// \param pcount          Number of FEA particles.
  /// \param np              Number of particles in the domain.
  /// \param dt              Step time of the simulation [s].
  /// \param timestep        The current time of the simulation [s].
  /// \param scell           Cell size: KernelSize/ScellDiv (KernelSize or KernelSize/2).
  /// \param domcellcode     Key for encoding cell position within the Domain.
  /// \param dcellc          Cells inside DomCells coded with DomCellCode.
  /// \param maprealposminx  Real lower limit of simulation in X (without the periodic condition borders).
  /// \param maprealposminy  Real lower limit of simulation in Y (without the periodic condition borders).
  /// \param maprealposminz  Real lower limit of simulation in Z (without the periodic condition borders).
  //==============================================================================
  void ComputeMotion(const unsigned *idpg,double2 *posxyg,double *poszg
    ,float4 *velrhog,double3 *ptpospg,double3 *movpg,const unsigned idb
    ,bool simulate2d,const unsigned pcount,const unsigned np,const double dt
    ,const double timestep,float scell,unsigned domcellcode,unsigned *dcellc
    ,double maprealposminx,double maprealposminy,double maprealposminz
   )
  {
    if(np){
      dim3 sgrid=GetSimpleGridSize(np,SPHBSIZE);
      KerComputeMotion<<<sgrid,SPHBSIZE>>>(idpg,posxyg,poszg,velrhog,ptpospg,movpg,idb
        ,simulate2d,pcount,np,dt,timestep,scell,domcellcode
        ,dcellc,maprealposminx,maprealposminy,maprealposminz);
    }
  }

  //==============================================================================
  /// Computes nodal forces from SPH accelerations.
  /// Calcula fuerzas nodales a partir de aceleraciones SPH.
  //==============================================================================
  void ComputeForcesSph(unsigned count,unsigned fpini,unsigned np,float massp,bool uselinloads
    ,unsigned nodecount,const unsigned* ridpmotg,const unsigned* partnodnumg
    ,const float3* partnodposg,const float3* aceg,double3* forceg)
  {
    if(count){
      dim3 sgrid=GetSimpleGridSize(count,SPHBSIZE);
      KerComputeForcesSph<<<sgrid,SPHBSIZE>>>(count,fpini,np,massp,uselinloads,nodecount
        ,ridpmotg,partnodnumg,partnodposg,aceg,forceg);
    }
  }
}//namespace cuchfear
//<vs_chronofea_dev>
