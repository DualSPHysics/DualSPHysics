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

/// \file JSphGpu_flexstruc_iker.cu \brief Implements functions and CUDA kernels for FlexStruc.

#include "JSphGpu_flexstruc_iker.h"

namespace cusph{

//##############################################################################
//# Kernels for FlexStruc.
//# Kernels para FlexStruc.
//##############################################################################
//==============================================================================
/// Functor for checking if particle is a flexible structure particle.
/// Funtor para verificar si la particula es una particula de estructura flexible.
//==============================================================================
struct IsFlexStrucAny{ __host__ __device__ bool operator()(const typecode& code) { return CODE_IsFlexStrucAny(code); } };

//==============================================================================
/// Functor for checking if a flexible structure is out.
/// Functor para comprobar si una estructura flexible esta fuera.
//==============================================================================
struct FlexStrucAnyIsOut{ __host__ __device__ bool operator()(const typecode& code) { return CODE_IsFlexStrucAny(code) && !CODE_IsNotOut(code); } };

//==============================================================================
/// Finds the clamp particles and updates the code.
/// Encuentra las particulas de abrazadera y actualiza el codigo.
//==============================================================================
__global__ void KerSetFlexStrucClampCodes(unsigned n,const float4* poscell,const StFlexStrucData* flexstrucdata,typecode* code){
  const unsigned p=blockIdx.x*blockDim.x+threadIdx.x; //-Number of thread.
  if(p<n){
    const unsigned p1=p;      //-Number of particle.
    const typecode codep1=code[p1];

    //-If potentially a clamp particle.
    if((CODE_IsFixed(codep1)||CODE_IsMoving(codep1))&&!CODE_IsFlexStrucAny(codep1)){

      //-Loads particle p1 data.
      const float4 pscellp1=poscell[p1];

      //-Loop through other boundary particles.
      for(unsigned p2=0;p2<n;p2++){
        const typecode codep2=code[p2];
        if(CODE_IsFlexStrucFlex(codep2)){
          const unsigned nc=flexstrucdata[CODE_GetIbodyFlexStruc(codep2)].nc;
          const typecode* clampcode=flexstrucdata[CODE_GetIbodyFlexStruc(codep2)].clampcode;
          if(thrust::find(thrust::seq,clampcode,clampcode+nc,codep1)!=clampcode+nc){
            const float4 pscellp2=poscell[p2];
            float drx=pscellp1.x-pscellp2.x+CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
            float dry=pscellp1.y-pscellp2.y+CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
            float drz=pscellp1.z-pscellp2.z+CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
            const float rr2=drx*drx+dry*dry+drz*drz;
            if(rr2<=CTE.kernelsize2&&rr2>=ALMOSTZERO){
              code[p1]=CODE_ToFlexStrucClamp(codep1,CODE_GetIbodyFlexStruc(codep2));
              break;
            }
          }
        }
      }
    }
  }
}

//==============================================================================
/// Finds the clamp particles and updates the code.
/// Encuentra las particulas de abrazadera y actualiza el codigo.
//==============================================================================
void SetFlexStrucClampCodes(unsigned npb,const float4* poscell,const StFlexStrucData* flexstrucdata,typecode* code){
  if(npb){
    dim3 sgridb=GetSimpleGridSize(npb,SPHBSIZE);
    KerSetFlexStrucClampCodes <<<sgridb,SPHBSIZE>>> (npb,poscell,flexstrucdata,code);
  }
}

//==============================================================================
/// Counts the number of flexible structure particles (includes clamps).
/// Cuenta el numero de particulas de estructura flexible (incluye abrazaderas).
//==============================================================================
unsigned CountFlexStrucParts(unsigned npb,const typecode* code){
  if(npb){
    thrust::device_ptr<const typecode> dev_code(code);
    return thrust::count_if(dev_code,dev_code+npb,IsFlexStrucAny());
  }
  return 0;
}

//==============================================================================
/// Calculates indices to the main arrays for the flexible structure particles.
/// Calcula los indices de las matrices principales para las particulas de estructura flexible.
//==============================================================================
void CalcFlexStrucRidp(unsigned npb,const typecode* code,unsigned* flexstrucridp){
  if(npb){
    thrust::counting_iterator<unsigned> idx(0);
    thrust::device_ptr<const typecode> dev_code(code);
    thrust::device_ptr<unsigned> dev_flexstrucridp(flexstrucridp);
    thrust::copy_if(idx,idx+npb,dev_code,dev_flexstrucridp,IsFlexStrucAny());
  }
}

//==============================================================================
/// Gathers values from a main array into the smaller flexible structure array.
/// Reune valores de una matriz principal en la matriz de estructura flexible mas reducida.
//==============================================================================
void GatherToFlexStrucArray(unsigned npfs,const unsigned* flexstrucridp,const float4* fullarray,float4* flexstrucarray){
  if(npfs){
    thrust::device_ptr<const unsigned> dev_flexstrucridp(flexstrucridp);
    thrust::device_ptr<const float4> dev_fullarray(fullarray);
    thrust::device_ptr<float4> dev_flexstrucarray(flexstrucarray);
    thrust::gather(dev_flexstrucridp,dev_flexstrucridp+npfs,dev_fullarray,dev_flexstrucarray);
  }
}

//==============================================================================
/// Gathers values from a main array into the smaller flexible structure array.
/// Reune valores de una matriz principal en la matriz de estructura flexible mas reducida.
//==============================================================================
void GatherToFlexStrucArray(unsigned npfs,const unsigned* flexstrucridp,const float3* fullarray,float3* flexstrucarray){
  if(npfs){
    thrust::device_ptr<const unsigned> dev_flexstrucridp(flexstrucridp);
    thrust::device_ptr<const float3> dev_fullarray(fullarray);
    thrust::device_ptr<float3> dev_flexstrucarray(flexstrucarray);
    thrust::gather(dev_flexstrucridp,dev_flexstrucridp+npfs,dev_fullarray,dev_flexstrucarray);
  }
}

//==============================================================================
/// Counts the total number of flexible structure pairs (neighbours).
/// Cuenta el numero total de pares de estructuras flexibles (vecinos).
//==============================================================================
__global__ void KerCountFlexStrucPairs(unsigned n,const float4* poscell0,unsigned* numpairs){
  const unsigned p=blockIdx.x*blockDim.x+threadIdx.x; //-Number of thread.
  if(p<n){
    const unsigned pfs1=p;      //-Number of particle.
    unsigned numpairsp1=0;

    //-Loads particle p1 data.
    const float4 pscell0p1=poscell0[pfs1];

    //-Loop through other flexible structure particles.
    for(unsigned pfs2=0;pfs2<n;pfs2++){
      const float4 pscell0p2=poscell0[pfs2];
      float drx0=pscell0p1.x-pscell0p2.x+CTE.poscellsize*(PSCEL_GetfX(pscell0p1.w)-PSCEL_GetfX(pscell0p2.w));
      float dry0=pscell0p1.y-pscell0p2.y+CTE.poscellsize*(PSCEL_GetfY(pscell0p1.w)-PSCEL_GetfY(pscell0p2.w));
      float drz0=pscell0p1.z-pscell0p2.z+CTE.poscellsize*(PSCEL_GetfZ(pscell0p1.w)-PSCEL_GetfZ(pscell0p2.w));
      const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
      if(rr20<=CTE.kernelsize2&&rr20>=ALMOSTZERO)numpairsp1++;
    }
    numpairs[pfs1]=numpairsp1;
  }
}

//==============================================================================
/// Counts the total number of flexible structure pairs (neighbours).
/// Cuenta el numero total de pares de estructuras flexibles (vecinos).
//==============================================================================
unsigned CountFlexStrucPairs(unsigned npfs,const float4* poscell0,unsigned* numpairs){
  if(npfs){
    dim3 sgridb=GetSimpleGridSize(npfs,SPHBSIZE);
    KerCountFlexStrucPairs <<<sgridb,SPHBSIZE>>> (npfs,poscell0,numpairs);
    thrust::device_ptr<unsigned> dev_numpairs(numpairs);
    return thrust::reduce(dev_numpairs,dev_numpairs+npfs);
  }
  return 0;
}

//==============================================================================
/// Sets the indices for each flexible structure pair.
/// Establece los indices para cada par de estructuras flexibles.
//==============================================================================
__global__ void KerSetFlexStrucPairs(unsigned n,const float4* poscell0,unsigned** pairidx)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of thread.
  if(p<n){
    const unsigned pfs1=p;      //-Number of particle.
    unsigned idx=0;

    //-Loads particle p1 data.
    const float4 pscell0p1=poscell0[pfs1];

    //-Loop through other flexible structure particles.
    for(unsigned pfs2=0;pfs2<n;pfs2++){
      const float4 pscell0p2=poscell0[pfs2];
      float drx0=pscell0p1.x-pscell0p2.x+CTE.poscellsize*(PSCEL_GetfX(pscell0p1.w)-PSCEL_GetfX(pscell0p2.w));
      float dry0=pscell0p1.y-pscell0p2.y+CTE.poscellsize*(PSCEL_GetfY(pscell0p1.w)-PSCEL_GetfY(pscell0p2.w));
      float drz0=pscell0p1.z-pscell0p2.z+CTE.poscellsize*(PSCEL_GetfZ(pscell0p1.w)-PSCEL_GetfZ(pscell0p2.w));
      const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
      if(rr20<=CTE.kernelsize2&&rr20>=ALMOSTZERO)pairidx[pfs1][idx++]=pfs2;
    }
  }
}

//==============================================================================
/// Sets the indices for each flexible structure pair.
/// Establece los indices para cada par de estructuras flexibles.
//==============================================================================
void SetFlexStrucPairs(unsigned npfs,const float4* poscell0,unsigned** pairidx){
  if(npfs){
    dim3 sgridb=GetSimpleGridSize(npfs,SPHBSIZE);
    KerSetFlexStrucPairs <<<sgridb,SPHBSIZE>>> (npfs,poscell0,pairidx);
  }
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> __global__ void KerCalcFlexStrucKerCorr(unsigned n,const typecode* code,const StFlexStrucData* flexstrucdata
    ,const unsigned* flexstrucridp,const float4* poscell0,const unsigned* numpairs,const unsigned* const* pairidx
    ,tmatrix3f* kercorr)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of thread.
  if(p<n){
    const unsigned pfs1=p;      //-Number of particle.

    //-Get number of pairs for this particle.
    const unsigned numpairsp1=numpairs[pfs1];

    //-If this particle has pairs.
    if(numpairsp1){
      tmatrix3f kercorrp1={0};

      //-Obtains basic data of particle p1.
      const float vol0p1=flexstrucdata[CODE_GetIbodyFlexStruc(code[flexstrucridp[pfs1]])].vol0;
      const float4 pscell0p1=poscell0[pfs1];

      //-Calculate kernel correction matrix.
      for(unsigned pair=0;pair<numpairsp1;pair++){
        const unsigned pfs2=pairidx[pfs1][pair];
        const float4 pscell0p2=poscell0[pfs2];
        float drx0=pscell0p1.x-pscell0p2.x + CTE.poscellsize*(PSCEL_GetfX(pscell0p1.w)-PSCEL_GetfX(pscell0p2.w));
        float dry0=pscell0p1.y-pscell0p2.y + CTE.poscellsize*(PSCEL_GetfY(pscell0p1.w)-PSCEL_GetfY(pscell0p2.w));
        float drz0=pscell0p1.z-pscell0p2.z + CTE.poscellsize*(PSCEL_GetfZ(pscell0p1.w)-PSCEL_GetfZ(pscell0p2.w));
        const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
        //-Computes kernel.
        const float fac0=cufsph::GetKernel_Fac<tker>(rr20);
        const float frx0=fac0*drx0,fry0=fac0*dry0,frz0=fac0*drz0; //-Gradients.
        kercorrp1.a11-=vol0p1*drx0*frx0; kercorrp1.a12-=vol0p1*drx0*fry0; kercorrp1.a13-=vol0p1*drx0*frz0;
        kercorrp1.a21-=vol0p1*dry0*frx0; kercorrp1.a22-=vol0p1*dry0*fry0; kercorrp1.a23-=vol0p1*dry0*frz0;
        kercorrp1.a31-=vol0p1*drz0*frx0; kercorrp1.a32-=vol0p1*drz0*fry0; kercorrp1.a33-=vol0p1*drz0*frz0;
      }
      if(simulate2d){
        kercorrp1.a12=kercorrp1.a21=kercorrp1.a23=kercorrp1.a32=0.0;
        kercorrp1.a22=1.0;
      }
      kercorr[pfs1]=cumath::InverseMatrix3x3(kercorrp1);
    }
  }
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> void CalcFlexStrucKerCorrT(const StInterParmsFlexStrucg& tfs){
  if(tfs.vnpfs){
    dim3 sgridb=GetSimpleGridSize(tfs.vnpfs,SPHBSIZE);
    KerCalcFlexStrucKerCorr<tker,simulate2d> <<<sgridb,SPHBSIZE>>>
        (tfs.vnpfs,tfs.code,tfs.flexstrucdata,tfs.flexstrucridp,tfs.poscell0,tfs.numpairs,tfs.pairidx,const_cast<tmatrix3f*>(tfs.kercorr));
  }
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker> void CalcFlexStrucKerCorr_gt0(const StInterParmsFlexStrucg& tfs){
  if(tfs.simulate2d)CalcFlexStrucKerCorrT<tker,true>  (tfs);
  else              CalcFlexStrucKerCorrT<tker,false> (tfs);
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
void CalcFlexStrucKerCorr(const StInterParmsFlexStrucg& tfs){
  switch(tfs.tkernel){
    case KERNEL_Wendland:    CalcFlexStrucKerCorr_gt0<KERNEL_Wendland  >(tfs);  break;
#ifndef DISABLE_KERNELS_EXTRA
    case KERNEL_WendlandC6:  CalcFlexStrucKerCorr_gt0<KERNEL_WendlandC6>(tfs);  break;
#endif
    default: throw "KERNEL option not included in the compilation for FlexStruc...";
  }
}

//==============================================================================
/// Calculates the deformation gradient matrix for each flexible structure particle.
/// Calcula la matriz de gradiente de deformacion para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> __global__ void KerCalcFlexStrucDefGrad(unsigned n,const float4* poscell,const typecode* code
    ,const StFlexStrucData* flexstrucdata,const unsigned* flexstrucridp
    ,const float4* poscell0,const unsigned* numpairs,const unsigned* const* pairidx,const tmatrix3f* kercorr
    ,tmatrix3f* defgrad)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of thread.
  if(p<n){
    const unsigned pfs1=p;      //-Number of particle.

    //-Get number of pairs for this particle.
    const unsigned numpairsp1=numpairs[pfs1];

    //-If this particle has pairs.
    if(numpairsp1){
      tmatrix3f defgradp1={0};

      //-Obtains basic data of particle p1.
      const unsigned p1=flexstrucridp[pfs1];
      const float vol0p1=flexstrucdata[CODE_GetIbodyFlexStruc(code[p1])].vol0;
      const float4 pscellp1=poscell[p1];
      const float4 pscell0p1=poscell0[pfs1];
      const tmatrix3f kercorrp1=kercorr[pfs1];

      //-Calculate deformation gradient.
      for(unsigned pair=0;pair<numpairsp1;pair++){
        const unsigned pfs2=pairidx[pfs1][pair];
        const unsigned p2=flexstrucridp[pfs2];
        const float4 pscellp2=poscell[p2];
        const float4 pscell0p2=poscell0[pfs2];
        const float drx=pscellp1.x-pscellp2.x + CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
        const float dry=pscellp1.y-pscellp2.y + CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
        const float drz=pscellp1.z-pscellp2.z + CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
        const float drx0=pscell0p1.x-pscell0p2.x + CTE.poscellsize*(PSCEL_GetfX(pscell0p1.w)-PSCEL_GetfX(pscell0p2.w));
        const float dry0=pscell0p1.y-pscell0p2.y + CTE.poscellsize*(PSCEL_GetfY(pscell0p1.w)-PSCEL_GetfY(pscell0p2.w));
        const float drz0=pscell0p1.z-pscell0p2.z + CTE.poscellsize*(PSCEL_GetfZ(pscell0p1.w)-PSCEL_GetfZ(pscell0p2.w));
        const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
        const float fac0=cufsph::GetKernel_Fac<tker>(rr20);
        const float frx0=fac0*drx0,fry0=fac0*dry0,frz0=fac0*drz0; //-Gradients.
        defgradp1.a11-=vol0p1*drx*frx0; defgradp1.a12-=vol0p1*drx*fry0; defgradp1.a13-=vol0p1*drx*frz0;
        defgradp1.a21-=vol0p1*dry*frx0; defgradp1.a22-=vol0p1*dry*fry0; defgradp1.a23-=vol0p1*dry*frz0;
        defgradp1.a31-=vol0p1*drz*frx0; defgradp1.a32-=vol0p1*drz*fry0; defgradp1.a33-=vol0p1*drz*frz0;
      }
      if(simulate2d){
        defgradp1.a12=defgradp1.a21=defgradp1.a23=defgradp1.a32=0.0;
        defgradp1.a22=1.0;
      }
      defgrad[pfs1]=cumath::MulMatrix3x3(defgradp1,kercorrp1);
    }
  }
}

//==============================================================================
/// Calculates the deformation gradient matrix for each flexible structure particle.
/// Calcula la matriz de gradiente de deformacion para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> void CalcFlexStrucDefGradT(const StInterParmsFlexStrucg& tfs){
  if(tfs.vnpfs){
    dim3 sgridb=GetSimpleGridSize(tfs.vnpfs,SPHBSIZE);
    KerCalcFlexStrucDefGrad<tker,simulate2d> <<<sgridb,SPHBSIZE,0,tfs.stm>>>
        (tfs.vnpfs,tfs.poscell,tfs.code,tfs.flexstrucdata,tfs.flexstrucridp,tfs.poscell0,tfs.numpairs,tfs.pairidx,tfs.kercorr,tfs.defgrad);
  }
}

//==============================================================================
/// Calculates the deformation gradient matrix for each flexible structure particle.
/// Calcula la matriz de gradiente de deformacion para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker> void CalcFlexStrucDefGrad_ct0(const StInterParmsFlexStrucg& tfs){
  if(tfs.simulate2d)CalcFlexStrucDefGradT<tker,true>  (tfs);
  else              CalcFlexStrucDefGradT<tker,false> (tfs);
}

//==============================================================================
/// Calculates the surface normal for each flexible structure particle.
/// Calcula la superficie normal para cada particula de estructura flexible.
//==============================================================================
__global__ void KerCalcFlexStrucNormals(unsigned n,const unsigned* flexstrucridp
    ,const tmatrix3f* defgrad,const float3* boundnor0
    ,float3* boundnor)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of thread.
  if(p<n){
    const float3 boundnor0p=boundnor0[p];
    if(boundnor0p.x!=0 || boundnor0p.y!=0 || boundnor0p.z!=0){
      const tmatrix3f rot=cumath::InverseMatrix3x3(cumath::TrasMatrix3x3(defgrad[p]));
      float3 boundnornewp;
      boundnornewp.x=rot.a11*boundnor0p.x+rot.a12*boundnor0p.y+rot.a13*boundnor0p.z;
      boundnornewp.y=rot.a21*boundnor0p.x+rot.a22*boundnor0p.y+rot.a23*boundnor0p.z;
      boundnornewp.z=rot.a31*boundnor0p.x+rot.a32*boundnor0p.y+rot.a33*boundnor0p.z;
      const float mag0=sqrt(boundnor0p.x*boundnor0p.x+boundnor0p.y*boundnor0p.y+boundnor0p.z*boundnor0p.z);
      const float magnew=sqrt(boundnornewp.x*boundnornewp.x+boundnornewp.y*boundnornewp.y+boundnornewp.z*boundnornewp.z);
      boundnornewp.x*=mag0/magnew; boundnornewp.y*=mag0/magnew; boundnornewp.z*=mag0/magnew;
      boundnor[flexstrucridp[p]]=boundnornewp;
    }
  }
}

//==============================================================================
/// Updates the geometric information for each flexible structure particle.
/// Actualiza la informacion geometrica de cada particula de estructura flexible.
//==============================================================================
void UpdateFlexStrucGeometry(const StInterParmsFlexStrucg& tfs){
  switch(tfs.tkernel){
    case KERNEL_Wendland:    CalcFlexStrucDefGrad_ct0<KERNEL_Wendland  >(tfs);  break;
#ifndef DISABLE_KERNELS_EXTRA
    case KERNEL_WendlandC6:  CalcFlexStrucDefGrad_ct0<KERNEL_WendlandC6>(tfs);  break;
#endif
    default: throw "KERNEL option not included in the compilation for FlexStruc...";
  }

  if(tfs.vnpfs && tfs.tmdbc2==MDBC2_NoSlipOrFree){
    dim3 sgridb=GetSimpleGridSize(tfs.vnpfs,SPHBSIZE);
    KerCalcFlexStrucNormals <<<sgridb,SPHBSIZE,0,tfs.stm>>>(tfs.vnpfs
      ,tfs.flexstrucridp,tfs.defgrad,tfs.boundnor0,tfs.boundnor);
  }
}

//==============================================================================
/// Calculates the PK1 stress matrix for each flexible structure particle.
/// Calcula la matriz de tension PK1 para cada particula de estructura flexible.
//==============================================================================
__device__ tmatrix3f KerCalcFlexStrucPK1Stress(const tmatrix3f& defgrad,const tmatrix6f& cmat)
{
  //-Calculate Green-Lagrange strain from deformation gradient.
  tmatrix3f gl=cumath::MulMatrix3x3(cumath::TrasMatrix3x3(defgrad),defgrad);
  gl.a11-=1.0f; gl.a22-=1.0f; gl.a33-=1.0f;
  gl.a11*=0.5f; gl.a12*=0.5f; gl.a13*=0.5f;
  gl.a21*=0.5f; gl.a22*=0.5f; gl.a23*=0.5f;
  gl.a31*=0.5f; gl.a32*=0.5f; gl.a33*=0.5f;
  //-Convert to Voigt notation.
  const float gl_1=gl.a11;
  const float gl_2=gl.a22;
  const float gl_3=gl.a33;
  const float gl_4=gl.a23+gl.a32;
  const float gl_5=gl.a31+gl.a13;
  const float gl_6=gl.a12+gl.a21;
  //-Multiply with stiffness tensor to get PK2 stress in Voigt form.
  const float pk2_1=cmat.a11*gl_1+cmat.a12*gl_2+cmat.a13*gl_3+cmat.a14*gl_4+cmat.a15*gl_5+cmat.a16*gl_6;
  const float pk2_2=cmat.a21*gl_1+cmat.a22*gl_2+cmat.a23*gl_3+cmat.a24*gl_4+cmat.a25*gl_5+cmat.a26*gl_6;
  const float pk2_3=cmat.a31*gl_1+cmat.a32*gl_2+cmat.a33*gl_3+cmat.a34*gl_4+cmat.a35*gl_5+cmat.a36*gl_6;
  const float pk2_4=cmat.a41*gl_1+cmat.a42*gl_2+cmat.a43*gl_3+cmat.a44*gl_4+cmat.a45*gl_5+cmat.a46*gl_6;
  const float pk2_5=cmat.a51*gl_1+cmat.a52*gl_2+cmat.a53*gl_3+cmat.a54*gl_4+cmat.a55*gl_5+cmat.a56*gl_6;
  const float pk2_6=cmat.a61*gl_1+cmat.a62*gl_2+cmat.a63*gl_3+cmat.a64*gl_4+cmat.a65*gl_5+cmat.a66*gl_6;
  //-Convert PK2 stress back to normal notation.
  const tmatrix3f pk2={pk2_1,pk2_6,pk2_5,pk2_6,pk2_2,pk2_4,pk2_5,pk2_4,pk2_3};
  //-Convert PK2 to PK1 and return.
  return cumath::MulMatrix3x3(defgrad,pk2);
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker,TpVisco tvisco,TpMdbc2Mode tmdbc2x>
  __global__ void KerInteractionForcesFlexStruc(unsigned n,float visco
  ,int scelldiv,int4 nc,int3 cellzero,const int2* beginendcellfluid,const unsigned* dcell
  ,const float4* poscell,const float4* velrhop,const typecode* code
  ,const byte* boundmodx,const float3* tangenvel
  ,const StFlexStrucData* flexstrucdata,const unsigned* flexstrucridp
  ,const float4* poscell0,const unsigned* numpairs,const unsigned* const* pairidx
  ,const tmatrix3f* kercorr,const tmatrix3f* defgrad
  ,float* flexstrucdt,float3* ace)
{
  const unsigned p=blockIdx.x*blockDim.x + threadIdx.x; //-Number of thread.
  if(p<n){
    const unsigned pfs1=p;      //-Number of particle.
    const unsigned p1=flexstrucridp[pfs1];

    //-Get codep1.
    const typecode codep1=code[p1];
    if(CODE_IsFlexStrucFlex(codep1)){
      float3 acep1=make_float3(0,0,0);

      //-Obtains basic data of particle p1.
      const float4 pscellp1=poscell[p1];
      float4 velrhop1=velrhop[p1];
      const float pressp1=cufsph::ComputePressCte(velrhop1.w);
      const float4 pscell0p1=poscell0[pfs1];
      const tmatrix3f kercorrp1=kercorr[pfs1];
      const tmatrix3f defgradp1=defgrad[pfs1];

      //-Obtains flexible structure data.
      const float vol0p1=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].vol0;
      const float rho0p1=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].rho0;
      const float youngmod=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].youngmod;
      const float poissratio=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].poissratio;
      const float hgfactor=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].hgfactor;
      const tmatrix6f cmat=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].cmat;
	  const bool rsterm = flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].rsterm;
      const tmatrix3f pk1p1=KerCalcFlexStrucPK1Stress(defgradp1,cmat);
      const tmatrix3f pk1kercorrp1=cumath::MulMatrix3x3(pk1p1,kercorrp1);

      //-Get current mass of flexible structure particle.
      const float mass0p1=vol0p1*rho0p1;
      const float rhop1=rho0p1/cumath::Determinant3x3(defgradp1);

      //-Calculate structural speed of sound.
      const float csp1=sqrt(youngmod*(1.0-poissratio)/(rhop1*(1.0+poissratio)*(1.0-2.0*poissratio)));

      //-Modify values if using mDBC.
      float massp2=CTE.massf;
      if(tmdbc2x==MDBC2_NoSlipOrFree){
        if(BCM_IsMassOff(boundmodx[p1]))massp2=0;
        const float3 tangentvelp1=tangenvel[p1];
        velrhop1.x=tangentvelp1.x;
        velrhop1.y=tangentvelp1.y;
        velrhop1.z=tangentvelp1.z;
      }

      //-Obtains neighborhood search limits.
      int ini1,fin1,ini2,fin2,ini3,fin3;
      cunsearch::InitCte(dcell[p1],scelldiv,nc,cellzero,ini1,fin1,ini2,fin2,ini3,fin3);

      //-Flexible structure-Fluid interaction.
      for(int c3=ini3;c3<fin3;c3+=nc.w){
        for(int c2=ini2;c2<fin2;c2+=nc.x){
          unsigned pini,pfin=0;  cunsearch::ParticleRange(c2,c3,ini1,fin1,beginendcellfluid,pini,pfin);
          if(pfin){
            for(int p2=pini;p2<pfin;p2++){
              if(CODE_IsFluid(code[p2])){
                const float4 pscellp2=poscell[p2];
                const float drx=pscellp1.x-pscellp2.x+CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
                const float dry=pscellp1.y-pscellp2.y+CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
                const float drz=pscellp1.z-pscellp2.z+CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
                const float rr2=drx*drx+dry*dry+drz*drz;
                if(rr2<=CTE.kernelsize2&&rr2>=ALMOSTZERO){
                  //-Computes kernel.
                  const float fac=cufsph::GetKernel_Fac<tker>(rr2);
                  const float frx=fac*drx,fry=fac*dry,frz=fac*drz; //-Gradients.
                  //-Obtains velocity of particle p2 and compute difference.
                  const float4 velrhop2=velrhop[p2];
                  const float dvx=velrhop1.x-velrhop2.x,dvy=velrhop1.y-velrhop2.y,dvz=velrhop1.z-velrhop2.z;
                  //-Pressure derivative (Momentum equation).
                  const float pressp2=cufsph::ComputePressCte(velrhop2.w);
                  const float prs=(pressp1+pressp2)/(velrhop1.w*velrhop2.w);
                  const float p_vpm=-prs*massp2*(CTE.massf/mass0p1);
                  acep1.x+=p_vpm*frx; acep1.y+=p_vpm*fry; acep1.z+=p_vpm*frz;                  
                  //-Artificial viscosity.
                  if(tvisco==VISCO_Artificial){
                    const float dot=drx*dvx+dry*dvy+drz*dvz;
                    if(dot<0){
                      const float dot_rr2=dot/(rr2+CTE.eta2);
                      const float amubar=CTE.kernelh*dot_rr2;
                      const float robar=(velrhop1.w+velrhop2.w)*0.5f;
                      const float pi_visc=(-visco*CTE.cs0*amubar/robar)*massp2*(CTE.massf/mass0p1);
                      acep1.x-=pi_visc*frx; acep1.y-=pi_visc*fry; acep1.z-=pi_visc*frz;
                    }
                  }
                  //-Laminar viscosity.
                  else{
                    const float robar2=(velrhop1.w+velrhop2.w);
                    const float temp=4.f*visco/((rr2+CTE.eta2)*robar2);
                    const float vtemp=massp2*temp*(drx*frx+dry*fry+drz*frz)*(CTE.massf/mass0p1);
                    acep1.x+=vtemp*dvx; acep1.y+=vtemp*dvy; acep1.z+=vtemp*dvz;
                  }
                }
              }
            }
          }
        }
      }

      //-Loop through pairs and calculate forces.
      for(unsigned pair=0;pair<numpairs[pfs1];pair++){
        const unsigned pfs2=pairidx[pfs1][pair];
        const float4 pscell0p2=poscell0[pfs2];
        float drx0=pscell0p1.x-pscell0p2.x+CTE.poscellsize*(PSCEL_GetfX(pscell0p1.w)-PSCEL_GetfX(pscell0p2.w));
        float dry0=pscell0p1.y-pscell0p2.y+CTE.poscellsize*(PSCEL_GetfY(pscell0p1.w)-PSCEL_GetfY(pscell0p2.w));
        float drz0=pscell0p1.z-pscell0p2.z+CTE.poscellsize*(PSCEL_GetfZ(pscell0p1.w)-PSCEL_GetfZ(pscell0p2.w));
        const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
        const float fac0=cufsph::GetKernel_Fac<tker>(rr20);
        const float frx0=fac0*drx0,fry0=fac0*dry0,frz0=fac0*drz0; //-Gradients.
        //-Acceleration due to structure.
        const tmatrix3f defgradp2=defgrad[pfs2];
        const tmatrix3f pk1p2=KerCalcFlexStrucPK1Stress(defgradp2,cmat);
        const tmatrix3f kercorrp2=kercorr[pfs2];
        const tmatrix3f pk1kercorrp2=cumath::MulMatrix3x3(pk1p2,kercorrp2);
        tmatrix3f pk1kercorrp1p2;
        pk1kercorrp1p2.a11=pk1kercorrp1.a11+pk1kercorrp2.a11; pk1kercorrp1p2.a12=pk1kercorrp1.a12+pk1kercorrp2.a12; pk1kercorrp1p2.a13=pk1kercorrp1.a13+pk1kercorrp2.a13;
        pk1kercorrp1p2.a21=pk1kercorrp1.a21+pk1kercorrp2.a21; pk1kercorrp1p2.a22=pk1kercorrp1.a22+pk1kercorrp2.a22; pk1kercorrp1p2.a23=pk1kercorrp1.a23+pk1kercorrp2.a23;
        pk1kercorrp1p2.a31=pk1kercorrp1.a31+pk1kercorrp2.a31; pk1kercorrp1p2.a32=pk1kercorrp1.a32+pk1kercorrp2.a32; pk1kercorrp1p2.a33=pk1kercorrp1.a33+pk1kercorrp2.a33;
        float3 pk1kercorrdw;
        pk1kercorrdw.x=pk1kercorrp1p2.a11*frx0+pk1kercorrp1p2.a12*fry0+pk1kercorrp1p2.a13*frz0;
        pk1kercorrdw.y=pk1kercorrp1p2.a21*frx0+pk1kercorrp1p2.a22*fry0+pk1kercorrp1p2.a23*frz0;
        pk1kercorrdw.z=pk1kercorrp1p2.a31*frx0+pk1kercorrp1p2.a32*fry0+pk1kercorrp1p2.a33*frz0;
        acep1.x+=pk1kercorrdw.x*vol0p1/rho0p1; acep1.y+=pk1kercorrdw.y*vol0p1/rho0p1; acep1.z+=pk1kercorrdw.z*vol0p1/rho0p1;
        //-Hourglass correction.
        if(hgfactor){
          const unsigned p2=flexstrucridp[pfs2];
          const float4 pscellp2=poscell[p2];
          float drx=pscellp1.x-pscellp2.x + CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
          float dry=pscellp1.y-pscellp2.y + CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
          float drz=pscellp1.z-pscellp2.z + CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
          const float rr2=drx*drx+dry*dry+drz*drz;
          const float wab=cufsph::GetKernel_Wab<tker>(rr2);
          const float xijbarx=defgradp1.a11*drx0+defgradp1.a12*dry0+defgradp1.a13*drz0;
          const float xijbary=defgradp1.a21*drx0+defgradp1.a22*dry0+defgradp1.a23*drz0;
          const float xijbarz=defgradp1.a31*drx0+defgradp1.a32*dry0+defgradp1.a33*drz0;
          const float xjibarx=-(defgradp2.a11*drx0+defgradp2.a12*dry0+defgradp2.a13*drz0);
          const float xjibary=-(defgradp2.a21*drx0+defgradp2.a22*dry0+defgradp2.a23*drz0);
          const float xjibarz=-(defgradp2.a31*drx0+defgradp2.a32*dry0+defgradp2.a33*drz0);
          const float3 epsij=make_float3(drx-xijbarx,dry-xijbary,drz-xijbarz);
          const float3 epsji=make_float3(-drx-xjibarx,-dry-xjibary,-drz-xjibarz);
          const float rr=sqrt(rr2);
          const float deltaij=(epsij.x*drx+epsij.y*dry+epsij.z*drz)/rr;
          const float deltaji=-(epsji.x*drx+epsji.y*dry+epsji.z*drz)/rr;
          const float mulfac=(hgfactor*vol0p1*vol0p1*wab*youngmod/(rr20*rr*mass0p1)*0.5f*(deltaij+deltaji));
          acep1.x-=mulfac*drx; acep1.y-=mulfac*dry; acep1.z-=mulfac*drz;
        }
        //-<vs_rs_ini>
        //-Riemann stabilisation term. 
        if(rsterm){
          velrhop1 = velrhop[p1];
          const unsigned p2=flexstrucridp[pfs2];
          const float4 pscellp2=poscell[p2];
          const float drx=pscellp1.x-pscellp2.x+CTE.poscellsize*(PSCEL_GetfX(pscellp1.w)-PSCEL_GetfX(pscellp2.w));
          const float dry=pscellp1.y-pscellp2.y+CTE.poscellsize*(PSCEL_GetfY(pscellp1.w)-PSCEL_GetfY(pscellp2.w));
          const float drz=pscellp1.z-pscellp2.z+CTE.poscellsize*(PSCEL_GetfZ(pscellp1.w)-PSCEL_GetfZ(pscellp2.w));
          const float rr2=drx*drx+dry*dry+drz*drz;
          const float4 velrhop2=velrhop[p2];
          const float dvx=velrhop1.x-velrhop2.x,dvy=velrhop1.y-velrhop2.y,dvz=velrhop1.z-velrhop2.z;
          const float rr=sqrt(rr2);
          const float3 eij=make_float3(-drx/rr,-dry/rr,-drz/rr);
          const float ul=velrhop1.x*eij.x+velrhop1.y*eij.y+velrhop1.z*eij.z;
          const float ur=velrhop2.x*eij.x+velrhop2.y*eij.y+velrhop2.z*eij.z;
          const float beta=(ul==ur? 0: max(0.f,(ul-ur)/fabsf(ul-ur)));
          const float cs0p1=sqrt(youngmod*(1.f-poissratio)/(rho0p1*(1.f+poissratio)*(1.f-2.f*poissratio)));
          const float rho0p2=flexstrucdata[CODE_GetIbodyFlexStruc(code[p2])].rho0;
          const float vol0p2=flexstrucdata[CODE_GetIbodyFlexStruc(code[p2])].vol0;
          const float rhop2=rho0p2/cumath::Determinant3x3(defgradp2);
          const float gammaij=beta*cs0p1/rhop1*(rhop1+rhop2)/2.0f*(dvx*drx+dvy*dry+dvz*drz)/rr;
          const float J=cumath::Determinant3x3(defgradp1);
          const tmatrix3f invtransF=cumath::TrasMatrix3x3(cumath::InverseMatrix3x3(defgradp1));
          const float s=J*gammaij;
          acep1.x+=(invtransF.a11*s*frx0+invtransF.a12*s*fry0+invtransF.a13*s*frz0)*vol0p2;
          acep1.y+=(invtransF.a21*s*frx0+invtransF.a22*s*fry0+invtransF.a23*s*frz0)*vol0p2;
          acep1.z+=(invtransF.a31*s*frx0+invtransF.a32*s*fry0+invtransF.a33*s*frz0)*vol0p2;
        }//-<vs_rs_end>
      }

      //-Store results.
      if(acep1.x||acep1.y||acep1.z||csp1){
        float3 r=ace[p1]; r.x+=acep1.x; r.y+=acep1.y; r.z+=acep1.z; ace[p1]=r;
        if(csp1>flexstrucdt[pfs1])flexstrucdt[pfs1]=csp1;
      }
    }
  }
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker,TpVisco tvisco,TpMdbc2Mode tmdbc2> 
  void Interaction_ForcesFlexStrucT(const StInterParmsFlexStrucg& tfs)
{
  if(tfs.vnpfs){
    const StDivDataGpu& dvd=tfs.divdatag;
    dim3 sgridb=GetSimpleGridSize(tfs.vnpfs,SPHBSIZE);
    KerInteractionForcesFlexStruc<tker,tvisco,tmdbc2> <<<sgridb,SPHBSIZE,0,tfs.stm>>>
      (tfs.vnpfs,tfs.viscob,dvd.scelldiv,dvd.nc,dvd.cellzero
      ,dvd.beginendcell+dvd.cellfluid,tfs.dcell,tfs.poscell,tfs.velrhop
      ,tfs.code,tfs.boundmode,tfs.tangenvel,tfs.flexstrucdata
      ,tfs.flexstrucridp,tfs.poscell0,tfs.numpairs,tfs.pairidx,tfs.kercorr
      ,tfs.defgrad,tfs.flexstrucdt,tfs.ace);
  }
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker,TpVisco tvisco> 
  void Interaction_ForcesFlexStruc_gt1(const StInterParmsFlexStrucg& tfs)
{
  if(tfs.tmdbc2==MDBC2_NoSlipOrFree)Interaction_ForcesFlexStrucT<tker,tvisco,MDBC2_NoSlipOrFree>(tfs);
  else                              Interaction_ForcesFlexStrucT<tker,tvisco,MDBC2_None        >(tfs);
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker> void Interaction_ForcesFlexStruc_gt0(const StInterParmsFlexStrucg& tfs){
  if(tfs.tvisco==VISCO_Artificial)     Interaction_ForcesFlexStruc_gt1<tker,VISCO_Artificial>(tfs);
  else if(tfs.tvisco==VISCO_Laminar)   Interaction_ForcesFlexStruc_gt1<tker,VISCO_Laminar>   (tfs);
  else if(tfs.tvisco==VISCO_LaminarSPS)Interaction_ForcesFlexStruc_gt1<tker,VISCO_LaminarSPS>(tfs);
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
void Interaction_ForcesFlexStruc(const StInterParmsFlexStrucg& tfs){
  switch(tfs.tkernel){
    case KERNEL_Wendland:    Interaction_ForcesFlexStruc_gt0<KERNEL_Wendland  >(tfs);  break;
#ifndef DISABLE_KERNELS_EXTRA
    case KERNEL_WendlandC6:  Interaction_ForcesFlexStruc_gt0<KERNEL_WendlandC6>(tfs);  break;
#endif
    default: throw "KERNEL option not included in the compilation for FlexStruc...";
  }
}

//==============================================================================
/// Updates particle position according to displacement.
/// Actualizacion de posicion de particulas segun desplazamiento.
//==============================================================================
__global__ void KerComputeStepPosFlexStruc(unsigned n,const unsigned* flexstrucridp
    ,const double2* posxypre,const double* poszpre,const double2* movxy,const double* movz
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code)
{
  unsigned pt=blockIdx.x*blockDim.x + threadIdx.x; //-Number of particle.
  if(pt<n){
    unsigned p=flexstrucridp[pt];
    const typecode rcode=code[p];
    const bool outrhop=CODE_IsOutRho(rcode);
    const bool flexstruc=CODE_IsFlexStrucFlex(rcode);
    const bool normal=(outrhop || CODE_IsNormal(rcode));
    if(normal && flexstruc){
      const double2 rmovxy=movxy[p];
      KerUpdatePos<false>(posxypre[p],poszpre[p],rmovxy.x,rmovxy.y,movz[p],outrhop,p,posxy,posz,dcell,code);  // Periodic not implemented yet.
    }
  }
}

//==============================================================================
/// Updates particle position according to displacement.
/// Actualizacion de posicion de particulas segun desplazamiento.
//==============================================================================
void ComputeStepPosFlexStruc(unsigned npfs,const unsigned* flexstrucridp
    ,const double2* posxypre,const double* poszpre,const double2* movxy,const double* movz
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code)
{
  if(npfs){
    dim3 sgrid=GetSimpleGridSize(npfs,SPHBSIZE);
    KerComputeStepPosFlexStruc <<<sgrid,SPHBSIZE>>> (npfs,flexstrucridp,posxypre,poszpre,movxy,movz,posxy,posz,dcell,code);
  }
}

//==============================================================================
/// Checks if any issues with FlexStruc particle update.
/// Comprueba si hay algun problema con la actualizacion de particulas FlexStruc.
//==============================================================================
bool FlexStrucStepIsValid(unsigned npb,const typecode* code){
  if(npb){
    thrust::device_ptr<const typecode> dev_code(code);
    return !thrust::any_of(dev_code,dev_code+npb,FlexStrucAnyIsOut());
  }
  return true;
}



//<vs_staggerfsi_ini>
//##############################################################################
//# Fast staggered-dt kernels for FlexStruc sub-stepping (operate on npfs only).
//##############################################################################
//==============================================================================
/// Zeroes ace[] and flexstrucdt[] for ONLY FlexStruc particles (avoids full-Np memset).
//==============================================================================
__global__ void KerResetFlexStrucAce(unsigned npfs,const unsigned* flexstrucridp,float3* ace,float* flexstrucdt)
{
  const unsigned pt=blockIdx.x*blockDim.x + threadIdx.x;
  if(pt<npfs){
    const unsigned p=flexstrucridp[pt]; //-Global particle index in sorted arrays.
    ace[p]=make_float3(0.f,0.f,0.f);
    flexstrucdt[pt]=0.f;
  }
}

//==============================================================================
/// Launches KerResetFlexStrucAce for CaseNflexstruc particles.
//==============================================================================
void ResetFlexStrucAce(unsigned npfs,const unsigned* flexstrucridp,float3* ace,float* flexstrucdt){
  if(npfs){
    dim3 sgrid=GetSimpleGridSize(npfs,SPHBSIZE);
    KerResetFlexStrucAce <<<sgrid,SPHBSIZE>>> (npfs,flexstrucridp,ace,flexstrucdt);
  }
}

//==============================================================================
/// Compactly saves pre-step pos/velrho for ONLY FlexStruc particles into device pre-buffers.
//==============================================================================
__global__ void KerSaveFlexStrucPre(unsigned npfs,const unsigned* flexstrucridp
    ,const double2* posxy,const double* posz,const float4* velrhop
    ,double2* fs_posxypre,double* fs_poszpre,float4* fs_velrhoppre)
{
  const unsigned pt=blockIdx.x*blockDim.x + threadIdx.x;
  if(pt<npfs){
    const unsigned p=flexstrucridp[pt]; //-Global particle index.
    fs_posxypre[pt]=posxy[p];
    fs_poszpre[pt]=posz[p];
    fs_velrhoppre[pt]=velrhop[p];
  }
}

//==============================================================================
/// Launches KerSaveFlexStrucPre for CaseNflexstruc particles.
//==============================================================================
void SaveFlexStrucPre(unsigned npfs,const unsigned* flexstrucridp
    ,const double2* posxy,const double* posz,const float4* velrhop
    ,double2* fs_posxypre,double* fs_poszpre,float4* fs_velrhoppre){
  if(npfs){
    dim3 sgrid=GetSimpleGridSize(npfs,SPHBSIZE);
    KerSaveFlexStrucPre <<<sgrid,SPHBSIZE>>> (npfs,flexstrucridp,posxy,posz,velrhop,fs_posxypre,fs_poszpre,fs_velrhoppre);
  }
}

//==============================================================================
/// Fused Symplectic-Predictor + Pos/Dcell/Code + PosCell update for ONLY FlexStruc particles.
/// Eliminates full-Np temporary mov/pre arrays and per-substep RunCellDivide().
//==============================================================================
__global__ void KerComputeStepFlexStrucSymplecticPreFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const double2* fs_posxypre,const double* fs_poszpre,const float4* fs_velrhoppre
    ,const float3* ace,double dtm,float3 gravity,double3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell)
{
  const unsigned pt=blockIdx.x*blockDim.x + threadIdx.x;
  if(pt<npfs){
    const unsigned p=flexstrucridp[pt];
    const typecode rcode=code[p];
    if(CODE_IsFlexStrucFlex(rcode)){
      const float4 rvelrhoppre=fs_velrhoppre[pt];
      const float3 race=ace[p];
      //-Computes total acceleration (zeroing Y in 2D).
      const double ax=double(race.x)+gravity.x;
      const double ay=(simulate2d? 0.0: double(race.y)+gravity.y);
      const double az=double(race.z)+gravity.z;
      //-Computes half-step predictor displacement.
      const double dx=double(rvelrhoppre.x)*dtm;
      const double dy=(simulate2d? 0.0: double(rvelrhoppre.y)*dtm);
      const double dz=double(rvelrhoppre.z)*dtm;
      //-Updates velocity while keeping boundary density velrhop[p].w unchanged.
      velrhop[p]=make_float4(
          float(double(rvelrhoppre.x) + ax*dtm),
          (simulate2d? 0.f: float(double(rvelrhoppre.y) + ay*dtm)),
          float(double(rvelrhoppre.z) + az*dtm),
          velrhop[p].w);
      //-Updates global position, Dcell, Code, and inline PosCell for valid particles.
      const bool outrhop=CODE_IsOutRho(rcode);
      if(outrhop || CODE_IsNormal(rcode)){
        KerUpdatePos<false>(fs_posxypre[pt],fs_poszpre[pt],dx,dy,dz,outrhop,p,posxy,posz,dcell,code);
        if(CODE_IsNormal(code[p])){
          const double2 rxy=posxy[p];
          const double rdx=rxy.x-posmin.x;
          const double rdy=rxy.y-posmin.y;
          const double rdz=posz[p]-posmin.z;
          int cx=int(rdx/poscellsize); if(cx<0)cx=0; //-Clamps cell index to non-negative domain.
          int cy=int(rdy/poscellsize); if(cy<0)cy=0;
          int cz=int(rdz/poscellsize); if(cz<0)cz=0;
          poscell[p]=make_float4(
              float(rdx-(double(poscellsize)*cx)),
              float(rdy-(double(poscellsize)*cy)),
              float(rdz-(double(poscellsize)*cz)),
              __uint_as_float(PSCEL_Code(cx,cy,cz)));
        }
      }
    }
  }
}

//==============================================================================
/// Launches KerComputeStepFlexStrucSymplecticPreFast for CaseNflexstruc particles.
//==============================================================================
void ComputeStepFlexStrucSymplecticPreFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const double2* fs_posxypre,const double* fs_poszpre,const float4* fs_velrhoppre
    ,const float3* ace,double dtm,tfloat3 gravity,tdouble3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell){
  if(npfs){
    dim3 sgrid=GetSimpleGridSize(npfs,SPHBSIZE);
    KerComputeStepFlexStrucSymplecticPreFast <<<sgrid,SPHBSIZE>>> (npfs,simulate2d,flexstrucridp
        ,fs_posxypre,fs_poszpre,fs_velrhoppre,ace,dtm,Float3(gravity),Double3(posmin),poscellsize
        ,posxy,posz,dcell,code,velrhop,poscell);
  }
}

//==============================================================================
/// Fused Symplectic-Corrector + Pos/Dcell/Code + PosCell update for ONLY FlexStruc particles.
/// Eliminates full-Np temporary mov/pre arrays and per-substep RunCellDivide().
//==============================================================================
__global__ void KerComputeStepFlexStrucSymplecticCorFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const double2* fs_posxypre,const double* fs_poszpre,const float4* fs_velrhoppre
    ,const float3* ace,double dtm,double dt,float3 gravity,double3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell)
{
  const unsigned pt=blockIdx.x*blockDim.x + threadIdx.x;
  if(pt<npfs){
    const unsigned p=flexstrucridp[pt];
    const typecode rcode=code[p];
    if(CODE_IsFlexStrucFlex(rcode)){
      const float4 rvelrhoppre=fs_velrhoppre[pt];
      const float3 race=ace[p];
      //-Computes total acceleration (zeroing Y in 2D).
      const double ax=double(race.x)+gravity.x;
      const double ay=(simulate2d? 0.0: double(race.y)+gravity.y);
      const double az=double(race.z)+gravity.z;
      //-Computes full-step corrector velocity while preserving velrhop[p].w.
      const float4 rvelrhopnew=make_float4(
          float(double(rvelrhoppre.x) + ax*dt),
          (simulate2d? 0.f: float(double(rvelrhoppre.y) + ay*dt)),
          float(double(rvelrhoppre.z) + az*dt),
          velrhop[p].w);
      //-Computes trapezoidal displacement over dt using dtm = 0.5*dt.
      const double dx=(double(rvelrhoppre.x)+double(rvelrhopnew.x))*dtm;
      const double dy=(simulate2d? 0.0: (double(rvelrhoppre.y)+double(rvelrhopnew.y))*dtm);
      const double dz=(double(rvelrhoppre.z)+double(rvelrhopnew.z))*dtm;
      velrhop[p]=rvelrhopnew;
      //-Updates global position, Dcell, Code, and inline PosCell for valid particles.
      const bool outrhop=CODE_IsOutRho(rcode);
      if(outrhop || CODE_IsNormal(rcode)){
        KerUpdatePos<false>(fs_posxypre[pt],fs_poszpre[pt],dx,dy,dz,outrhop,p,posxy,posz,dcell,code);
        if(CODE_IsNormal(code[p])){
          const double2 rxy=posxy[p];
          const double rdx=rxy.x-posmin.x;
          const double rdy=rxy.y-posmin.y;
          const double rdz=posz[p]-posmin.z;
          int cx=int(rdx/poscellsize); if(cx<0)cx=0; //-Clamps cell index to non-negative domain.
          int cy=int(rdy/poscellsize); if(cy<0)cy=0;
          int cz=int(rdz/poscellsize); if(cz<0)cz=0;
          poscell[p]=make_float4(
              float(rdx-(double(poscellsize)*cx)),
              float(rdy-(double(poscellsize)*cy)),
              float(rdz-(double(poscellsize)*cz)),
              __uint_as_float(PSCEL_Code(cx,cy,cz)));
        }
      }
    }
  }
}

//==============================================================================
/// Launches KerComputeStepFlexStrucSymplecticCorFast for CaseNflexstruc particles.
//==============================================================================
void ComputeStepFlexStrucSymplecticCorFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const double2* fs_posxypre,const double* fs_poszpre,const float4* fs_velrhoppre
    ,const float3* ace,double dtm,double dt,tfloat3 gravity,tdouble3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell){
  if(npfs){
    dim3 sgrid=GetSimpleGridSize(npfs,SPHBSIZE);
    KerComputeStepFlexStrucSymplecticCorFast <<<sgrid,SPHBSIZE>>> (npfs,simulate2d,flexstrucridp
        ,fs_posxypre,fs_poszpre,fs_velrhoppre,ace,dtm,dt,Float3(gravity),Double3(posmin),poscellsize
        ,posxy,posz,dcell,code,velrhop,poscell);
  }
}

//==============================================================================
/// Fused Semi-Implicit Euler + Pos/Dcell/Code + PosCell update for ONLY FlexStruc particles (used with Verlet).
/// Updates velrhop[p].xyz in-place while preserving velrhop[p].w (avoids SwapPtrPart boundary flip-flop).
//==============================================================================
__global__ void KerComputeStepFlexStrucSemiImplicitEulerFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const float3* ace,double dt,float3 gravity,double3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell)
{
  const unsigned pt=blockIdx.x*blockDim.x + threadIdx.x;
  if(pt<npfs){
    const unsigned p=flexstrucridp[pt];
    const typecode rcode=code[p];
    if(CODE_IsFlexStrucFlex(rcode)){
      const float4 rvelrhop=velrhop[p];
      const float3 race=ace[p];
      //-Computes total acceleration (zeroing Y in 2D).
      const double ax=double(race.x)+gravity.x;
      const double ay=(simulate2d? 0.0: double(race.y)+gravity.y);
      const double az=double(race.z)+gravity.z;
      //-Semi-implicit Euler: updates velocity first, then advances position with new velocity.
      const float vxnew=float(double(rvelrhop.x) + ax*dt);
      const float vynew=(simulate2d? 0.f: float(double(rvelrhop.y) + ay*dt));
      const float vznew=float(double(rvelrhop.z) + az*dt);
      velrhop[p]=make_float4(vxnew,vynew,vznew,rvelrhop.w);
      const double dx=double(vxnew)*dt;
      const double dy=(simulate2d? 0.0: double(vynew)*dt);
      const double dz=double(vznew)*dt;
      //-Updates global position, Dcell, Code, and inline PosCell for valid particles.
      const bool outrhop=CODE_IsOutRho(rcode);
      if(outrhop || CODE_IsNormal(rcode)){
        KerUpdatePos<false>(posxy[p],posz[p],dx,dy,dz,outrhop,p,posxy,posz,dcell,code);
        if(CODE_IsNormal(code[p])){
          const double2 rxy=posxy[p];
          const double rdx=rxy.x-posmin.x;
          const double rdy=rxy.y-posmin.y;
          const double rdz=posz[p]-posmin.z;
          int cx=int(rdx/poscellsize); if(cx<0)cx=0; //-Clamps cell index to non-negative domain.
          int cy=int(rdy/poscellsize); if(cy<0)cy=0;
          int cz=int(rdz/poscellsize); if(cz<0)cz=0;
          poscell[p]=make_float4(
              float(rdx-(double(poscellsize)*cx)),
              float(rdy-(double(poscellsize)*cy)),
              float(rdz-(double(poscellsize)*cz)),
              __uint_as_float(PSCEL_Code(cx,cy,cz)));
        }
      }
    }
  }
}

//==============================================================================
/// Launches KerComputeStepFlexStrucSemiImplicitEulerFast for CaseNflexstruc particles.
//==============================================================================
void ComputeStepFlexStrucSemiImplicitEulerFast(unsigned npfs,bool simulate2d,const unsigned* flexstrucridp
    ,const float3* ace,double dt,tfloat3 gravity,tdouble3 posmin,float poscellsize
    ,double2* posxy,double* posz,unsigned* dcell,typecode* code,float4* velrhop,float4* poscell){
  if(npfs){
    dim3 sgrid=GetSimpleGridSize(npfs,SPHBSIZE);
    KerComputeStepFlexStrucSemiImplicitEulerFast <<<sgrid,SPHBSIZE>>> (npfs,simulate2d,flexstrucridp
        ,ace,dt,Float3(gravity),Double3(posmin),poscellsize
        ,posxy,posz,dcell,code,velrhop,poscell);
  }
}
//<vs_staggerfsi_end>

}

