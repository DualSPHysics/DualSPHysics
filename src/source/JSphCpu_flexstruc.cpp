//HEAD_DSPH
/*
 <DUALSPHYSICS>  Copyright (c) 2025 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 

 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.
 School of Mechanical, Aerospace and Civil Engineering, University of Manchester, Manchester, U.K.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU Lesser General Public License 
 as published by the Free Software Foundation; either version 2.1 of the License, or (at your option) any later version.
 
 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License for more details. 

 You should have received a copy of the GNU Lesser General Public License along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

/// \file JSphCpu_flexstruc.cpp \brief Implements FlexStruc in the class \ref JSphCpu.

#include "JSphCpu.h"
#include "JCellSearch_inline.h"
#include "FunSphKernel.h"
#include "FunctionsMath.h"

#include <climits>
#include <numeric>

using namespace std;

//<vs_flexstruc_ini>
//##############################################################################
//# JSphCpu for FlexStruc
//##############################################################################
//==============================================================================
/// Finds the clamp particles and updates the code.
/// Encuentra las particulas de abrazadera y actualiza el codigo.
//==============================================================================
void JSphCpu::SetFlexStrucClampCodes(unsigned np,const tdouble3* pos
  ,const StFlexStrucData* flexstrucdata,typecode* code)const
{
  //-Starts execution using OpenMP.
  const int n=int(np);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(n>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<n;p++){
    const int p1=p;      //-Number of particle.
    const typecode codep1=code[p1];

    //-If potentially a clamp particle.
    if((CODE_IsFixed(codep1)||CODE_IsMoving(codep1))&&!CODE_IsFlexStrucAny(codep1)){

      //-Loads particle p1 data.
      const tdouble3 posp1=pos[p1];

      //-Loop through other boundary particles.
      for(int p2=0;p2<n;p2++){
        const typecode codep2=code[p2];
        if(CODE_IsFlexStrucFlex(codep2)){
          const unsigned nc=flexstrucdata[CODE_GetIbodyFlexStruc(codep2)].nc;
          const typecode* clampcode=flexstrucdata[CODE_GetIbodyFlexStruc(codep2)].clampcode;
          if(std::find(clampcode,clampcode+nc,codep1)!=clampcode+nc){
            const tdouble3 posp2=pos[p2];
            const float drx=float(posp1.x-posp2.x);
            const float dry=float(posp1.y-posp2.y);
            const float drz=float(posp1.z-posp2.z);
            const float rr2=drx*drx+dry*dry+drz*drz;
            if(rr2<=KernelSize2 && rr2>=ALMOSTZERO){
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
/// Counts the number of flexible structure particles (includes clamps).
/// Cuenta el numero de particulas de estructura flexible (incluye abrazaderas).
//==============================================================================
unsigned JSphCpu::CountFlexStrucParts(unsigned npb,const typecode* code)const{
  return(unsigned( count_if(code,code+npb,[](const typecode c){return CODE_IsFlexStrucAny(c);}) ));
}

//==============================================================================
/// Calculates indices to the main arrays for the flexible structure particles.
/// Calcula los indices de las matrices principales para las particulas de estructura flexible.
//==============================================================================
void JSphCpu::CalcFlexStrucRidp(unsigned npb,const typecode* code,unsigned* flexstrucridp)const{
  vector<unsigned> idx(npb);
  iota(idx.begin(),idx.end(),0);
  copy_if(idx.begin(),idx.end(),flexstrucridp,[code](unsigned i){return CODE_IsFlexStrucAny(code[i]);});
}

//==============================================================================
/// Gathers values from a main array into the smaller flexible structure array.
/// Reune valores de una matriz principal en la matriz de estructura flexible mas reducida.
//==============================================================================
void JSphCpu::GatherToFlexStrucArray(unsigned npfs,const unsigned* flexstrucridp,const tdouble3* fullarray,tdouble3* flexstrucarray)const{
  //-Starts execution using OpenMP.
  const int n=int(npfs);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(n>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<n;p++)flexstrucarray[p]=fullarray[flexstrucridp[p]];
}

//==============================================================================
/// Gathers values from a main array into the smaller flexible structure array.
/// Reune valores de una matriz principal en la matriz de estructura flexible mas reducida.
//==============================================================================
void JSphCpu::GatherToFlexStrucArray(unsigned npfs,const unsigned* flexstrucridp,const tfloat3* fullarray,tfloat3* flexstrucarray)const{
  //-Starts execution using OpenMP.
  const int n=int(npfs);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(n>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<n;p++)flexstrucarray[p]=fullarray[flexstrucridp[p]];
}

//==============================================================================
/// Counts the total number of flexible structure pairs (neighbours).
/// Cuenta el numero total de pares de estructuras flexibles (vecinos).
//==============================================================================
unsigned JSphCpu::CountFlexStrucPairs(unsigned np,const tdouble3* pos0,unsigned* numpairs)const{
  //-Starts execution using OpenMP.
  const int n=int(np);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(n>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<n;p++){
    const int pfs1=p;      //-Number of particle.
    unsigned numpairsp1=0;

    //-Loads particle p1 data.
    const tdouble3 pos0p1=pos0[pfs1];

    //-Loop through other flexible structure particles.
    for(int pfs2=0;pfs2<n;pfs2++){
      const tdouble3 pos0p2=pos0[pfs2];
      const float drx0=float(pos0p1.x-pos0p2.x);
      const float dry0=float(pos0p1.y-pos0p2.y);
      const float drz0=float(pos0p1.z-pos0p2.z);
      const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
      if(rr20<=KernelSize2&&rr20>=ALMOSTZERO)numpairsp1++;
    }
    numpairs[pfs1]=numpairsp1;
  }
  return accumulate(numpairs,numpairs+n,0);
}

//==============================================================================
/// Sets the indices for each flexible structure pair.
/// Establece los indices para cada par de estructuras flexibles.
//==============================================================================
void JSphCpu::SetFlexStrucPairs(unsigned np,const tdouble3* pos0,unsigned** pairidx)const{
  //-Starts execution using OpenMP.
  const int n=int(np);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(n>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<n;p++){
    const int pfs1=p;      //-Number of particle.
    unsigned idx=0;

    //-Loads particle p1 data.
    const tdouble3 pos0p1=pos0[pfs1];

    //-Loop through other flexible structure particles.
    for(int pfs2=0;pfs2<n;pfs2++){
      const tdouble3 pos0p2=pos0[pfs2];
      const float drx0=float(pos0p1.x-pos0p2.x);
      const float dry0=float(pos0p1.y-pos0p2.y);
      const float drz0=float(pos0p1.z-pos0p2.z);
      const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
      if(rr20<=KernelSize2&&rr20>=ALMOSTZERO)pairidx[pfs1][idx++]=pfs2;
    }
  }
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> void JSphCpu::CalcFlexStrucKerCorr(unsigned np,const typecode* code,const StFlexStrucData* flexstrucdata
        ,const unsigned* flexstrucridp,const tdouble3* pos0,const unsigned* numpairs,const unsigned* const* pairidx
        ,tmatrix3f* kercorr)const
{
  //-Starts execution using OpenMP.
  const int n=int(np);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(n>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<n;p++){
    const unsigned pfs1=p;      //-Number of particle.

    //-Get number of pairs for this particle.
    const unsigned numpairsp1=numpairs[pfs1];

    //-If this particle has pairs.
    if(numpairsp1){
      tmatrix3f kercorrp1={0};

      //-Obtains basic data of particle p1.
      const float vol0p1=flexstrucdata[CODE_GetIbodyFlexStruc(code[flexstrucridp[pfs1]])].vol0;
      const tdouble3 pos0p1=pos0[pfs1];

      //-Calculate kernel correction matrix.
      for(unsigned pair=0;pair<numpairsp1;pair++){
        const unsigned pfs2=pairidx[pfs1][pair];
        const tdouble3 pos0p2=pos0[pfs2];
        const float drx0=float(pos0p1.x-pos0p2.x);
        const float dry0=float(pos0p1.y-pos0p2.y);
        const float drz0=float(pos0p1.z-pos0p2.z);
        const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
        //-Computes kernel.
        const float fac0=fsph::GetKernel_Fac<tker>(CSP,rr20);
        const float frx0=fac0*drx0,fry0=fac0*dry0,frz0=fac0*drz0; //-Gradients.
        kercorrp1.a11-=vol0p1*drx0*frx0; kercorrp1.a12-=vol0p1*drx0*fry0; kercorrp1.a13-=vol0p1*drx0*frz0;
        kercorrp1.a21-=vol0p1*dry0*frx0; kercorrp1.a22-=vol0p1*dry0*fry0; kercorrp1.a23-=vol0p1*dry0*frz0;
        kercorrp1.a31-=vol0p1*drz0*frx0; kercorrp1.a32-=vol0p1*drz0*fry0; kercorrp1.a33-=vol0p1*drz0*frz0;
      }
      if(simulate2d){
        kercorrp1.a12=kercorrp1.a21=kercorrp1.a23=kercorrp1.a32=0.0;
        kercorrp1.a22=1.0;
      }
      kercorr[pfs1]=fmath::InverseMatrix3x3(kercorrp1);
    }
  }
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> void JSphCpu::CalcFlexStrucKerCorrT()const{
  if(CaseNflexstruc){
    CalcFlexStrucKerCorr<tker,simulate2d>
      (CaseNflexstruc,Code_c->cptr(),FlexStrucDatac,FlexStrucRidpc,Pos0c,NumPairsc,PairIdxc,KerCorrc);
  }
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker> void JSphCpu::CalcFlexStrucKerCorr_ct0()const{
  if(Simulate2D)CalcFlexStrucKerCorrT<tker,true> ();
  else          CalcFlexStrucKerCorrT<tker,false>();
}

//==============================================================================
/// Calculates the kernel correction matrix for each flexible structure particle.
/// Calcula la matriz de correccion del kernel para cada particula de estructura flexible.
//==============================================================================
void JSphCpu::CalcFlexStrucKerCorr()const{
  if(TKernel==KERNEL_Wendland)  CalcFlexStrucKerCorr_ct0<KERNEL_Wendland>();
  else if(TKernel==KERNEL_Cubic)CalcFlexStrucKerCorr_ct0<KERNEL_Cubic>   ();
}

//==============================================================================
/// Calculates the deformation gradient matrix for each flexible structure particle.
/// Calcula la matriz de gradiente de deformacion para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> void JSphCpu::CalcFlexStrucDefGrad(unsigned np,const tdouble3* pos,const typecode* code
    ,const StFlexStrucData* flexstrucdata,const unsigned* flexstrucridp
    ,const tdouble3* pos0,const unsigned* numpairs,const unsigned* const* pairidx,const tmatrix3f* kercorr
    ,tmatrix3f* defgrad)const
{
  //-Starts execution using OpenMP.
  const int n=int(np);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (guided)
  #endif
  for(int p=0;p<n;p++){
    const int pfs1=p;      //-Number of particle.

    //-Get number of pairs for this particle.
    const unsigned numpairsp1=numpairs[pfs1];

    //-If this particle has pairs.
    if(numpairsp1){
      tmatrix3f defgradp1={0};

      //-Obtains basic data of particle p1.
      const unsigned p1=flexstrucridp[pfs1];
      const float vol0p1=flexstrucdata[CODE_GetIbodyFlexStruc(code[p1])].vol0;
      const tdouble3 posp1=pos[p1];
      const tdouble3 pos0p1=pos0[pfs1];
      const tmatrix3f kercorrp1=kercorr[pfs1];

      //-Calculate deformation gradient.
      for(unsigned pair=0;pair<numpairsp1;pair++){
        const unsigned pfs2=pairidx[pfs1][pair];
        const unsigned p2=flexstrucridp[pfs2];
        const tdouble3 posp2=pos[p2];
        const tdouble3 pos0p2=pos0[pfs2];
        const float drx=float(posp1.x-posp2.x);
        const float dry=float(posp1.y-posp2.y);
        const float drz=float(posp1.z-posp2.z);
        const float drx0=float(pos0p1.x-pos0p2.x);
        const float dry0=float(pos0p1.y-pos0p2.y);
        const float drz0=float(pos0p1.z-pos0p2.z);
        const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
        const float fac0=fsph::GetKernel_Fac<tker>(CSP,rr20);
        const float frx0=fac0*drx0,fry0=fac0*dry0,frz0=fac0*drz0; //-Gradients.
        defgradp1.a11-=vol0p1*drx*frx0; defgradp1.a12-=vol0p1*drx*fry0; defgradp1.a13-=vol0p1*drx*frz0;
        defgradp1.a21-=vol0p1*dry*frx0; defgradp1.a22-=vol0p1*dry*fry0; defgradp1.a23-=vol0p1*dry*frz0;
        defgradp1.a31-=vol0p1*drz*frx0; defgradp1.a32-=vol0p1*drz*fry0; defgradp1.a33-=vol0p1*drz*frz0;
      }
      if(simulate2d){
        defgradp1.a12=defgradp1.a21=defgradp1.a23=defgradp1.a32=0.0;
        defgradp1.a22=1.0;
      }
      defgrad[pfs1]=fmath::MulMatrix3x3(defgradp1,kercorrp1);
    }
  }
}

//==============================================================================
/// Calculates the deformation gradient matrix for each flexible structure particle.
/// Calcula la matriz de gradiente de deformacion para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker,bool simulate2d> void JSphCpu::CalcFlexStrucDefGradT()const{
  if(CaseNflexstruc){
    CalcFlexStrucDefGrad<tker,simulate2d>
      (CaseNflexstruc,Pos_c->cptr(),Code_c->cptr(),FlexStrucDatac,FlexStrucRidpc,Pos0c,NumPairsc,PairIdxc,KerCorrc,DefGradc);
  }
}

//==============================================================================
/// Calculates the deformation gradient matrix for each flexible structure particle.
/// Calcula la matriz de gradiente de deformacion para cada particula de estructura flexible.
//==============================================================================
template<TpKernel tker> void JSphCpu::CalcFlexStrucDefGrad_ct0()const{
  if(Simulate2D)CalcFlexStrucDefGradT<tker,true> ();
  else          CalcFlexStrucDefGradT<tker,false>();
}

//==============================================================================
/// Calculates the surface normal for each flexible structure particle.
/// Calcula la superficie normal para cada particula de estructura flexible.
//==============================================================================
void JSphCpu::CalcFlexStrucNormals()const
{
  const int nflex=int(CaseNflexstruc);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(nflex>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<nflex;p++){
    const tfloat3 boundnor0=BoundNor0c[p];
    if(boundnor0.x!=0 || boundnor0.y!=0 || boundnor0.z!=0){
      const tmatrix3f rot=fmath::InverseMatrix3x3(fmath::TrasMatrix3x3(DefGradc[p]));
      tfloat3 boundnornew;
      boundnornew.x=rot.a11*boundnor0.x+rot.a12*boundnor0.y+rot.a13*boundnor0.z;
      boundnornew.y=rot.a21*boundnor0.x+rot.a22*boundnor0.y+rot.a23*boundnor0.z;
      boundnornew.z=rot.a31*boundnor0.x+rot.a32*boundnor0.y+rot.a33*boundnor0.z;
      const float mag0=sqrt(boundnor0.x*boundnor0.x+boundnor0.y*boundnor0.y+boundnor0.z*boundnor0.z);
      const float magnew=sqrt(boundnornew.x*boundnornew.x+boundnornew.y*boundnornew.y+boundnornew.z*boundnornew.z);
      boundnornew.x*=mag0/magnew; boundnornew.y*=mag0/magnew; boundnornew.z*=mag0/magnew;
      BoundNor_c->ptr()[FlexStrucRidpc[p]]=boundnornew;
    }
  }
}

//==============================================================================
/// Updates the geometric information for each flexible structure particle.
/// Actualiza la informacion geometrica de cada particula de estructura flexible.
//==============================================================================
void JSphCpu::UpdateFlexStrucGeometry()const{
  if(TKernel==KERNEL_Wendland)  CalcFlexStrucDefGrad_ct0<KERNEL_Wendland>();
  else if(TKernel==KERNEL_Cubic)CalcFlexStrucDefGrad_ct0<KERNEL_Cubic>   ();
  if(CaseNflexstruc && SlipModes>=BSLIP_TanVel0)CalcFlexStrucNormals();
}

//==============================================================================
/// Calculates the PK1 stress matrix for each flexible structure particle.
/// Calcula la matriz de tension PK1 para cada particula de estructura flexible.
//==============================================================================
inline tmatrix3f JSphCpu::CalcFlexStrucPK1Stress(const tmatrix3f& defgrad,const tmatrix6f& cmat)const{
  //-Calculate Green-Lagrange strain from deformation gradient.
  tmatrix3f gl=fmath::MulMatrix3x3(fmath::TrasMatrix3x3(defgrad),defgrad);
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
  return fmath::MulMatrix3x3(defgrad,pk2);
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker,TpVisco tvisco,TpMdbc2Mode tmdbc2x>
  void JSphCpu::InteractionForcesFlexStruc(unsigned np,float visco
  ,StDivDataCpu divdata,const unsigned* dcell
  ,const tdouble3* pos,const tfloat4* velrhop,const float* press,const typecode* code
  ,const byte* boundmodx,const tfloat3* tangenvel
  ,const StFlexStrucData* flexstrucdata,const unsigned* flexstrucridp
  ,const tdouble3* pos0,const unsigned* numpairs,const unsigned* const* pairidx
  ,const tmatrix3f* kercorr,const tmatrix3f* defgrad
  ,float& flexstrucdt,tfloat3* ace)const
{
  //-Initialise flexstructh to calculate max flexstrucdt.
  float flexstructh[OMP_MAXTHREADS*OMP_STRIDE];
  for(int th=0;th<OmpThreads;th++)flexstructh[th*OMP_STRIDE]=0;
  //-Starts execution using OpenMP.
  const int n=int(np);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (guided)
  #endif
  for(int p=0;p<n;p++){
    const int pfs1=p;      //-Number of particle.
    const unsigned p1=flexstrucridp[pfs1];

    //-Get codep1.
    const typecode codep1=code[p1];
    if(CODE_IsFlexStrucFlex(codep1)){
      tfloat3 acep1=TFloat3(0);

      //-Obtains basic data of particle p1.
      const tdouble3 posp1=pos[p1];
      tfloat4 velrhop1=velrhop[p1];
      const float pressp1=press[p1];
      const tdouble3 pos0p1=pos0[pfs1];
      const tmatrix3f kercorrp1=kercorr[pfs1];
      const tmatrix3f defgradp1=defgrad[pfs1];

      //-Obtains flexible structure data.
      const float vol0p1=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].vol0;
      const float rho0p1=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].rho0;
      const float youngmod=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].youngmod;
      const float poissratio=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].poissratio;
      const float hgfactor=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].hgfactor;
      const tmatrix6f cmat=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].cmat;
      const bool  rsterm=flexstrucdata[CODE_GetIbodyFlexStruc(codep1)].rsterm;//<vs_rs>
      const tmatrix3f pk1p1=CalcFlexStrucPK1Stress(defgradp1,cmat);
      const tmatrix3f pk1kercorrp1=fmath::MulMatrix3x3(pk1p1,kercorrp1);

      //-Get current mass of flexible structure particle.
      const float mass0p1=vol0p1*rho0p1;
      const float rhop1=rho0p1/fmath::Determinant3x3(defgradp1);

      //-Calculate structural speed of sound.
      const float csp1=float( sqrt(youngmod*(1.0-poissratio)/(rhop1*(1.0+poissratio)*(1.0-2.0*poissratio))) );

      //-Modify values if using mDBC.
      float massp2=MassFluid;
      if(tmdbc2x==MDBC2_NoSlipOrFree){
        if(BCM_IsMassOff(boundmodx[p1]))massp2=0;
        const tfloat3 tangentvelp1=tangenvel[p1];
        velrhop1.x=tangentvelp1.x;
        velrhop1.y=tangentvelp1.y;
        velrhop1.z=tangentvelp1.z;
      }

      //-Obtains neighborhood search limits.
      const StNgSearch ngs=nsearch::Init(dcell[p1],false,divdata);

      //-Flexible structure-Fluid interaction.
      for(int z=ngs.zini;z<ngs.zfin;z++){
        for(int y=ngs.yini;y<ngs.yfin;y++){
          const tuint2 pif=nsearch::ParticleRange(y,z,ngs,divdata);
          for(unsigned p2=pif.x;p2<pif.y;p2++){
            if(CODE_IsFluid(code[p2])){
              const tdouble3 posp2=pos[p2];
              const float drx=float(posp1.x-posp2.x);
              const float dry=float(posp1.y-posp2.y);
              const float drz=float(posp1.z-posp2.z);
              const float rr2=drx*drx+dry*dry+drz*drz;
              if(rr2<=KernelSize2&&rr2>=ALMOSTZERO){
                //-Computes kernel.
                const float fac=fsph::GetKernel_Fac<tker>(CSP,rr2);
                const float frx=fac*drx,fry=fac*dry,frz=fac*drz; //-Gradients.
                //-Obtains velocity of particle p2 and compute difference.
                const tfloat4 velrhop2=velrhop[p2];
                const float dvx=velrhop1.x-velrhop2.x,dvy=velrhop1.y-velrhop2.y,dvz=velrhop1.z-velrhop2.z;
                //-Pressure derivative (Momentum equation).
                const float pressp2=press[p2];
                const float prs=(pressp1+pressp2)/(velrhop1.w*velrhop2.w)+(tker==KERNEL_Cubic?fsph::GetKernelCubic_Tensil(CSP,rr2,velrhop1.w,pressp1,velrhop2.w,pressp2):0);
                const float p_vpm=-prs*massp2*(MassFluid/mass0p1);
                acep1.x+=p_vpm*frx; acep1.y+=p_vpm*fry; acep1.z+=p_vpm*frz;
                //-Artificial viscosity.
                if(tvisco==VISCO_Artificial){
                  const float dot=drx*dvx+dry*dvy+drz*dvz;
                  if(dot<0){
                    const float dot_rr2=dot/(rr2+Eta2);
                    const float amubar=KernelH*dot_rr2;
                    const float robar=(velrhop1.w+velrhop2.w)*0.5f;
                    const float pi_visc=(float)(-visco*Cs0*amubar/robar)*massp2*(MassFluid/mass0p1);
                    acep1.x-=pi_visc*frx; acep1.y-=pi_visc*fry; acep1.z-=pi_visc*frz;
                  }
                }
                  //-Laminar viscosity.
                else{
                  const float robar2=(velrhop1.w+velrhop2.w);
                  const float temp=4.f*visco/((rr2+Eta2)*robar2);
                  const float vtemp=massp2*temp*(drx*frx+dry*fry+drz*frz)*(MassFluid/mass0p1);
                  acep1.x+=vtemp*dvx; acep1.y+=vtemp*dvy; acep1.z+=vtemp*dvz;
                }
              }
            }
          }
        }
      }

      //-Loop through pairs and calculate forces.
      for(unsigned pair=0;pair<numpairs[pfs1];pair++){
        const unsigned pfs2=pairidx[pfs1][pair];
        const tdouble3 pos0p2=pos0[pfs2];
        const float drx0=float(pos0p1.x-pos0p2.x);
        const float dry0=float(pos0p1.y-pos0p2.y);
        const float drz0=float(pos0p1.z-pos0p2.z);
        const float rr20=drx0*drx0+dry0*dry0+drz0*drz0;
        const float fac0=fsph::GetKernel_Fac<tker>(CSP,rr20);
        const float frx0=fac0*drx0,fry0=fac0*dry0,frz0=fac0*drz0; //-Gradients.
        //-Acceleration due to structure.
        const tmatrix3f defgradp2=defgrad[pfs2];
        const tmatrix3f pk1p2=CalcFlexStrucPK1Stress(defgradp2,cmat);
        const tmatrix3f kercorrp2=kercorr[pfs2];
        const tmatrix3f pk1kercorrp2=fmath::MulMatrix3x3(pk1p2,kercorrp2);
        tmatrix3f pk1kercorrp1p2;
        pk1kercorrp1p2.a11=pk1kercorrp1.a11+pk1kercorrp2.a11; pk1kercorrp1p2.a12=pk1kercorrp1.a12+pk1kercorrp2.a12; pk1kercorrp1p2.a13=pk1kercorrp1.a13+pk1kercorrp2.a13;
        pk1kercorrp1p2.a21=pk1kercorrp1.a21+pk1kercorrp2.a21; pk1kercorrp1p2.a22=pk1kercorrp1.a22+pk1kercorrp2.a22; pk1kercorrp1p2.a23=pk1kercorrp1.a23+pk1kercorrp2.a23;
        pk1kercorrp1p2.a31=pk1kercorrp1.a31+pk1kercorrp2.a31; pk1kercorrp1p2.a32=pk1kercorrp1.a32+pk1kercorrp2.a32; pk1kercorrp1p2.a33=pk1kercorrp1.a33+pk1kercorrp2.a33;
        tfloat3 pk1kercorrdw;
        pk1kercorrdw.x=pk1kercorrp1p2.a11*frx0+pk1kercorrp1p2.a12*fry0+pk1kercorrp1p2.a13*frz0;
        pk1kercorrdw.y=pk1kercorrp1p2.a21*frx0+pk1kercorrp1p2.a22*fry0+pk1kercorrp1p2.a23*frz0;
        pk1kercorrdw.z=pk1kercorrp1p2.a31*frx0+pk1kercorrp1p2.a32*fry0+pk1kercorrp1p2.a33*frz0;
        acep1.x+=pk1kercorrdw.x*vol0p1/rho0p1; acep1.y+=pk1kercorrdw.y*vol0p1/rho0p1; acep1.z+=pk1kercorrdw.z*vol0p1/rho0p1;
        //-Hourglass correction.
        if(hgfactor){
          const unsigned p2=flexstrucridp[pfs2];
          const tdouble3 posp2=pos[p2];
          const float drx=float(posp1.x-posp2.x);
          const float dry=float(posp1.y-posp2.y);
          const float drz=float(posp1.z-posp2.z);
          const float rr2=drx*drx+dry*dry+drz*drz;
          const float wab=fsph::GetKernel_Wab<tker>(CSP,rr2);
          const float xijbarx=defgradp1.a11*drx0+defgradp1.a12*dry0+defgradp1.a13*drz0;
          const float xijbary=defgradp1.a21*drx0+defgradp1.a22*dry0+defgradp1.a23*drz0;
          const float xijbarz=defgradp1.a31*drx0+defgradp1.a32*dry0+defgradp1.a33*drz0;
          const float xjibarx=-(defgradp2.a11*drx0+defgradp2.a12*dry0+defgradp2.a13*drz0);
          const float xjibary=-(defgradp2.a21*drx0+defgradp2.a22*dry0+defgradp2.a23*drz0);
          const float xjibarz=-(defgradp2.a31*drx0+defgradp2.a32*dry0+defgradp2.a33*drz0);
          const tfloat3 epsij=TFloat3(drx-xijbarx,dry-xijbary,drz-xijbarz);
          const tfloat3 epsji=TFloat3(-drx-xjibarx,-dry-xjibary,-drz-xjibarz);
          const float rr=sqrt(rr2);
          const float deltaij=(epsij.x*drx+epsij.y*dry+epsij.z*drz)/rr;
          const float deltaji=-(epsji.x*drx+epsji.y*dry+epsji.z*drz)/rr;
          const float mulfac=(hgfactor*vol0p1*vol0p1*wab*youngmod/(rr20*rr*mass0p1)*0.5f*(deltaij+deltaji));
          acep1.x-=mulfac*drx; acep1.y-=mulfac*dry; acep1.z-=mulfac*drz;
        }
        //-<vs_rs_ini>
        //-Riemann stabilisation term.
        if(rsterm){
          const unsigned p2=flexstrucridp[pfs2];
          const tdouble3 posp2=pos[p2];
          const float dvx=velrhop1.x-velrhop[p2].x,dvy=velrhop1.y-velrhop[p2].y,dvz=velrhop1.z-velrhop[p2].z;
          const float drx=float(posp1.x-posp2.x);
          const float dry=float(posp1.y-posp2.y);
          const float drz=float(posp1.z-posp2.z);
          const float rr2=drx*drx+dry*dry+drz*drz;
          const float rr=sqrt(rr2);
          const float wab=fsph::GetKernel_Wab<tker>(CSP,rr2);
          const tfloat3 eij=TFloat3(-drx,-dry,-drz)/rr;
          const float ul=velrhop1.x*eij.x+velrhop1.y*eij.y+velrhop1.z*eij.z,ur=velrhop[p2].x*eij.x+velrhop[p2].y*eij.y+velrhop[p2].z*eij.z;
          const float beta=ul==ur?0:max(0,(ul-ur)/fabs(ul-ur));
          const float cs0p1=float(sqrt(youngmod*(1.0-poissratio)/(rho0p1*(1.0+poissratio)*(1.0-2.0*poissratio))));
          const float gammaij=beta*cs0p1/velrhop1.w*(velrhop1.w+velrhop[p2].w)/2.0f*(dvx*drx+dvy*dry+dvz*drz)/sqrt(rr2);
          const float J=fmath::Determinant3x3(defgradp1);
          const tmatrix3f invtransF=fmath::TrasMatrix3x3(fmath::InverseMatrix3x3(defgradp1));
          const tmatrix3f pij=invtransF*(J*gammaij);
          acep1.x+=(pij.a11*frx0+pij.a12*fry0+pij.a13*frz0)*vol0p1;
          acep1.y+=(pij.a21*frx0+pij.a22*fry0+pij.a23*frz0)*vol0p1;
          acep1.z+=(pij.a31*frx0+pij.a32*fry0+pij.a33*frz0)*vol0p1;
        }//-<vs_rs_end>
      }

      //-Store results.
      if(acep1.x||acep1.y||acep1.z||csp1){
        ace[p1]=ace[p1]+acep1;
        const int th=omp_get_thread_num();
        if(csp1>flexstructh[th*OMP_STRIDE])flexstructh[th*OMP_STRIDE]=csp1;
      }
    }
  }
  //-Keep max value in flexstrucdt.
  for(int th=0;th<OmpThreads;th++)if(flexstrucdt<flexstructh[th*OMP_STRIDE])
    flexstrucdt=flexstructh[th*OMP_STRIDE];
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker,TpVisco tvisco,TpMdbc2Mode tmdbc2> 
 void JSphCpu::Interaction_ForcesFlexStrucT(float& flexstrucdtmax)const
 {
  if(CaseNflexstruc){
    InteractionForcesFlexStruc<tker,tvisco,tmdbc2>
      (CaseNflexstruc,Visco*ViscoBoundFactor,DivData,Dcell_c->cptr()
      ,Pos_c->cptr(),Velrho_c->cptr(),Press_c->cptr(),Code_c->cptr()
      ,AC_CPTR(BoundModx_c),AC_CPTR(TangenVel_c),FlexStrucDatac,FlexStrucRidpc
      ,Pos0c,NumPairsc,PairIdxc,KerCorrc,DefGradc,flexstrucdtmax,Ace_c->ptr());
  }
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker,TpVisco tvisco> 
  void JSphCpu::Interaction_ForcesFlexStruc_ct1(float& flexstrucdtmax)const
{
  const TpMdbc2Mode tmdbc2=(SlipModes>=BSLIP_NoSlip? MDBC2_NoSlipOrFree: MDBC2_None);
  if(tmdbc2==MDBC2_NoSlipOrFree)Interaction_ForcesFlexStrucT<tker,tvisco,MDBC2_NoSlipOrFree>(flexstrucdtmax);
  else                          Interaction_ForcesFlexStrucT<tker,tvisco,MDBC2_None        >(flexstrucdtmax);
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
template<TpKernel tker> void JSphCpu::Interaction_ForcesFlexStruc_ct0(float& flexstrucdtmax)const{
       if(TVisco==VISCO_Artificial)Interaction_ForcesFlexStruc_ct1<tker,VISCO_Artificial>(flexstrucdtmax);
  else if(TVisco==VISCO_Laminar   )Interaction_ForcesFlexStruc_ct1<tker,VISCO_Laminar   >(flexstrucdtmax);
  else if(TVisco==VISCO_LaminarSPS)Interaction_ForcesFlexStruc_ct1<tker,VISCO_LaminarSPS>(flexstrucdtmax);
}

//==============================================================================
/// Interaction forces for the flexible structure particles.
/// Fuerzas de interaccion para las particulas de estructura flexible.
//==============================================================================
void JSphCpu::Interaction_ForcesFlexStruc(float& flexstrucdtmax)const{
  if(TKernel==KERNEL_Wendland)  Interaction_ForcesFlexStruc_ct0<KERNEL_Wendland>(flexstrucdtmax);
  else if(TKernel==KERNEL_Cubic)Interaction_ForcesFlexStruc_ct0<KERNEL_Cubic>   (flexstrucdtmax);
}

//==============================================================================
/// Copy motion velocity of flexible structure particles.
/// Copie la velocidad de movimiento de particulas de estructura flexible.
//==============================================================================
void JSphCpu::CopyMotionVelFlexStruc(tfloat4* velrhop)const
{
  const int nflex=int(CaseNflexstruc);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(nflex>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<nflex;p++){
    const unsigned p1=FlexStrucRidpc[p]; //-Number of particle.
    if(CODE_IsFlexStrucFlex(Code_c->cptr()[p1])){
      const tfloat3 mvel=MotionVel_c->cptr()[p1];
      velrhop[p1]=TFloat4(mvel.x,mvel.y,mvel.z,velrhop[p1].w);
    }
  }
}

//==============================================================================
/// Checks if any issues with FlexStruc particle update.
/// Comprueba si hay algun problema con la actualizacion de particulas FlexStruc.
//==============================================================================
bool JSphCpu::FlexStrucStepIsValid(unsigned npb,const typecode* code)const{
  return !any_of(code,code+npb,[] (const typecode& code) { return CODE_IsFlexStrucAny(code) && !CODE_IsNotOut(code); });
}

//==============================================================================
/// Updates position and velocity using semi-implicit Euler scheme (used with Verlet scheme).
/// Actualiza la posicion y la velocidad usando el esquema de Euler semiimplicito (usado con el esquema de Verlet).
//==============================================================================
void JSphCpu::ComputeSemiImplicitEulerFlexStruc(double dt,tdouble3* pos,unsigned* dcell,typecode* code)const
{
  const tdouble3 gravity=ToTDouble3(Gravity);
  const int nflex=int(CaseNflexstruc);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(nflex>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<nflex;p++){
    const unsigned p1=FlexStrucRidpc[p]; //-Number of particle.
    if(CODE_IsFlexStrucFlex(code[p1])){
      const tfloat4 rvelrhop=Velrho_c->cptr()[p1];
      const tfloat3 race=Ace_c->cptr()[p1];
      const double acegrx=double(race.x)+gravity.x;
      const double acegry=double(race.y)+gravity.y;
      const double acegrz=double(race.z)+gravity.z;
      const tfloat4 rvelrhopnew=TFloat4(
          float(double(rvelrhop.x) + acegrx*dt),
          float(double(rvelrhop.y) + acegry*dt),
          float(double(rvelrhop.z) + acegrz*dt),
          VelrhoM1_c->cptr()[p1].w);
      //-Calculate displacement. | Calcula desplazamiento.
      const double dx=double(rvelrhopnew.x)*dt;
      const double dy=double(rvelrhopnew.y)*dt;
      const double dz=double(rvelrhopnew.z)*dt;
      bool outrhop=(rvelrhopnew.w<RhopOutMin || rvelrhopnew.w>RhopOutMax);
      //-Update particle data.
      UpdatePos(pos[p1],dx,dy,dz,outrhop,p1,pos,dcell,code);
      VelrhoM1_c->ptr()[p1]=rvelrhopnew;
    }
  }
}

//==============================================================================
/// Updates position and velocity using symplectic predictor scheme.
/// Actualiza la posicion y la velocidad utilizando un esquema predictor simplectico.
//==============================================================================
void JSphCpu::ComputeSymplecticPreFlexStruc(double dtm,tdouble3* pos,unsigned* dcell,typecode* code)const
{
  const tdouble3 gravity=ToTDouble3(Gravity);
  const int nflex=int(CaseNflexstruc);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(nflex>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<nflex;p++){
    const unsigned p1=FlexStrucRidpc[p]; //-Number of particle.
    if(CODE_IsFlexStrucFlex(code[p1])){
      const tfloat4 rvelrhoppre=VelrhoPre_c->cptr()[p1];
      const tfloat3 race=Ace_c->cptr()[p1];
      //-Calculate displacement. | Calcula desplazamiento.
      double dx=double(rvelrhoppre.x)*dtm;
      double dy=double(rvelrhoppre.y)*dtm;
      double dz=double(rvelrhoppre.z)*dtm;
      //-Calculate velocity & density. | Calcula velocidad y densidad.
      const tfloat4 rvelrhopnew=TFloat4(
          float(double(rvelrhoppre.x) + (double(race.x)+gravity.x) * dtm),
          float(double(rvelrhoppre.y) + (double(race.y)+gravity.y) * dtm),
          float(double(rvelrhoppre.z) + (double(race.z)+gravity.z) * dtm),
          Velrho_c->cptr()[p1].w);
      bool outrhop=(rvelrhopnew.w<RhopOutMin || rvelrhopnew.w>RhopOutMax);
      if(outrhop && CODE_IsNormal(code[p1]))code[p1]=CODE_SetOutRho(code[p1]); //-Only brands as excluded normal particles (not periodic). | Solo marca como excluidas las normales (no periodicas).
      //-Update particle data.
      Velrho_c->ptr()[p1]=rvelrhopnew;
      outrhop=CODE_IsOutRho(code[p1]);
      const bool flexstruc=CODE_IsFlexStrucFlex(code[p1]);
      const bool normal=(outrhop || CODE_IsNormal(code[p1]));
      if(normal && flexstruc)UpdatePos(PosPre_c->cptr()[p1],dx,dy,dz,outrhop,p1,pos,dcell,code);
    }
  }
}

//==============================================================================
/// Updates position and velocity using symplectic corrector scheme.
/// Actualiza la posicion y la velocidad utilizando un esquema corrector simplectico.
//==============================================================================
void JSphCpu::ComputeSymplecticCorrFlexStruc(double dtm,double dt,tdouble3* pos,unsigned* dcell,typecode* code)const
{
  const tdouble3 gravity=ToTDouble3(Gravity);
  const int nflex=int(CaseNflexstruc);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(nflex>OMP_LIMIT_COMPUTESTEP)
  #endif
  for(int p=0;p<nflex;p++){
    const unsigned p1=FlexStrucRidpc[p]; //-Number of particle.
    if(CODE_IsFlexStrucFlex(code[p1])){
      const tfloat4 rvelrhoppre=VelrhoPre_c->cptr()[p1];
      const tfloat3 race=Ace_c->cptr()[p1];
      //-Calculate velocity. | Calcula velocidad.
      const tfloat4 rvelrhopnew=TFloat4(
          float(double(rvelrhoppre.x) + (double(race.x)+gravity.x) * dt),
          float(double(rvelrhoppre.y) + (double(race.y)+gravity.y) * dt),
          float(double(rvelrhoppre.z) + (double(race.z)+gravity.z) * dt),
          Velrho_c->cptr()[p1].w);
      //-Calculate displacement. | Calcula desplazamiento.
      double dx=(double(rvelrhoppre.x)+double(rvelrhopnew.x)) * dtm;
      double dy=(double(rvelrhoppre.y)+double(rvelrhopnew.y)) * dtm;
      double dz=(double(rvelrhoppre.z)+double(rvelrhopnew.z)) * dtm;
      bool outrhop=(rvelrhopnew.w<RhopOutMin || rvelrhopnew.w>RhopOutMax);
      if(outrhop && CODE_IsNormal(code[p1]))code[p1]=CODE_SetOutRho(code[p1]); //-Only brands as excluded normal particles (not periodic). | Solo marca como excluidas las normales (no periodicas).
      //-Update particle data.
      Velrho_c->ptr()[p1]=rvelrhopnew;
      outrhop=CODE_IsOutRho(code[p1]);
      const bool flexstruc=CODE_IsFlexStrucFlex(code[p1]);
      const bool normal=(outrhop || CODE_IsNormal(code[p1]));
      if(normal && flexstruc)UpdatePos(PosPre_c->cptr()[p1],dx,dy,dz,outrhop,p1,pos,dcell,code);
    }
  }
}
//<vs_flexstruc_end>

