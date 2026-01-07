/*
 <DUALSPHYSICS>  Copyright (c) 2026 by Dr Jose M. Dominguez et al. (see http://dual.sphysics.org/index.php/developers/). 
 
 EPHYSLAB Environmental Physics Laboratory, Universidade de Vigo, Ourense, Spain.

 This file is part of DualSPHysics. 

 DualSPHysics is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by
 the Free Software Foundation, either version 3 of the License, or (at your option) any later version. 

 DualSPHysics is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of
 MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details. 

 You should have received a copy of the GNU General Public License, along with DualSPHysics. If not, see <http://www.gnu.org/licenses/>. 
*/

#include "JMLPiston2D.h"
#include "JMLPistonsGpu.h"
#include "JMLPiston1D.h"
#include "Functions.h"
#include "JLog2.h"
//#include "JCreateVtk.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <climits>
#include <cfloat>

using namespace std;

//##############################################################################
//# JMLPiston2D
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JMLPiston2D::JMLPiston2D(JLog2 *log,bool cpu,word mkbound,double incposz,unsigned smoothz,unsigned smoothy)
  :Log(log),Cpu(cpu),MkBound(mkbound),IncPosz(incposz),Smoothz(smoothz),Smoothy(smoothy)
{
  ClassName="JMLPiston2D";
  PistonPosy=NULL; PosLocation=NULL;
  PistonMovx=NULL; PistonVelx=NULL;
  MovVelyz=NULL;   MovVelyz2=NULL;
  Piston2DGpu=NULL;
  if(!Cpu)Piston2DGpu=new JMLPiston2DGpu();
  Reset(true);
}

//==============================================================================
/// Destructor.
//==============================================================================
JMLPiston2D::~JMLPiston2D(){ 
  DestructorActive=true; 
  Reset(true); 
  delete Piston2DGpu; Piston2DGpu=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JMLPiston2D::Reset(bool all){
  if(all)ListConfig.clear();
  Ready=false;
  delete[] PistonPosy;  PistonPosy=NULL;
  delete[] PosLocation; PosLocation=NULL;
  delete[] PistonMovx;  PistonMovx=NULL;
  delete[] PistonVelx;  PistonVelx=NULL;
  delete[] MovVelyz;    MovVelyz=NULL;
  delete[] MovVelyz2;   MovVelyz2=NULL;
  for(unsigned c=0;c<unsigned(ListPiston.size());c++)delete ListPiston[c];
  ListPiston.clear();
  if(Piston2DGpu)Piston2DGpu->FreeMemoryGpu();
  //-Inicializa variables.
  Id=USHRT_MAX;
  IdBegin=Np=0;
  TimeMax=0;
  DirData="";
  Dp=PoszMin=PosyMin=0;
  PosSize=PoszCount=PosyCount=0;
  PistonCount=0;
}

//==============================================================================
// Devuelve la memoria reservada en cpu.
//==============================================================================
llong JMLPiston2D::GetAllocMemoryCpu()const{  
  llong s=0;
  if(PistonPosy)s+=sizeof(double)*PistonCount;
  if(PosLocation)s+=sizeof(unsigned)*PosyCount;
  if(PistonMovx)s+=sizeof(double)*PoszCount*PistonCount;
  if(PistonVelx)s+=sizeof(double)*PoszCount*PistonCount;
  if(MovVelyz)s+=sizeof(double)*PosSize*2;
  if(MovVelyz2)s+=sizeof(double)*PosSize*2;
  return(s);
}

//==============================================================================
// Devuelve la memoria reservada en gpu.
//==============================================================================
llong JMLPiston2D::GetAllocMemoryGpu()const{  
  if(Piston2DGpu)return(Piston2DGpu->GetAllocMemoryGpu());
  return(0);
}

//==============================================================================
// Anhade datos de velocidad.
//==============================================================================
void JMLPiston2D::AddVelData(std::string filevelx,double posy,double timedataini){
  if(Ready)Run_Exceptioon("This method can not be executed when object is ready.");
  StVelConfig vd;
  vd.filevelx=filevelx;
  vd.posy=posy;
  vd.timedataini=timedataini;
  ListConfig.push_back(vd);
}

//==============================================================================
// Configuracion inicial de piston.
//==============================================================================
void JMLPiston2D::Config(word pistonid,unsigned idbegin,unsigned np,double timemax,std::string dirdata){
  if(Ready)Run_Exceptioon("This method can not be executed when object is ready.");
  Reset(false);
  Id=pistonid;
  IdBegin=idbegin;
  Np=np;
  TimeMax=timemax;
  DirData=dirdata;
}

//==============================================================================
// Configura piston segun informacion de particulas.
//==============================================================================
void JMLPiston2D::Prepare(double dp,unsigned np,const tdouble3* pos){
  if(Ready)Run_Exceptioon("This method can not be executed when object is ready.");
  Dp=dp;
  //-Comprueba y ordena datos de velocidad.
  PistonCount=unsigned(ListConfig.size());
  if(PistonCount<2)Run_Exceptioon("The minimum number of velocities is two.");
  for(unsigned c=0;c<PistonCount-1;c++)for(unsigned c2=c+1;c2<PistonCount;c2++){
    if(ListConfig[c].posy>ListConfig[c2].posy){
      StVelConfig vd=ListConfig[c];
      ListConfig[c]=ListConfig[c2];
      ListConfig[c2]=vd;
    }
  }
  for(unsigned c=0;c<PistonCount-1;c++)
    if(ListConfig[c+1].posy-ListConfig[c].posy<Dp*2)
    Run_Exceptioon("The minimum distance between two velocities must be Dp*2.");

  //-Calcula Y,Z minima y maxima de las particulas del piston.
  double ymin=DBL_MAX,ymax=-DBL_MAX;
  double zmin=DBL_MAX,zmax=-DBL_MAX;
  const unsigned idmin=IdBegin,idmax=idmin+Np-1;
  for(unsigned p=idmin;p<=idmax;p++){
    const double py=pos[p].y;
    const double pz=pos[p].z;
    if(ymin>py)ymin=py;
    if(ymax<py)ymax=py;
    if(zmin>pz)zmin=pz;
    if(zmax<pz)zmax=pz;
  }
  //-Calcula numero de valores de Y y Z.
  PosyCount=unsigned((ymax-ymin+dp*1.1)/dp); 
  PoszCount=unsigned((zmax-zmin+dp*1.1)/dp); 
  PosSize=PosyCount*PoszCount;
  PosyMin=ymin;
  PoszMin=zmin;

  //-Creacion de pistones 1D con velocidades para calculo de datos en posiciones Z.
  for(unsigned c=0;c<PistonCount;c++){
    JMLPiston1D *pis=new JMLPiston1D(Log,Cpu,MkBound,ListConfig[c].filevelx,IncPosz,ListConfig[c].timedataini,Smoothz);
    pis->Config(0,0,0,TimeMax,DirData);
    pis->Prepare(dp,PoszMin,PoszCount);
    ListPiston.push_back(pis);
  }

  //-Reserva memoria y prepara datos.
  PistonPosy=new double[PistonCount];
  for(unsigned c=0;c<PistonCount;c++)PistonPosy[c]=ListConfig[c].posy;
  PosLocation=new unsigned[PosyCount];
  for(unsigned py=0;py<PosyCount;py++){
    const double psy=PosyMin+Dp*py;
    unsigned cp=0;
    for(;cp<PistonCount && psy>PistonPosy[cp];cp++);
    PosLocation[py]=cp;
  }

  PistonMovx=new double[PoszCount*PistonCount];
  PistonVelx=new double[PoszCount*PistonCount];
  MovVelyz=new double[PosSize*2];
  if(Smoothy)MovVelyz2=new double[PosSize*2];

  //-Allocates GPU memory for MovVelyz.
  if(Piston2DGpu)Piston2DGpu->AllocMemoryGpu(PosSize*2);

  Ready=true;
}

//==============================================================================
// Calcula posicion y velocidad de piston para el instante indicado.
//==============================================================================
void JMLPiston2D::CalculateMotion(double time){
  if(!Ready)Run_Exceptioon("This object is not ready.");
  //printf("==> CalculateMotion(%f) <==\n",time);

  //-Calcula motion en cada piston 1d y obtiene datos.
  const unsigned sdata=sizeof(double)*PoszCount;
  for(unsigned cp=0;cp<PistonCount;cp++){
    ListPiston[cp]->CalculateMotion(time);
    memcpy(PistonMovx+(PoszCount*cp),ListPiston[cp]->GetMovx(),sdata);
    memcpy(PistonVelx+(PoszCount*cp),ListPiston[cp]->GetVelx(),sdata);
  }

  ////-Genera fichero VTK con valores en posiciones Y de pistones.
  //if(1){
  //  const unsigned npos=PoszCount*PistonCount;
  //  tfloat3 *pos=new tfloat3[npos];
  //  float *mov=new float[npos];
  //  float *vel=new float[npos];
  //  for(unsigned py=0;py<PistonCount;py++)for(unsigned pz=0;pz<PoszCount;pz++){
  //    pos[PoszCount*py+pz]=TFloat3(0,float(PistonPosy[py]),float(PoszMin+Dp*pz));
  //    mov[PoszCount*py+pz]=(float)PistonMovx[PoszCount*py+pz];
  //    vel[PoszCount*py+pz]=(float)PistonVelx[PoszCount*py+pz];
  //  }
  //  JCreateVtk::StScalarData fields[3];
  //  unsigned nfields=0;
  //  if(mov){ fields[nfields]=JCreateVtk::DefineField("Movx",JCreateVtk::Float32,1,mov); nfields++; }
  //  if(vel){ fields[nfields]=JCreateVtk::DefineField("Velx",JCreateVtk::Float32,1,vel); nfields++; }
  //  JCreateVtk::SaveVtk(Log->GetDirOut()+fun::FileNameSec("piston/_MotionZ.vtk",ct),npos,pos,nfields,fields);
  //  delete[] pos;
  //  delete[] mov;
  //  delete[] vel;
  //}


  //-Calcula motion en malla y*z sin Smoothy.
  double *movx=MovVelyz;
  double *velx=MovVelyz+PosSize;
  const int size=int(PosSize);
  #ifdef OMP_USE
    #pragma omp parallel for schedule (static) if(size>3000)
  #endif
  for(int p=0;p<size;p++){
    const unsigned pz=unsigned(p%PoszCount);
    const unsigned py=unsigned(p/PoszCount);
    const unsigned cp=PosLocation[py];
    movx[p]=0;
    velx[p]=-1;
    if(!cp){ //-Antes del primer piston en Y.
      movx[p]=PistonMovx[pz];
      velx[p]=PistonVelx[pz];
    }
    else if(cp>=PistonCount){ //-Despues del ultimo piston en Y.
      const unsigned idx=PoszCount*(PistonCount-1)+pz;
      movx[p]=PistonMovx[idx];
      velx[p]=PistonVelx[idx];
    }
    else{ //-Entre el piston cp-1 y cp en Y.
      const unsigned idx=PoszCount*(cp-1)+pz,idx2=idx+PoszCount;
      const double mx0=PistonMovx[idx];
      const double mx1=PistonMovx[idx2];
      const double vx0=PistonVelx[idx];
      const double vx1=PistonVelx[idx2];
      const double psy=PosyMin+Dp*py;
      const double fy=(psy-PistonPosy[cp-1])/(PistonPosy[cp]-PistonPosy[cp-1]);
      movx[p]=fy*(mx1-mx0)+mx0;
      velx[p]=fy*(vx1-vx0)+vx0;
    }
  }

  //-Aplica suavizado Smoothy.
  if(Smoothy){
    double *movx2=MovVelyz2;
    double *velx2=MovVelyz2+PosSize;
    for(unsigned pz=0;pz<PoszCount;pz++){
      double sum1=0,sum2=0;
      unsigned cfin=(Smoothy+1<=PosyCount? Smoothy+1: PosyCount);
      unsigned nsum=cfin;
      for(unsigned cy=0;cy<cfin;cy++){
        const unsigned idx=PoszCount*cy+pz;
        sum1+=movx[idx];
        sum2+=velx[idx];
      }
      for(unsigned py=0;py<PosyCount;py++){
        const unsigned idx=PoszCount*py+pz;
        movx2[idx]=sum1/nsum;
        velx2[idx]=sum2/nsum;
        if(py>=Smoothy){ 
          const unsigned idx2=PoszCount*(py-Smoothy)+pz;
          sum1-=movx[idx2];
          sum2-=velx[idx2];
          nsum--;
        }
        if(py+Smoothy+1<PosyCount){ 
          const unsigned idx2=PoszCount*(py+Smoothy+1)+pz;
          sum1+=movx[idx2]; 
          sum2+=velx[idx2]; 
          nsum++;
        }
      }
    }
    swap(MovVelyz,MovVelyz2);
  }

  //-Copia datos a GPU.
  if(Piston2DGpu)Piston2DGpu->CopyMovVelyz(MovVelyz);
}

//==============================================================================
// Devuelve puntero GPU a mov de movvelyzg.
//==============================================================================
const double* JMLPiston2D::GetMovyzGpu()const{
  const double* movvelyzg=(Piston2DGpu? Piston2DGpu->GetMovVelyzg(): NULL);
  return(movvelyzg);
}

//==============================================================================
// Devuelve puntero GPU a vel de movvelyzg.
//==============================================================================
const double* JMLPiston2D::GetVelyzGpu()const{
  const double* movvelyzg=(Piston2DGpu? Piston2DGpu->GetMovVelyzg(): NULL);
  return(movvelyzg? movvelyzg+PosSize: NULL);
}


