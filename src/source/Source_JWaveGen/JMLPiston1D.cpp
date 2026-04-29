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

#include "JMLPiston1D.h"
#include "JMLPistonData.h"
#include "Functions.h"
#include "JLog2.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <climits>

using namespace std;

//##############################################################################
//# JMLPiston1D
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JMLPiston1D::JMLPiston1D(JLog2 *log,bool cpu,word mkbound,std::string filevelx
  ,double incposz,double timedataini,unsigned smooth):Log(log),Cpu(cpu)
  ,MkBound(mkbound),FileVelx(filevelx),IncPosz(incposz)
  ,TimeDataIni(timedataini),Smooth(smooth)
{
  ClassName="JMLPiston1D";
  DataVelx=DataVelz=NULL;
  Posz=NULL;
  MovxStep=VelxStep=NULL;
  LastMovx=Movx=Velx=NULL;
  VelxCache=VelzCache=NULL;
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JMLPiston1D::~JMLPiston1D(){ 
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JMLPiston1D::Reset(){
  SolidPiston=false;
  delete DataVelx; DataVelx=NULL;
  delete DataVelz; DataVelz=NULL;
  delete Posz; Posz=NULL;
  Id=USHRT_MAX;
  IdBegin=Np=PoszCount=0;
  TimeMax=0;
  Dp=PoszMin=0;
  ResetMotion();
}

//==============================================================================
// Devuelve la memoria reservada en cpu.
//==============================================================================
llong JMLPiston1D::GetAllocMemoryCpu()const{  
  llong s=0;
  if(Posz)s+=sizeof(float)*PoszCount;
  if(LastMovx)s+=sizeof(double)*PoszCount;
  if(MovxStep)s+=sizeof(double)*PoszCount;
  if(VelxStep)s+=sizeof(double)*PoszCount;
  if(Movx)s+=sizeof(double)*PoszCount;
  if(Velx)s+=sizeof(double)*PoszCount;
  if(VelxCache)s+=sizeof(double)*PoszCount;
  if(VelzCache)s+=sizeof(double)*PoszCount;
  if(DataVelx)s+=DataVelx->GetAllocMemoryCpu();
  if(DataVelz)s+=DataVelz->GetAllocMemoryCpu();
  return(s);
}

//==============================================================================
// Carga datos de velocidad en X y/o Z.
//==============================================================================
void JMLPiston1D::LoadVelocity(double timemax,const std::string &filevx,const std::string &filevz){
  TimeMax=timemax;
  if(filevx.empty())Run_Exceptioon("Velocity of X is missing.");
  DataVelx=new JMLPistonData();
  DataVelx->LoadData(filevx,TimeMax,TimeDataIni);
  SolidPiston=(DataVelx->GetPointsPerTime()==3);
  if(SolidPiston)DataVelx->SetInterpolate(false);
  if(!filevz.empty()){
    DataVelz=new JMLPistonData();
    DataVelz->LoadData(filevz,TimeMax,TimeDataIni);
    if(SolidPiston)DataVelz->SetInterpolate(false);
  }
}

//==============================================================================
// Configuracion inicial de piston.
//==============================================================================
void JMLPiston1D::Config(word pistonid,unsigned idbegin,unsigned np,double timemax,std::string dirdata){
  Reset();
  Id=pistonid;
  IdBegin=idbegin;
  Np=np;
  LoadVelocity(timemax,dirdata+FileVelx,"");
}

//==============================================================================
// Configura piston segun informacion de particulas.
//==============================================================================
void JMLPiston1D::Prepare(double dp,double poszmin,unsigned poszcount){
  Dp=dp; PoszMin=poszmin; PoszCount=poszcount;
  //-Genera lista de posiciones Z.
  Posz=new double[PoszCount];
  for(unsigned c=0;c<PoszCount;c++)Posz[c]=PoszMin+Dp*c-IncPosz;
  //printf("+++> Poszmin: %f  Poszmax:%f  PoszCount:%u\n",PoszMin,PoszMax,PoszCount);
}

//==============================================================================
// Inicializa vars de calculo de movimiento.
//==============================================================================
void JMLPiston1D::ResetMotion(){
  delete[] LastMovx;  LastMovx=NULL;
  delete[] MovxStep;  MovxStep=NULL;
  delete[] VelxStep;  VelxStep=NULL;
  delete[] Movx;      Movx=NULL;
  delete[] Velx;      Velx=NULL;
  delete[] VelxCache; VelxCache=NULL;
  delete[] VelzCache; VelzCache=NULL;
  LastTime=-1;
}

//==============================================================================
// Inicializa el calculo de movimiento.
//==============================================================================
void JMLPiston1D::InitMotion(){
  ResetMotion();
  VelxCache=new double[PoszCount];
  VelzCache=new double[PoszCount];
  TimexCache=TimezCache=UINT_MAX;
  LastMovx=new double[PoszCount];
  MovxStep=new double[PoszCount];
  VelxStep=new double[PoszCount];
  Movx=new double[PoszCount];
  Velx=new double[PoszCount];
  memset(LastMovx,0,sizeof(double)*PoszCount);
  memset(MovxStep,0,sizeof(double)*PoszCount);
  memset(VelxStep,0,sizeof(double)*PoszCount);
  memset(Movx,0,sizeof(double)*PoszCount);
  memset(Velx,0,sizeof(double)*PoszCount);
  LastTime=0;
  TimeStep=0;
  TimeCount=DataVelx->GetTimesCount();
  TimeValueStep=DataVelx->GetTime(TimeStep);
}

//==============================================================================
// Calcula posicion y velocidad de piston para el instante indicado.
//==============================================================================
void JMLPiston1D::GetVelxTime(unsigned ctime,double* vel){
  if(TimexCache!=ctime){
    DataVelx->GetVel(ctime,PoszCount,Posz,VelxCache,Smooth);
    TimexCache=ctime;
  }
  memcpy(vel,VelxCache,sizeof(double)*PoszCount);
}

//==============================================================================
// Calcula posicion y velocidad de piston para el instante indicado.
//==============================================================================
void JMLPiston1D::CalculateMotion(double time){
  //printf("==> CalculateMotion(%f) <==\n",time);
  if(time<0)Run_Exceptioon("The time value is invalid.");
  if(time<LastTime)Run_Exceptioon("The time value is lower than previous time.");
  if(LastTime<0)InitMotion();
  //-Avanza pasos completos.
  for(;TimeStep+1<TimeCount&&time>=DataVelx->GetTime(TimeStep+1);TimeStep++){
    const unsigned tstep2=TimeStep+1;
    const double time2=DataVelx->GetTime(tstep2);
    //printf("--> TimeStep+1:%u %f\n",tstep2,time2);
    //-Obtiene vel final de intervalo.
    DataVelx->GetVel(tstep2,PoszCount,Posz,Velx,Smooth);
    //-Calculamos desplazamiento de intervalo segun vel inicial y final.
    const double tinc05=(time2-TimeValueStep)/2;
    for(unsigned z=0;z<PoszCount;z++)MovxStep[z]+=((VelxStep[z]+Velx[z])*tinc05);
    swap(VelxStep,Velx);
    TimeValueStep=time2;
  }
  //-Avanza tiempo restante.
  if(time==TimeValueStep){
    memcpy(Movx,MovxStep,sizeof(double)*PoszCount);
    memcpy(Velx,VelxStep,sizeof(double)*PoszCount);
  }
  else if(TimeStep+1<TimeCount){  //-Como time>TimeValueStep avanza time-TimeValueStep.
    const unsigned tstep2=TimeStep+1;
    const double time2=DataVelx->GetTime(tstep2);
    //printf("--> TimeStep_NEXT:%u %f\n",tstep2,time2);
    //-Obtiene vel final de intervalo.
    GetVelxTime(tstep2,Velx);
    //-Calculamos velocidad final en time.
    const double tinc=time-TimeValueStep;
    const double tf=tinc/(time2-TimeValueStep);
    for(unsigned z=0;z<PoszCount;z++)Velx[z]=(Velx[z]-VelxStep[z])*tf+VelxStep[z];
    //-Calculamos desplazamiento de intervalo TimeValueStep <-> time.
    const double tinc05=tinc/2;
    for(unsigned z=0;z<PoszCount;z++)Movx[z]=MovxStep[z]+((VelxStep[z]+Velx[z])*tinc05);
  }
  else{ 
    memcpy(Movx,MovxStep,sizeof(double)*PoszCount);
    memset(Velx,0,sizeof(double)*PoszCount); //-Anula velocidad porque ya no hay datos de velocidad para ese instante.
  }
  //-Ajusta desplazamiento con respecto al tiempo anterior.
  swap(LastMovx,Movx);
  for(unsigned z=0;z<PoszCount;z++){ double last=Movx[z]; Movx[z]=LastMovx[z]-last; } //- En Movx queda el desplazamiento relativo al instante previo y en LastMovx queda el desplazamiento absoluto con respecto a time.
  LastTime=time;
}

//==============================================================================
// Introduce informacion de configuracion en lines.
//==============================================================================
void JMLPiston1D::GetConfig(std::vector<std::string> &lines,bool full)const{
  lines.push_back(fun::PrintStr("TimeDataIni...: %g",TimeDataIni));
  lines.push_back(fun::PrintStr("ParticlesId...: %u (np:%u)",IdBegin,Np));
  lines.push_back(fun::PrintStr("IncPosz.......: %g",IncPosz));
  lines.push_back(fun::PrintStr("Smooth........: %u",Smooth));
  lines.push_back(fun::PrintStr("FileVelx......: %s",FileVelx.c_str()));
  lines.push_back(fun::PrintStr("SolidPiston...: %s",(SolidPiston? "True": "False")));
}


