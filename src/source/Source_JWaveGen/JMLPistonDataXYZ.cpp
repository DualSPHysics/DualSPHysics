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

#include "JMLPistonDataXYZ.h"
#include "JMLPistonData.h"
#include "Functions.h"
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <algorithm>

using namespace std;

//==============================================================================
//##############################################################################
//==============================================================================
//==============================================================================
// Constructor.
//==============================================================================
JMLPistonDataXYZ::JMLPistonDataXYZ(){
  ClassName="JMLPistonDataXYZ";
  DataX=NULL; DataY=NULL; DataZ=NULL;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JMLPistonDataXYZ::Reset(){
  delete DataX; DataX=NULL;
  delete DataY; DataY=NULL;
  delete DataZ; DataZ=NULL;
  PosX=PosY=0;
  //CfgTimeMin=CfgTimeMax=0;
}

//==============================================================================
// Devuelve la memoria reservada en cpu.
//==============================================================================
llong JMLPistonDataXYZ::GetAllocMemoryCpu()const{  
  llong s=0;
  if(DataX)s+=DataX->GetAllocMemoryCpu();
  if(DataY)s+=DataY->GetAllocMemoryCpu();
  if(DataZ)s+=DataZ->GetAllocMemoryCpu();
  return(s);
}

//==============================================================================
// Devuelve posicion X,Y de datos del fichero CSV.
//==============================================================================
tdouble2 JMLPistonDataXYZ::LoadDataXY(std::string file){
  return(JMLPistonData::LoadDataXY(file));
}

//==============================================================================
// Carga datos de fichero CSV.
//==============================================================================
void JMLPistonDataXYZ::LoadData(char axis,std::string file,double tmax,double timedataini){
  const bool firstdata=(!DataX && !DataY && !DataZ);
  //printf("++> LoadData(%s)\n",file.c_str());
  if(axis!='x' && axis!='y' && axis!='z')Run_Exceptioon("Axis value is invalid.");
  //-Loads Velocity in X.
  if(axis=='x'){
    if(DataX)Run_Exceptioon("Data for X is already loaded. It is not possible to load data again.");
    DataX=new JMLPistonData;
    DataX->LoadData(file,tmax,timedataini);
  }
  //-Loads Velocity in Y.
  if(axis=='y'){
    if(DataY)Run_Exceptioon("Data for Y is already loaded. It is not possible to load data again.");
    DataY=new JMLPistonData;
    DataY->LoadData(file,tmax,timedataini);
  }
  //-Loads Velocity in Z.
  if(axis=='z'){
    if(DataZ)Run_Exceptioon("Data for Z is already loaded. It is not possible to load data again.");
    DataZ=new JMLPistonData;
    DataZ->LoadData(file,tmax,timedataini);
  }
  if(firstdata){
    PosX=(DataX? DataX: (DataY? DataY: DataZ))->GetPosX();
    PosY=(DataX? DataX: (DataY? DataY: DataZ))->GetPosY();
  }
}

//==============================================================================
// Devuelve el dt minimo de los datos cargados en X, Y, Z.
//==============================================================================
double JMLPistonDataXYZ::GetDtMin()const{
  double dt=DBL_MAX;
  if(DataX && DataX->GetTimesCount()>1)dt=min(dt,DataX->GetTime(1)-DataX->GetTime(0));
  if(DataY && DataY->GetTimesCount()>1)dt=min(dt,DataY->GetTime(1)-DataY->GetTime(0));
  if(DataZ && DataZ->GetTimesCount()>1)dt=min(dt,DataZ->GetTime(1)-DataZ->GetTime(0));
  return(dt==DBL_MAX? 0: dt);
}

//==============================================================================
// Devuelve el tiempo maximo de los datos cargados en X, Y, Z.
//==============================================================================
double JMLPistonDataXYZ::GetTimeMax()const{
  double tmax=-DBL_MAX;
  if(DataX && DataX->GetTimesCount()>0)tmax=max(tmax,DataX->GetTime(DataX->GetTimesCount()-1));
  if(DataY && DataY->GetTimesCount()>0)tmax=max(tmax,DataY->GetTime(DataY->GetTimesCount()-1));
  if(DataZ && DataZ->GetTimesCount()>0)tmax=max(tmax,DataZ->GetTime(DataZ->GetTimesCount()-1));
  return(tmax<0? 0: tmax);
}

//==============================================================================
// Devuelve valor minimo de Z.
//==============================================================================
double JMLPistonDataXYZ::GetPosZmin()const{
  double pz=DBL_MAX;
  if(DataX)pz=min(pz,DataX->GetPosZmin());
  if(DataY)pz=min(pz,DataY->GetPosZmin());
  if(DataZ)pz=min(pz,DataZ->GetPosZmin());
  return(pz);
}

//==============================================================================
// Devuelve valor maximo de Z.
//==============================================================================
double JMLPistonDataXYZ::GetPosZmax()const{
  double pz=-DBL_MAX;
  if(DataX)pz=max(pz,DataX->GetPosZmax());
  if(DataY)pz=max(pz,DataY->GetPosZmax());
  if(DataZ)pz=max(pz,DataZ->GetPosZmax());
  return(pz);
}

//==============================================================================
// Carga valores interpolados de velocidad para las posiciones de Z indicadas.
//==============================================================================
void JMLPistonDataXYZ::GetVelTime(double timevalue,unsigned smooth,unsigned np,const double *posz,double *velx,double *vely,double *velz){
  if(DataX && velx)DataX->GetVelTime(timevalue,np,posz,velx,smooth);
  if(DataY && vely)DataY->GetVelTime(timevalue,np,posz,vely,smooth);
  if(DataZ && velz)DataZ->GetVelTime(timevalue,np,posz,velz,smooth);
}

