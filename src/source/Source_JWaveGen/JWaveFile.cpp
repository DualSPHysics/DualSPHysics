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

#include "JWaveFile.h"
#include "Functions.h"
#include "JReadDatafile.h"
#include <cstring>
#include <float.h>

using namespace std;

//==============================================================================
/// Constructor.
//==============================================================================
JWaveFile::JWaveFile(){
  ClassName="JWaveFile";
  Times=NULL;
  Xpos=NULL;
  Zswl=NULL;
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JWaveFile::~JWaveFile(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void JWaveFile::Reset(){
  delete[] Times;  Times=NULL;
  delete[] Xpos;   Xpos=NULL;
  delete[] Zswl;   Zswl=NULL;
  File="";
  Size=Count=Position=0;
}

//==============================================================================
/// Redimensiona espacio para valores.
/// Resizes allocated space for values.
//==============================================================================
void JWaveFile::Resize(unsigned size){
  Times=fun::ResizeAlloc(Times,Count,size);
  Xpos= fun::ResizeAlloc(Xpos ,Count,size);
  Zswl= fun::ResizeAlloc(Zswl ,Count,size);
  Size=size;
}

//==============================================================================
/// Devuelve la memoria reservada.
/// Returns the allocated memory.
//==============================================================================
unsigned JWaveFile::GetAllocMemory()const{
  unsigned s=0;
  if(Times)s+=sizeof(double)*Size;
  if(Xpos) s+=sizeof(double)*Size;
  if(Zswl) s+=sizeof(double)*Size;
  return(s);
}

//==============================================================================
/// Carga valores de viscosidad para diferentes instantes (en segundos).
/// Loads viscosity values for different instants (in secods).
//==============================================================================
void JWaveFile::LoadFile(std::string file,double zswlmod){
  Reset();
  JReadDatafile rdat;
  rdat.LoadFile(file,FILESIZEMAX);
  const unsigned rows=rdat.Lines()-rdat.RemLines();
  Resize(rows);
  for(unsigned r=0;r<rows;r++){
    Times[r]=rdat.ReadNextDouble(false);
    Xpos [r]=rdat.ReadNextDouble(true);
    Zswl [r]=rdat.ReadNextDouble(true);
    //printf("FileData[%u]>  t:%f  Xpos:%f\n",r,Times[r],Xpos[r]);
  }
  Count=rows;
  if(Count<2)Run_ExceptioonFile("Cannot be less than two values.",file);
  File=file;
  //-Prepara datos: Xpos debe partir de cero y a Zswl se le suma zswlmod.
  const double x0=Xpos[0];
  for(unsigned c=0;c<Count;c++){
    Xpos [c]-=x0;
    Zswl [c]+=zswlmod;
  }
}

//==============================================================================
/// Devuelve valor interpolado del array values[].
/// Returns interpolated value from arrya values[].
//==============================================================================
double JWaveFile::GetValue(double timestep,const double *values){
  if(Times[Position]>timestep)Position=0;
  double ret=0;
  //-Busca intervalo del instante indicado.
  //-Searches indicated interval of time.
  double tini=Times[Position];
  double tnext=(Position+1<Count? Times[Position+1]: tini);
  for(;tnext<timestep&&Position+2<Count;Position++){
    tini=tnext;
    tnext=Times[Position+2];
  }
  //-Calcula dt en el instante indicado.
  //-Computes dt for the indicated instant.
  if(timestep<=tini)ret=values[Position];
  else if(timestep>=tnext)ret=values[Position+1];
  else{
    const double tfactor=(timestep-tini)/(tnext-tini);
    double vini=values[Position];
    double vnext=values[Position+1];
    ret=double(tfactor*(vnext-vini)+vini);
  }
  return(ret);
}




