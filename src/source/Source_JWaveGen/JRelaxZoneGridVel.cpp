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

/// \file JRelaxZoneGridVel.cpp \brief Implements the class \ref JRelaxZoneGridVel.

#include "JRelaxZoneGridVel.h"
#include "JMLPistonDataXYZ.h"
#include "Functions.h"
#include <cstring>
#include <cmath>
#include <algorithm>
#include <climits>
#include <cfloat>

using namespace std;

//##############################################################################
//# JRelaxZoneGridVel
//##############################################################################
//==============================================================================
/// Constructor para evaluacion periodica.
//==============================================================================
JRelaxZoneGridVel::JRelaxZoneGridVel(){
  ClassName="JRelaxZoneGridVel";
  PosZ=NULL;
  VelX=NULL; VelZ=NULL;
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JRelaxZoneGridVel::~JRelaxZoneGridVel(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JRelaxZoneGridVel::Reset(){
  Ready=false;
  Data3D=false;
  //-Borra lista de DataCols.
  for(unsigned c=0;c<DataColsCount();c++){
    JMLPistonDataXYZ* col=DataCols[c];  delete col;
  }
  DataCols.clear();
  Npx=Npy=Npz=NpTot=0;
  Npxz=Npx1=Npy1=Npz1=0;
  Pxmin=Pymin=Pzmin=Pzmax=0;
  Dpx=Dpy=Dpz=0;
  DtDataMin=TimeDataMax=0;
  delete[] PosZ; PosZ=NULL;
  delete[] VelX; VelX=NULL;
  delete[] VelZ; VelZ=NULL;
}

//==============================================================================
// Carga datos de multiples ficheros CSV.
//==============================================================================
JMLPistonDataXYZ* JRelaxZoneGridVel::GetByPosXY(double x,double y)const{
  JMLPistonDataXYZ* pd=NULL;
  for(unsigned c=0;c<DataColsCount() && !pd;c++)if(DataCols[c]->GetPosX()==x && DataCols[c]->GetPosY()==y)pd=DataCols[c];
  return(pd);
}

//==============================================================================
// Carga datos de multiples ficheros CSV.
//==============================================================================
void JRelaxZoneGridVel::LoadDataFiles(std::string filesvel,unsigned filesxini,unsigned filesxcount,unsigned filesyini,unsigned filesycount,bool loadvelz,double tmax,double timedataini){
  Reset();
  Npx=max(1u,filesxcount);
  Npy=max(1u,filesycount);
  for(unsigned cy=0;cy<Npy;cy++)for(unsigned cx=0;cx<Npx;cx++){
    const string filenum=fun::PrintStr("_x%02u_y%02u.csv",cx+filesxini,cy+filesyini);
    JMLPistonDataXYZ* pd=new JMLPistonDataXYZ;
    DataCols.push_back(pd);
    pd->LoadData('x',filesvel+"_velx"+filenum,tmax,timedataini);
    if(loadvelz)pd->LoadData('z',filesvel+"_velz"+filenum,tmax,timedataini);
  }
  //-Calcula posicion minima de datos.
  Pxmin=DataCols[0]->GetPosX();
  Pymin=DataCols[0]->GetPosY();
  for(unsigned c=1;c<DataColsCount();c++){
    const tdouble2 posxy=DataCols[c]->GetPosXY();
    Pxmin=min(Pxmin,posxy.x);
    Pymin=min(Pymin,posxy.y);
  }
  //-Calcula distancia entre datos.
  Dpx=(Npx>1? DataCols[1]->GetPosX()-DataCols[0]->GetPosX(): 0);
  Dpy=(Npy>1? DataCols[Npx]->GetPosY()-DataCols[0]->GetPosY(): 0);
  //-Comprueba las posiciones de los datos.
  for(unsigned cy=0;cy<Npy;cy++)for(unsigned cx=0;cx<Npx;cx++){
    const tdouble2 pxy=DataCols[cy*Npx+cx]->GetPosXY();
    const double px=Pxmin+Dpx*cx;
    const double py=Pymin+Dpy*cy;
    const double errx=(Dpx? fabs(px-pxy.x)/Dpx: 0);
    const double erry=(Dpy? fabs(py-pxy.y)/Dpy: 0);
    //printf("LoadDataFiles> errx:%g  erry:%g \n",errx,erry);
    if(errx>0.02 || erry>0.02)Run_Exceptioon("Positions of data files are invalid.");
  }
}

//==============================================================================
// Configura discretizacion de DataCols.
//==============================================================================
void JRelaxZoneGridVel::ConfigPointsZ(double dpz){
  //-Define discretizacion en Z.
  Dpz=dpz;
  Pzmin=DataCols[0]->GetPosZmin();
  Pzmax=DataCols[0]->GetPosZmax();
  for(unsigned c=1;c<DataColsCount();c++){
    Pzmin=min(Pzmin,DataCols[c]->GetPosZmin());
    Pzmax=max(Pzmax,DataCols[c]->GetPosZmax());
  }
  if(!Dpz)Dpz=(Pzmax-Pzmin)/10;
  Npz=unsigned((Pzmax-Pzmin+Dpz)/Dpz);
  NpTot=Npz*DataColsCount();
  Npxz=Npx*Npz;
  Npx1=Npx-1;
  Npy1=Npy-1;
  Npz1=Npz-1;
  //printf("++> pz:(%g,%g) dpz:%g npz:%u \n",Pzmin,Pzmax,Dpz,Npz);
  //-Comprueba datos en cada eje.
  unsigned nx=0,nz=0;
  for(unsigned c=0;c<DataColsCount();c++){
    if(DataCols[c]->DataInX())nx++;
    if(DataCols[c]->DataInZ())nz++;
  }
  //-Reserva memoria.
  try{
    PosZ=new double[Npz];
    if(nx)VelX=new double[NpTot];
    if(nz)VelZ=new double[NpTot];
  }
  catch(const std::bad_alloc){
    Run_Exceptioon("Cannot allocate the requested memory.");
  }
  //-Define posiciones en Z.
  for(unsigned z=0;z<Npz;z++)PosZ[z]=Pzmin+Dpz*z;
}

//==============================================================================
// Configura objeto para empezar a usarlo.
//==============================================================================
void JRelaxZoneGridVel::Config(tdouble3 move,double dpz){
  if(DataColsCount()<1)Run_Exceptioon("There is not loaded data.");
  //-Comprobar si hay datos en 2D o todos los DataCol estan en la misma y.
  Data3D=(Npy>1);
//  if(Data3D)Run_Exceptioon("All data must be at the same Y. 3-D data is not supported.");
  //-Calcula info de los datos cargados.
  DtDataMin=DataCols[0]->GetDtMin();
  TimeDataMax=DataCols[0]->GetTimeMax();
  for(unsigned c=1;c<DataColsCount();c++){
    DtDataMin=min(DtDataMin,DataCols[c]->GetDtMin());
    TimeDataMax=max(TimeDataMax,DataCols[c]->GetTimeMax());
  }
  //-Configura discretizacion en Z.
  ConfigPointsZ(dpz);
  //-Aplica desplazamiento.
  Pxmin+=move.x;
  Pymin+=move.y;
  Pzmin+=move.z; Pzmax+=move.z;
  Ready=true;
}

//==============================================================================
// Devuelve el Datacol solicitado.
//==============================================================================
const JMLPistonDataXYZ* JRelaxZoneGridVel::GetDataCols(unsigned c)const{
  if(c>=DataColsCount())Run_Exceptioon("Index of requested datacol is invalid.");
  return(DataCols[c]);
}

//==============================================================================
// Devuelve el Datacol solicitado.
//==============================================================================
const JMLPistonDataXYZ* JRelaxZoneGridVel::GetDataColsNear(double x,double y,double distmax)const{
  unsigned selcx=UINT_MAX,selcy=UINT_MAX;
  double dist=DBL_MAX;
  for(unsigned cy=0;cy<Npy;cy++)for(unsigned cx=0;cx<Npx;cx++){
    double xx=Pxmin+Dpx*cx;
    double yy=Pymin+Dpy*cy;
    double dis=sqrt((x-xx)*(x-xx)+(y-yy)*(y-yy));
    if(dis<dist){
      dist=dis; selcx=cx; selcy=cy;
    }
  }
  //printf("----> c:%u(%u,%u) dist:%f \n",selcy*Npx+selcx,selcx,selcy,dist);
  return(dist<=distmax? DataCols[selcy*Npx+selcx]: NULL);
}

//==============================================================================
// Carga valores interpolados de velocidad para las posiciones de Z indicadas.
//==============================================================================
void JRelaxZoneGridVel::CalcVelTime(double t,unsigned smooth){
  for(unsigned c=0;c<DataColsCount();c++){
    const unsigned offset=Npz*c;
    double *velx=(VelX? VelX+offset: NULL);
    double *velz=(VelZ? VelZ+offset: NULL);
    DataCols[c]->GetVelTime(t,smooth,Npz,PosZ,velx,NULL,velz);
  }
}

//==============================================================================
// Devuelve datos de interpolacion en X.
//==============================================================================
void JRelaxZoneGridVel::GetInterpolationDataX(double posx,unsigned &cx,double &fx)const{
  double dx=(posx>Pxmin? posx-Pxmin: 0);
  cx=unsigned(dx/Dpx);
  if(cx>Npx1){ cx=Npx1; dx=0; } else dx-=Dpx*cx;
  fx=dx/Dpx;
}

//==============================================================================
// Devuelve datos de interpolacion en Y.
//==============================================================================
void JRelaxZoneGridVel::GetInterpolationDataY(double posy,unsigned &cy,double &fy)const{
  double dy=(posy>Pymin? posy-Pymin: 0);
  cy=unsigned(dy/Dpy);
  if(cy>Npy1){ cy=Npy1; dy=0; } else dy-=Dpy*cy;
  fy=dy/Dpy;
}

//==============================================================================
// Devuelve datos de interpolacion en Z.
//==============================================================================
void JRelaxZoneGridVel::GetInterpolationDataZ(double posz,unsigned &cz,double &fz)const{
  double dz=(posz>Pzmin? posz-Pzmin: 0);
  cz=unsigned(dz/Dpz);
  if(cz>Npz1){ cz=Npz1; dz=0; } else dz-=Dpz*cz;
  fz=dz/Dpz;
}

//==============================================================================
// Devuelve la velocidad en un punto.
//==============================================================================
tdouble3 JRelaxZoneGridVel::CalcVelPoint(const tdouble3 &pos)const{
  tdouble3 vel=TDouble3(0);
  //-Obtiene datos de interpolacion en X, Y, Z.
  unsigned cx=0,cy=0,cz=0;
  double fx=0,fy=0,fz=0;
  if(Npx1)GetInterpolationDataX(pos.x,cx,fx);
  if(Npy1)GetInterpolationDataY(pos.y,cy,fy);
  if(Npz1)GetInterpolationDataZ(pos.z,cz,fz);
  const unsigned p000=cy*Npxz+cx*Npz+cz;
  const unsigned p100=(cx<Npx1? p000+Npz: p000);
  const unsigned p001=(cz<Npz1? p000+1:   p000);
  const unsigned p101=(cx<Npx1? p001+Npz: p001);
  const unsigned p010=(cy<Npy1? p000+Npxz: p000);
  const unsigned p110=(cy<Npy1? p100+Npxz: p100);
  const unsigned p011=(cy<Npy1? p001+Npxz: p001);
  const unsigned p111=(cy<Npy1? p101+Npxz: p101);

  //if(Npy==1){//-Solo una columna de datos en Y.
  //  if(Npx==1){//-Solo una columna de datos en X.
  //    //-Interpolacion de velocidad X y Z.
  //    vel.x=fz*VelX[p001]+(1.-fz)*VelX[p000];
  //    if(VelZ)vel.z=fz*VelZ[p001]+(1.-fz)*VelZ[p000];
  //  }
  //  else{//-Varias columnas de datos en X.
  //    //-Interpolacion de velocidad X.
  //    const double v000=fz*VelX[p001]+(1.-fz)*VelX[p000];
  //    const double v100=fz*VelX[p101]+(1.-fz)*VelX[p100];
  //    vel.x=float(fx*(v100-v000)+v000);
  //    //-Interpolacion de velocidad Z.
  //    if(VelZ){
  //      const double v000=fz*VelZ[p001]+(1.-fz)*VelZ[p000];
  //      const double v100=fz*VelZ[p101]+(1.-fz)*VelZ[p100];
  //      vel.z=float(fx*(v100-v000)+v000);
  //    }
  //  }
  //}
  //else{//-Varias columnas de datos en Y.
    //-Interpolacion de velocidad X.
    const double v000=fz*VelX[p001]+(1.-fz)*VelX[p000];
    const double v100=(Npx1? fz*VelX[p101]+(1.-fz)*VelX[p100]: v000);
    const double v010=(Npy1? fz*VelX[p011]+(1.-fz)*VelX[p010]: v000);
    const double v110=(Npy1? fz*VelX[p111]+(1.-fz)*VelX[p110]: v100);
    const double v00=(Npx1? fx*(v100-v000)+v000: v000);
    const double v01=(Npx1? fx*(v110-v010)+v010: v010);
    vel.x=(Npy1? fy*(v01-v00)+v00: v00);
    //-Interpolacion de velocidad Z.
    if(VelZ){
      const double v000=fz*VelZ[p001]+(1.-fz)*VelZ[p000];
      const double v100=(Npx1? fz*VelZ[p101]+(1.-fz)*VelZ[p100]: v000);
      const double v010=(Npy1? fz*VelZ[p011]+(1.-fz)*VelZ[p010]: v000);
      const double v110=(Npy1? fz*VelZ[p111]+(1.-fz)*VelZ[p110]: v100);
      const double v00=(Npx1? fx*(v100-v000)+v000: v000);
      const double v01=(Npx1? fx*(v110-v010)+v010: v010);
      vel.z=(Npy1? fy*(v01-v00)+v00: v00);
    }
  //}
  return(vel);
}

