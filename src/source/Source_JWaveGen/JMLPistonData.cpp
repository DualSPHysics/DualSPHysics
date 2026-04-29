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

#include "JMLPistonData.h"
#include "JException.h"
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
JMLPistonData::JMLPistonData(){
  ClassName="JMLPistonData";
  Times=NULL; PosZ=NULL; Vel=NULL; VelSmooth=NULL;
  Reset();
}

//==============================================================================
/// Throws exception related to a file from a static method.
//==============================================================================
void JMLPistonData::RunExceptioonStatic(const std::string &srcfile,int srcline
  ,const std::string &method
  ,const std::string &msg,const std::string &file)
{
  throw JException(srcfile,srcline,"JMLPistonData",method,msg,file);
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JMLPistonData::Reset(){
  FileData="";
  CfgTimeMin=CfgTimeMax=0;
  Interpolate=true;
  PosX=PosY=PosZmin=PosZmax=0;
  PointsPerTime=0;
  TimesSize=TimesCount=0;
  delete[] Times;      Times=NULL;
  delete[] PosZ;       PosZ=NULL;
  delete[] Vel;        Vel=NULL;
  delete[] VelSmooth;  VelSmooth=NULL;
  SizeVelSmooth=0;
  Position=0;
}

//==============================================================================
// Devuelve la memoria reservada en cpu.
//==============================================================================
llong JMLPistonData::GetAllocMemoryCpu()const{  
  llong s=0;
  if(Times)s+=sizeof(double)*TimesSize;
  if(PosZ)s+=sizeof(double)*TimesSize*PointsPerTime;
  if(Vel)s+=sizeof(double)*TimesSize*PointsPerTime;
  if(VelSmooth)s+=sizeof(double)*SizeVelSmooth;
  return(s);
}

//==============================================================================
// Redimensiona memoria.
//==============================================================================
void JMLPistonData::ResizeMemory(unsigned ntimes){
  //printf("\nResizeMemory>> %u\n",ntimes);
  Times=fun::ResizeAlloc(Times,TimesCount,ntimes);
  PosZ=fun::ResizeAlloc(PosZ,TimesCount*PointsPerTime,ntimes*PointsPerTime);
  Vel=fun::ResizeAlloc(Vel,TimesCount*PointsPerTime,ntimes*PointsPerTime);
  TimesSize=ntimes;
}

//==============================================================================
// Devuelve posicion X,Y de datos del fichero CSV.
//==============================================================================
tdouble2 JMLPistonData::LoadDataXY(std::string file){
  tdouble2 posxy=TDouble2(0);
  //-Lee datos de fichero.
  unsigned size=0;
  char *data=NULL;
  ifstream pf;
  pf.open(file.c_str(),ios::binary);
  if(pf){
    pf.seekg(0,ios::end);
    size=unsigned(pf.tellg())+1;
    if(size>1024*1024*200)Run_ExceptioonFileSta("The file is too large.",file);
    size=min(size,unsigned(1024));//- Solo lee 1 KB.
    data=new char[size];
    pf.seekg(0,ios::beg);
    pf.read(data,size);
    data[size-1]='\n';
    pf.close();
  }
  else Run_ExceptioonFileSta("Cannot open the file.",file);
  //-Procesa datos leidos.
  if(size){
    unsigned ncols=0;
    unsigned ppos=0,cline=0;
    while(ppos<size){
      //-Selecciona linea.
      string line;
      unsigned c=ppos;
      for(;c<size&&data[c]!='\n';c++);
      if(c<size){
        unsigned cf=c;
        if(cf>ppos&&data[cf-1]=='\r')cf--;
        char aux=data[cf]; data[cf]='\0';
        line=data+ppos;    data[cf]=aux;
        ppos=c+1;
      }
      //-Comprueba linea.
      if(!cline){//-Primera linea: [px:;0.5;py:;0.85]
        string tx=fun::StrSplitValue(";",line,1);
        if(tx.empty())Run_ExceptioonFileSta("The value PosX is invalid.",file);
        posxy.x=atof(tx.c_str());
        tx=fun::StrSplitValue(";",line,3);
        if(tx.empty())Run_ExceptioonFileSta("The value PosY is invalid.",file);
        posxy.y=atof(tx.c_str());
        //printf("++> PosX: %f    PosY: %f\n",PosX,PosY);
      }
      cline++;
    }
  }
  //-Libera memoria.
  delete[] data;
  return(posxy);
}

//==============================================================================
// Carga datos de fichero CSV.
//==============================================================================
void JMLPistonData::LoadData(std::string file,double tmax,double timedataini){
  Reset();
  FileData=file;
  CfgTimeMin=0; 
  CfgTimeMax=(tmax<0? DBL_MAX: tmax); 
  //-Lee datos de fichero.
  unsigned size=0;
  char *data=NULL;
  ifstream pf;
  pf.open(file.c_str(),ios::binary);
  if(pf){
    pf.seekg(0,ios::end);
    size=unsigned(pf.tellg())+1;
    if(size>1024*1024*200)Run_ExceptioonFile("The file is too large.",file);
    data=new char[size];
    pf.seekg(0,ios::beg);
    pf.read(data,size);
    data[size-1]='\n';
    pf.close();
  }
  else Run_ExceptioonFile("Cannot open the file.",file);
  //-Procesa datos leidos.
  if(size){
    PosZmax=-DBL_MAX;
    unsigned ncols=0;
    unsigned ppos=0,cline=0;
    while(ppos<size){
      //-Selecciona linea.
      string line;
      unsigned c=ppos;
      for(;c<size&&data[c]!='\n';c++);
      if(c<size){
        unsigned cf=c;
        if(cf>ppos&&data[cf-1]=='\r')cf--;
        char aux=data[cf]; data[cf]='\0';
        line=data+ppos;    data[cf]=aux;
        ppos=c+1;
      }
      //-Comprueba linea.
      if(!cline){//-Primera linea: [px:;0.5;py:;0.85]
        string tx=fun::StrSplitValue(";",line,1);
        if(tx.empty())Run_ExceptioonFile("The value PosX is invalid.",file);
        PosX=atof(tx.c_str());
        tx=fun::StrSplitValue(";",line,3);
        if(tx.empty())Run_ExceptioonFile("The value PosY is invalid.",file);
        PosY=atof(tx.c_str());
        //printf("++> PosX: %f    PosY: %f\n",PosX,PosY);
      }
      else if(cline==1){//-Segunda linea: [time;pz_0;pz_1;pz_2;pz_3;pz_4;vx_0;vx_1;vx_2;vx_3;vx_4]
        ncols=fun::StrSplitCount(";",line);
        if(ncols<3||!(ncols%2))Run_ExceptioonFile("The number of cols is invalid.",file);
        PointsPerTime=unsigned((ncols-1)/2);
        //printf("++> PointsPerTime: %u\n",PointsPerTime);
        ResizeMemory(SIZEINITIAL);//-Reserva de memoria inicial.
      }
      else if(!line.empty()){//-Resto de lineas: [0;-2.500000E+000;-2.083333E+000;-1.250000E+000;-4.166667E-001;0.000000E+000;0.000000E+000;-3.962424E-003;-3.962424E-003;-3.962424E-003;-3.962424E-003]
        //printf(" %u",cline);
        //-Redimensiona memoria si hace falta.
        if(TimesCount>=TimesSize){
          float uso=float(ppos)/float(size);
          ResizeMemory(unsigned(TimesSize*(1.02f/uso))+10);
        }
        //-Anhade tiempo con sus valores.
        unsigned ptini=TimesCount*PointsPerTime;
        unsigned cv=0;
        string tx=line;
        bool timeok=false;
        while(!tx.empty()){
          string value=fun::StrSplit(";",tx);
          if(value.empty())Run_ExceptioonFile(string("The line ")+fun::UintStr(cline)+" is invalid.",file);
          double v=atof(value.c_str());
          if(!cv){
            v-=timedataini;
            timeok=(CfgTimeMin<=v&&v<=CfgTimeMax);
            if(timeok)Times[TimesCount]=v;
          }
          else if(timeok){
            if(cv<=PointsPerTime)PosZ[ptini+cv-1]=v;
            else if(cv<=PointsPerTime*2)Vel[ptini+cv-1-PointsPerTime]=v;
          }
          cv++;
        }
        if(cv!=ncols)Run_ExceptioonFile(string("The number of values in line ")+fun::UintStr(cline)+" is invalid.",file);
        if(timeok){
          PosZmax=max(PosZmax,PosZ[ptini+PointsPerTime-1]);
          TimesCount++;
        }
        else if(TimesCount)ppos=size;
      }
      cline++;
    }
    if(TimesCount)PosZmin=PosZ[0];
    else PosZmin=PosZmax=0;
    //-Visualiza datos cargados.
    //printf("++> Tiempos leidos:%u\n",cline-2);
    //printf("++> Tiempos cargados:%u\n",TimesCount);
    //if(TimesCount)printf("++> Tiempos inicial y final:%f -> %f\n",Times[0],Times[TimesCount-1]);
  }
  //-Libera memoria.
  delete[] data;
}

//==============================================================================
// Devuelve el tiempo indicado.
//==============================================================================
double JMLPistonData::GetTime(unsigned ctime)const{
  if(ctime>=GetTimesCount())Run_Exceptioon("The time requested does not exist.");
  return(Times[ctime]);
}

//==============================================================================
// Devuelve la posicion del punto indicado.
//==============================================================================
double JMLPistonData::GetPosz(unsigned ctime,unsigned cpoint)const{
  if(ctime>=GetTimesCount()||cpoint>=GetPointsPerTime())Run_Exceptioon("The time or point requested does not exist.");
  return(PosZ[ctime*GetPointsPerTime()+cpoint]);
}

//==============================================================================
// Devuelve la velocidad del punto indicado.
//==============================================================================
double JMLPistonData::GetVel(unsigned ctime,unsigned cpoint)const{
  if(ctime>=GetTimesCount()||cpoint>=GetPointsPerTime())Run_Exceptioon("The time or point requested does not exist.");
  return(Vel[ctime*GetPointsPerTime()+cpoint]);
}

//==============================================================================
// Devuelve valor interpolado de posz maxima para el instante indicado.
//==============================================================================
double JMLPistonData::ComputePosZmax(double timevalue){
  double value=0;
  //-Busca intervalo del instante solicitado.
  double tini=Times[Position];
  double tnext=(Position+1<TimesCount? Times[Position+1]: tini);
  for(;tnext<timevalue&&Position+2<TimesCount;Position++){
    tini=tnext;
    tnext=Times[Position+2];
  }
  //-Calcula posz maxima en el instante indicado.
  if(timevalue<=tini)value=GetPosz(Position,GetPointsPerTime()-1);
  else if(timevalue>=tnext)value=GetPosz(Position+1,GetPointsPerTime()-1);
  else{
    const double tfactor=(timevalue-tini)/(tnext-tini);
    double vini=GetPosz(Position,GetPointsPerTime()-1);
    double vnext=GetPosz(Position+1,GetPointsPerTime()-1);
    value=tfactor*(vnext-vini)+vini;
  }
  return(value);
}

//==============================================================================
// Devuelve velocidad en el intervalo pegado al fondo con velocidad 0.
//==============================================================================
double JMLPistonData::VelFondo(double vx,double pz,double fondo,double pz2)const{
  //-Usa la parabola y=ax^2+fondo donde a=(pz-fondo)/vx^2
  const double a=(pz-fondo)/(vx*vx);
  double vx2=sqrt((pz2-fondo)/a);
  if((vx>=0)!=(vx2>=0))vx2=-vx2;
  //printf("\n **** a:%f  vx2:%f\n",a,vx2);
  return(vx2);
}

//==============================================================================
// Devuelve velocidad en el intervalo pegado al fondo con velocidad 0.
//==============================================================================
double JMLPistonData::VelFondo2(double vx,double pz,double fondo,double pz2)const{
  double df=(pz2-fondo);
  fondo=pz2-(df*5);
  //fondo-=(pz2-fondo)*(pz2-fondo);
  //-Usa la parabola y=ax^2+fondo donde a=(pz-fondo)/vx^2
  const double a=(pz-fondo)/(vx*vx);
  double vx2=sqrt((pz2-fondo)/a);
  if((vx>=0)!=(vx2>=0))vx2=-vx2;
  //printf("\n **** a:%f  vx2:%f\n",a,vx2);
  return(vx2);
}

//==============================================================================
// Devuelve valor interpolado para la posicion indicada.
//==============================================================================
double JMLPistonData::ComputeVelTime(unsigned ctime,double posz)const{
  double value=0;
  //-Busca intervalo de posicion solicitada.
  const unsigned pcount=GetPointsPerTime();
  //printf("--> pcount:%u\n",pcount);
  const double *pz=PosZ+(ctime*pcount);
  const double *vv=Vel+(ctime*pcount);
  if(!Interpolate)value=vv[pcount-1]; //-Normalmente con datos de 1 layer (3 puntos de velocidad) y por tanto el piston se mueve en bloque.
  else{
    unsigned p=0;
    double pini=pz[p];
    double pnext=(p+1<pcount? pz[p+1]: pini);
    for(;pnext<posz&&p+2<pcount;p++){
      pini=pnext;
      pnext=pz[p+2];
    }
    //-Calcula vel en la posz indicada.
    if(posz<=pini)value=vv[p];
    else if(posz>=pnext)value=vv[p+1];
    else{
      const double vini=vv[p];
      const double vnext=vv[p+1];
      if(!vini&&vnext!=0)value=VelFondo2(vnext,pnext,pini,posz);
      else{
        const double tfactor=(posz-pini)/(pnext-pini);
        value=tfactor*(vnext-vini)+vini;
      }
    }
  }
  return(value);
}

//==============================================================================
// Devuelve valor interpolado para las posiciones indicadas.
//==============================================================================
void JMLPistonData::GetVel(unsigned ctime,unsigned np,const double *posz,double *vel,unsigned smooth){
  if(smooth){
    if(np>SizeVelSmooth){
      VelSmooth=fun::ResizeAlloc(VelSmooth,0,np); SizeVelSmooth=np;
    }
    for(unsigned p=0;p<np;p++)VelSmooth[p]=ComputeVelTime(ctime,posz[p]);
    for(unsigned p=0;p<np;p++){
      const unsigned cini=(p>=smooth? p-smooth: 0);
      unsigned cfin=(p+smooth+1<=np? p+smooth+1: np);
      double sum=0;
      for(unsigned c=cini;c<cfin;c++)sum+=VelSmooth[c];
      vel[p]=sum/(cfin-cini);
      //printf("******[%u] %f -> %f --> %f %u\n",p,vel[p],VelSmooth[p],vel[p]-VelSmooth[p],(cfin-cini));
    }
  } 
  else for(unsigned p=0;p<np;p++)vel[p]=ComputeVelTime(ctime,posz[p]);
}

//==============================================================================
// Devuelve valor interpolado para las posiciones indicadas.
//==============================================================================
void JMLPistonData::GetVelTime(double timevalue,unsigned np,const double *posz,double *vel,unsigned smooth){
  //-Busca intervalo del instante solicitado.
  double tini=Times[Position];
  double tnext=(Position+1<TimesCount? Times[Position+1]: tini);
  for(;tnext<timevalue&&Position+2<TimesCount;Position++){
    tini=tnext;
    tnext=Times[Position+2];
  }
  //-Calcula vel en el instante indicado.
  if(timevalue==tini)GetVel(Position,np,posz,vel,smooth);
  else if(timevalue==tnext)GetVel(Position+1,np,posz,vel,smooth);
  else if(tini<timevalue&&timevalue<tnext){
    if(smooth){
      //-Carga velociades (anterior y posterior) suavizadas.
      if(np*2>SizeVelSmooth){
        VelSmooth=fun::ResizeAlloc(VelSmooth,0,np*2); SizeVelSmooth=np*2;
      }
      GetVel(Position,np,posz,VelSmooth,smooth);
      GetVel(Position+1,np,posz,VelSmooth+np,smooth);
      //-Calcula velocidad en timevalue.
      const double tfactor=(timevalue-tini)/(tnext-tini);
      for(unsigned p=0;p<np;p++){
        double vini=VelSmooth[p];
        double vnext=VelSmooth[p+np];
        vel[p]=tfactor*(vnext-vini)+vini;
      }
    }
    else{
      //-Calcula vel sin suavizar.
      const double tfactor=(timevalue-tini)/(tnext-tini);
      for(unsigned p=0;p<np;p++){
        double vini=ComputeVelTime(Position,posz[p]);
        double vnext=ComputeVelTime(Position+1,posz[p]);
        vel[p]=tfactor*(vnext-vini)+vini;
      }
    }
  }
}

//==============================================================================
// Devuelve valor interpolado para el instante y la posicion indicada.
//==============================================================================
double JMLPistonData::ComputeVel(double timevalue,double posz){
  double value=0;
  //-Busca intervalo del instante solicitado.
  double tini=Times[Position];
  double tnext=(Position+1<TimesCount? Times[Position+1]: tini);
  for(;tnext<timevalue&&Position+2<TimesCount;Position++){
    tini=tnext;
    tnext=Times[Position+2];
  }
  //-Calcula vel en el instante indicado.
  if(timevalue==tini)value=ComputeVelTime(Position,posz);
  else if(timevalue==tnext)value=ComputeVelTime(Position+1,posz);
  else if(tini<timevalue&&timevalue<tnext){
    const double tfactor=(timevalue-tini)/(tnext-tini);
    double vini=ComputeVelTime(Position,posz);
    double vnext=ComputeVelTime(Position+1,posz);
    value=tfactor*(vnext-vini)+vini;
  }
  return(value);
}
