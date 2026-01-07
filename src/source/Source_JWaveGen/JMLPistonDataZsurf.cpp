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

#include "JMLPistonDataZsurf.h"
#include "Functions.h"
#include "JReadCsv.h"
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>

using namespace std;

//==============================================================================
//##############################################################################
//==============================================================================
//==============================================================================
// Constructor.
//==============================================================================
JMLPistonDataZsurf::JMLPistonDataZsurf(){
  ClassName="JMLPistonDataZsurf";
  Times=NULL; PosX=NULL; Zsurf=NULL;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JMLPistonDataZsurf::Reset(){
  FileData="";
  CfgTimeMin=CfgTimeMax=0;
  TimeLast=PosxLast=0;
  AllocMemory(0,0);
}

//==============================================================================
// Allocates memory.
//==============================================================================
void JMLPistonDataZsurf::AllocMemory(unsigned times,unsigned points){  
  TimesCount=PointsPerTime=0;
  delete[] Times;     Times=NULL;
  delete[] PosX;      PosX=NULL;
  delete[] Zsurf;     Zsurf=NULL;
  if(times && points){
    TimesCount=times; PointsPerTime=points;
    Times=new double[TimesCount];
    PosX= new double[PointsPerTime];
    Zsurf=new double[TimesCount*PointsPerTime];
  }
}

//==============================================================================
// Devuelve la memoria reservada en cpu.
//==============================================================================
llong JMLPistonDataZsurf::GetAllocMemoryCpu()const{  
  llong s=0;
  if(Times)s+=sizeof(double)*TimesCount;
  if(PosX) s+=sizeof(double)*PointsPerTime;
  if(Zsurf)s+=sizeof(double)*TimesCount*PointsPerTime;
  return(s);
}

//==============================================================================
// Carga datos de fichero CSV.
//==============================================================================
void JMLPistonDataZsurf::LoadData(std::string file,double tmax,double timedataini){
  Reset();
  FileData=file;
  CfgTimeMin=0; 
  CfgTimeMax=(tmax<0? DBL_MAX: tmax); 
  //printf("--> tmin:%g tmax:%g \n",CfgTimeMin,CfgTimeMax);
  //-Lee datos de fichero.
  JReadCsv csv;
  csv.LoadFile(FileData);
  if(csv.Rows()<5 || csv.Cols(1)<2)Run_ExceptioonFile("No valid data in file",file);
  //printf("--> nrow:%u \n",csv.Rows());

  //-Calcula elementos a cargar del fichero.
  unsigned nrows=csv.Rows();
  unsigned ctini=4,ctlast=nrows;
  for(unsigned c=4;c<nrows;c++){
    double t=csv.GetValueDouble(c,1)-timedataini;
    if(t<=CfgTimeMin)ctini=c;
    if(t<CfgTimeMax)ctlast=c;
  }
  if(ctlast<nrows)ctlast++;
  unsigned nt=ctlast-ctini+1;
  unsigned nx=csv.Cols(1)-1;
  //-Reserva memoria.
  AllocMemory(nt,nx);
  //-Carga posiciones.
  for(unsigned c=0;c<nx;c++)PosX[c]=csv.GetValueDouble(1,c+2);
  //-Carga tiempos y zsurf.
  for(unsigned ct=0;ct<nt;ct++){
    Times[ct]=csv.GetValueDouble(ct+ctini,1)-timedataini;
    for(unsigned cx=0;cx<nx;cx++)Zsurf[ct*PointsPerTime+cx]=csv.GetValueDouble(ct+ctini,cx+2);
  }
  //-Graba datos (Debug).
  //if(0){
  //  ofstream pf;
  //  string filedg="_JMLPistonDataZsurf.csv";
  //  pf.open(filedg.c_str());
  //  if(pf){
  //    pf << "time";
  //    for(unsigned cx=0;cx<PointsPerTime;cx++)pf << ";" << PosX[cx];
  //    pf << endl;
  //    for(unsigned ct=0;ct<TimesCount;ct++){
  //      pf << Times[ct];
  //      for(unsigned cx=0;cx<PointsPerTime;cx++)pf << ";" << Zsurf[ct*PointsPerTime+cx];
  //      pf << endl;
  //    }
  //    if(pf.fail())Run_ExceptioonFile("Failed writing to file.",filedg);
  //    pf.close();
  //  }
  //}
  //GetZsurf(0,19);
  //GetZsurf(0,19.05);
  //GetZsurf(0.1,19.05);
  //GetZsurf(0.1,18);
  //GetZsurf(100,50);
  //GetZsurf(0.1,19.05);
  //printf("---->InterpolationLinear(0,1,2,20,10):%g\n",InterpolationLinear(0,1,2,20,10));
  //Run_Exceptioon("stop...");
}

//==============================================================================
// Devuelve la interpolacion lineal de dos valores.
//==============================================================================
double JMLPistonDataZsurf::InterpolationLinear(double x,double x0,double x1,double v0,double v1)const{
  const double fx=(x-x0)/(x1-x0);
  return(fx*(v1-v0)+v0);
}

//==============================================================================
// Devuelve zsurf para la posicion e instante indicado.
//==============================================================================
double JMLPistonDataZsurf::GetZsurf(double time,double x){
  //-Busca intervalo en el tiempo.
  double tt=Times[TimeLast];
  if(tt>time)for(;Times[TimeLast]>time && TimeLast>0;TimeLast--);
  else if(tt<time)for(;TimeLast+1<TimesCount && Times[TimeLast+1]<time;TimeLast++);
  //-Busca intervalo en la posicion.
  double xx=PosX[PosxLast];
  if(xx>x)for(;PosX[PosxLast]>time && PosxLast>0;PosxLast--);
  else if(xx<x)for(;PosxLast+1<PointsPerTime && PosX[PosxLast+1]<x;PosxLast++);
  unsigned timelast1=(TimeLast+1<TimesCount? TimeLast+1: TimeLast);
  unsigned posxlast1=(PosxLast+1<PointsPerTime? PosxLast+1: PosxLast);
  double t0=Times[TimeLast],t1=Times[timelast1];
  double x0=PosX[PosxLast],x1=PosX[posxlast1];
  //printf("---->[t:%g,x:%g] >> t:(%g - %g)  x:(%g - %g)\n",time,x,t0,t1,x0,x1);
  double vt0x0=Zsurf[TimeLast*PointsPerTime+PosxLast];
  double vt0x1=Zsurf[TimeLast*PointsPerTime+posxlast1];
  double vt1x0=Zsurf[timelast1*PointsPerTime+PosxLast];
  double vt1x1=Zsurf[timelast1*PointsPerTime+posxlast1];
  //-Aplica interpolaciones.
  double vt0=InterpolationLinear(x,x0,x1,vt0x0,vt0x1);
  double vt1=InterpolationLinear(x,x0,x1,vt1x0,vt1x1);
  double v=InterpolationLinear(time,t0,t1,vt0,vt1);
  return(v);
}

/*
//==============================================================================
// Devuelve el tiempo indicado.
//==============================================================================
double JMLPistonDataZsurf::GetTime(unsigned ctime)const{
  if(ctime>=GetTimesCount())Run_Exceptioon("The time requested does not exist.");
  return(Times[ctime]);
}

//==============================================================================
// Devuelve la posicion del punto indicado.
//==============================================================================
double JMLPistonDataZsurf::GetPosz(unsigned ctime,unsigned cpoint)const{
  if(ctime>=GetTimesCount()||cpoint>=GetPointsPerTime())Run_Exceptioon(The time or point requested does not exist.");
  return(PosZ[ctime*GetPointsPerTime()+cpoint]);
}

//==============================================================================
// Devuelve la velocidad del punto indicado.
//==============================================================================
double JMLPistonDataZsurf::GetVel(unsigned ctime,unsigned cpoint)const{
  if(ctime>=GetTimesCount()||cpoint>=GetPointsPerTime())Run_Exceptioon("The time or point requested does not exist.");
  return(Vel[ctime*GetPointsPerTime()+cpoint]);
}

//==============================================================================
// Devuelve valor interpolado de posz maxima para el instante indicado.
//==============================================================================
double JMLPistonDataZsurf::ComputePosZmax(double timevalue){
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
double JMLPistonDataZsurf::VelFondo(double vx,double pz,double fondo,double pz2)const{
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
double JMLPistonDataZsurf::VelFondo2(double vx,double pz,double fondo,double pz2)const{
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
double JMLPistonDataZsurf::ComputeVelTime(unsigned ctime,double posz)const{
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
void JMLPistonDataZsurf::GetVel(unsigned ctime,unsigned np,const double *posz,double *vel,unsigned smooth){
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
void JMLPistonDataZsurf::GetVelTime(double timevalue,unsigned np,const double *posz,double *vel,unsigned smooth){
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
double JMLPistonDataZsurf::ComputeVel(double timevalue,double posz){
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
*/



