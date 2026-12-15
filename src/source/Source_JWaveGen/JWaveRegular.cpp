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

#include "JWaveRegular.h"
#include "Functions.h"
#include "FunctionsMath.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <algorithm>


using namespace std;

//##############################################################################
//# JWaveRegular
//##############################################################################
//==============================================================================
// Constantes.
//==============================================================================
//const double JWaveRegular::Gravity=9.81; //-Con 9.8168 los resultados son muy parecidos a los de CACR Wave Calculator.
//==============================================================================
// Constructor.
//==============================================================================
JWaveRegular::JWaveRegular(double gravity,double depth,double waveheight,double waveperiod,double initialphase)
  :Gravity(fabs(gravity)),Depth(depth),WaveHeight(waveheight),WavePeriod(waveperiod)
  ,WaveFreq(1./waveperiod),InitialPhase(initialphase)
{
  ClassName="JWaveRegular";
  Reset();
  ConfigWaveData();
}
//==============================================================================
// Destructor.
//==============================================================================
JWaveRegular::~JWaveRegular(){ 
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWaveRegular::Reset(){
  WaveLength=CteKl=Celerity=CteEle2nd=CteVel2nd=CteDriftX=0;
}

//==============================================================================
// Configures values of wave.
//==============================================================================
void JWaveRegular::ConfigWaveData(){
  WaveLength=CalcWaveLength(Gravity,Depth,WavePeriod);
  CteKl=CalcCteKl(WaveLength);
  Celerity=CalcCelerity(Gravity,Depth,WavePeriod,WaveLength);
  CteEle2nd=CalcCteEle2nd(Depth,0,WaveLength,WaveHeight);
  CteVel2nd=CalcCteVel2nd(Gravity,Depth,WaveHeight,WavePeriod,WaveLength);
  CteDriftX=CalcCteDriftX(Depth,WaveHeight,WavePeriod,WaveLength);
}


//##############################################################################
//# Wave functions.
//##############################################################################
//==============================================================================
// Calcula elevacion del fluido en el intante y posicion indicada.
//==============================================================================
double JWaveRegular::CalcElevation(double time,double initialramp,double x,bool order2)const{
  double ele=0;
  const double t=fmod(time,WavePeriod);
  //const double kl=TWOPI/WaveLength;  //-Wave number.
  const double phase=InitialPhase + TWOPI*t/WavePeriod - CteKl*x;
  ele=WaveHeight/2.*cos(phase);
  if(order2)ele+=CteEle2nd * cos(4.*PI*t/WavePeriod - 2.*CteKl*x + 2.*InitialPhase);   
  //if(order2){//-Codigo sin simplificar
  //  double coth=fmath::coth(kl*Depth);
  //  ele+=(kl*WaveHeight*WaveHeight)/16 * ((3.*coth*coth*coth)-coth) * cos(4.*PI*t/WavePeriod - 2.*kl*x + 2.*InitialPhase);   
  //}      
  //-Aplica rampa inicial.
  if(time<initialramp)ele*=CalcFunRamp(time,initialramp);
  return(ele);
}

//==============================================================================
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
//==============================================================================
tdouble3 JWaveRegular::CalcVelocity(double time,double initialramp,double x,double z,bool order2)const{
  tdouble3 vel=TDouble3(0);
  //-Codigo sin simplificar de Matlab viejo.
  //const double f=WaveFreq;      //-Wave frequency.
  //const double kl=CteKl;  //-Wave number.
  //const double sinhkld=sinh(kl*Depth);
  //const double ce=Celerity; //-1st and 2nd order wave celerity.
  //vel.x= WaveHeight/2.*TWOPI*f*cosh(kl*(Depth+z))*(cos(TWOPI*f*time-kl*x+InitialPhase))/sinhkld;
  //vel.z=-WaveHeight/2.*TWOPI*f*sinh(kl*(Depth+z))*(sin(TWOPI*f*time-kl*x+InitialPhase))/sinhkld;
  //if(order2)vel.x+=3./4.*(PI*WaveHeight/WaveLength)*(PI*WaveHeight/WaveLength)*ce*cosh(2.*kl*(Depth+z))*(cos(4.*PI*f*time-2.*kl*x+2.*InitialPhase))/(sinhkld*sinhkld*sinhkld*sinhkld);
  //if(order2)vel.z-=3./4.*(PI*WaveHeight/WaveLength)*(PI*WaveHeight/WaveLength)*ce*sinh(2.*kl*(Depth+z))*(sin(4.*PI*f*time-2.*kl*x+2.*InitialPhase))/(sinhkld*sinhkld*sinhkld*sinhkld);
  //-Codigo simplificado.
  const double af=WaveHeight/2.*TWOPI*WaveFreq;
  const double at=TWOPI*WaveFreq*time-CteKl*x+InitialPhase;
  const double sinhkld=sinh(CteKl*Depth);
  vel.x= af*cosh(CteKl*(Depth+z))*(cos(at))/sinhkld;
  vel.z=-af*sinh(CteKl*(Depth+z))*(sin(at))/sinhkld;
  if(order2){
    const double az=2.*CteKl*(Depth+z);
    const double ax=2.*(TWOPI*WaveFreq*time-CteKl*x+InitialPhase);
    vel.x+=CteVel2nd*cosh(az)*cos(ax);
    vel.z-=CteVel2nd*sinh(az)*sin(ax);
  }
  //-Aplica rampa inicial.
  if(time<initialramp){
    const double f=CalcFunRamp(time,initialramp);
    vel.x*=f;
    vel.z*=f;
  }
  return(vel);
}

//==============================================================================
// Calcula velocidad drift del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z suponiendo SWL==0.
//==============================================================================
double JWaveRegular::CalcDriftX(double z)const{
  //-Codigo sin simplificar.
  //const double a=PI*WaveHeight/WaveLength;
  //const double si=sinh(2.*PI*Depth/WaveLength);
  //return((a*a)*(WaveLength/(WavePeriod*2.))*cosh(4.*PI*(Depth+z)/WaveLength)/(si*si));
  //-Codigo simplificado.
  return(CteDriftX*cosh(2.*CteKl*(Depth+z)));
}


//##############################################################################
//# Static functions for waves.
//##############################################################################
//==============================================================================
// Calcula longitud de onda (de forma simple).
//==============================================================================
double JWaveRegular::CalcWaveLengthSimple(double gravity,double depth,double period){
  //-Ref: Solucion alternativa Fenton, 1990.
  double len0=(fabs(gravity)*period*period)/TWOPI;
  double len=len0*pow(tanh(pow((TWOPI*depth)/len0,3./4.)),2./3.);
  return(len);
}

//==============================================================================
// Calcula longitud de onda de forma iterativa.
//==============================================================================
double JWaveRegular::CalcWaveLength(double gravity,double depth,double period){
  const double len0=CalcWaveLengthSimple(gravity,depth,period);
  const double a=(fabs(gravity)*period*period)/TWOPI;  //printf("++> a: %.12f\n",a);
  const double b=TWOPI*depth;
  double len1=len0;
  const double errmax=0;//len1*0.00000000001;
  //printf("++> length_init: %.12f (errmax:%.12f)\n",len1,errmax);
  //len1=156.242;
  double dif=len1;
  for(unsigned c=0;c<1000 && fabs(dif)>errmax;c++){
    double len2=a*tanh(b/len1);
    dif=len2-len1;
    //printf("++> length[%u]: %.12f -> %.12f  dif:%.12f\n",c,len1,len2,dif);
    len1+=(dif*0.2);
  }
  //printf("\n++> Final length: %.10f -> %g  dif:%.10f (%f%%)\n",len0,len1,fabs(len0-len1),fabs(len0-len1)/len1*100);
  return(len1);
}

//==============================================================================
// Calcula CteKl value. Wave number.
//==============================================================================
double JWaveRegular::CalcCteKl(double wavelength){
  return(TWOPI/wavelength);
}

//==============================================================================
// Calculates 1st and 2nd order wave celerity. 
//==============================================================================
double JWaveRegular::CalcCelerity(double gravity,double depth,double waveperiod
  ,double wavelength)
{
  const double kl=CalcCteKl(wavelength);
  return(fabs(gravity)*waveperiod/TWOPI*tanh(kl*depth));
}

//==============================================================================
// Calcula CteEle2nd value. 2nd order component for elevation.
//==============================================================================
double JWaveRegular::CalcCteEle2nd(double depth,double fixeddepth,double wavelength
  ,double waveheight)
{
  const double kl=CalcCteKl(wavelength);
  const double coth=fmath::coth(kl*depth);
  const double cte=(kl*waveheight*waveheight)/16 * ((3.*coth*coth*coth)-coth);   
  return(fixeddepth? 0.: cte);//-Formula no valida para fixeddepth!=0.
}

//==============================================================================
// Calcula CteVel2nd value. 2nd order component for velocity.
//==============================================================================
double JWaveRegular::CalcCteVel2nd(double gravity,double depth,double waveheight
  ,double waveperiod,double wavelength)
{
  const double kl=CalcCteKl(wavelength);
  const double sinhkld=sinh(kl*depth);
  const double pihl=PI*waveheight/wavelength;
  const double ce=CalcCelerity(gravity,depth,waveperiod,wavelength);
  return((3./4.*pihl*pihl*ce)/(sinhkld*sinhkld*sinhkld*sinhkld));
}

//==============================================================================
// Calcula CteDriftX value. Constant for DriftX calculation.
//==============================================================================
double JWaveRegular::CalcCteDriftX(double depth,double waveheight,double waveperiod,double wavelength){
  const double kl=CalcCteKl(wavelength);
  const double a=PI*waveheight/wavelength;
  const double si=sinh(kl*depth);
  return((a*a)*(wavelength/(waveperiod*2.))/(si*si));
}

//==============================================================================
// Calcula funcion de rampa inicial.
//==============================================================================
double JWaveRegular::CalcFunRamp(double time,double initialramp){
  //-Ref: ZHAO X. "The initialization of nonlinear water waves in a numerical wave flume", Acta Oceanologica Sinica 2009, Vol.28, No.6, p.93-102.
  if(time<initialramp){
    const double tt=time/initialramp;
    const double tt2=tt*tt;
    return((3.*tt2-8.*tt+6.)*tt2);
  }
  return(1.);
}

//==============================================================================
// Introduce informacion relacionada con Relative-Depth en lines.
//==============================================================================
void JWaveRegular::RelativeDepth(double depth,double wavelength,std::vector<std::string> &lines){
  const double dl=depth/wavelength;
  lines.push_back(fun::PrintStr("Relative depth (d/L): %g  (%s water)",dl,(dl<1./25? "Shallow": (dl<1./2? "Transitional": "Deep"))));
}

//==============================================================================
// Introduce advertencias segun condiciones de ola en lines.
//==============================================================================
void JWaveRegular::WarningCriteria(double depth,double waveheight,double wavelength,std::vector<std::string> &lines){
  //-Ruptura por Breaking for achieved steepness (Miche, 1944)
  //-Ref: MICHE, M., "Mouvements Ondulatoires de la Mer en Profondeur Constante ou Decroissante", Annales des Ponts et Chaussees, 1944, pp. 25-78, 131-164, 270-292, and 369-406.
  if(waveheight/wavelength > 0.142*tanh(TWOPI*depth/wavelength)){
    string tx="*** Warning: Waves breaking for achieved steepness (Miche 1944).";
    tx=tx+" When H/L > 0.142*tanh(2*PI*d/L) according to wave height (H), wave length (L) and depth (d).";
    lines.push_back(tx);
  }
  //-Ruptura por Breaking for depth limitation (McCowan, 1893)
  //-Ref: McCOWAN, J., "On the Solitary Wave", Philosophical Magazine, 5th Series, Vol. 32, No. 194, 1891, pp. 45-58. https://doi.org/10.1080/14786449108621390
  if(waveheight/depth > 0.78){
    string tx="*** Warning: Waves breaking for depth limitation (McCowan 1893).";
    tx=tx+" When H/d > 0.78 according to wave height (H) and depth (d).";
    lines.push_back(tx);
  }
  //-Check for Madsen (1971) theory Madcrit < Madlim.
  //-Ref: O.S. Madsen, On the generation of long waves, J. Geophys. Res. 76(1971) 8672-8683. https://doi.org/10.1029/JC076i036p08672
  const double madlim=8.*PI*PI/3,madcrit=waveheight*wavelength*wavelength/(depth*depth*depth);
  if(madcrit>=madlim){
    string tx="*** Warning: Madsen criterion is not satisfied (Madsen 1971).";
    tx=tx+" When H*L^2/d^3 >= 8*PI^2/3 according to wave height (H), wave length (L) and depth (d).";
    lines.push_back(tx);
  }
}


//##############################################################################
//# Static functions for paddles.
//##############################################################################
//==============================================================================
// Calcula Bisel value (B=H/So). 1st and 2nd order Biesel function.
//==============================================================================
double JWaveRegular::CalcBisel(bool piston,double depth,double variabledraft,double wavelength){
  const double k=(TWOPI/wavelength); //-Wave number.
  const double kh=k*depth;
  const double ctec=(4.*sinh(kh))/(sinh(kh*2.)+kh*2.);
  const double kh0=k*variabledraft;
  //double ret=ctec*(sinh(kh)+sinh(kh0)); //-Piston.
  //double ret=ctec*(sinh(kh)+(cosh(kh0)-cosh(kh))/(kh+kh0)); //-Flap.
  //return(ctec*(piston? (sinh(kh)+sinh(kh0)): sinh(kh)+(cosh(kh0)-cosh(kh))/(kh+kh0)));
  // A raised flap has a fixed sill below the hinge. A hinge at or below the bed moves the full wetted depth.
  const double flapcosh=(variabledraft>0? cosh(kh0): 1.);
  return(ctec*(piston? (sinh(kh)-sinh(kh0)): sinh(kh)+(flapcosh-cosh(kh))/(kh-kh0)));
}

//==============================================================================
// Calcula stroke de paddle.
//==============================================================================
double JWaveRegular::CalcStroke(double height,double bisel,double gainstroke){
  return((height/bisel)*gainstroke);
}

//==============================================================================
// Calcula stroke de paddle.
//==============================================================================
double JWaveRegular::Calc_Stroke(bool piston,double height,double period,double gravity
  ,double depth,double variabledraft,double wavelength,double gainstroke)
{
  const double wlength=(wavelength? wavelength: JWaveRegular::CalcWaveLength(gravity,depth,period));
  const double bisel=CalcBisel(piston,depth,variabledraft,wlength);
  return(CalcStroke(height,bisel,gainstroke));
}


//##############################################################################
//# Other static functions.
//##############################################################################
//==============================================================================
// Calcula datos de olas de una serie de elevacion.
// time_eta={time,elevacion}
//==============================================================================
StWvWavesData* JWaveRegular::CalcWavesData(unsigned ntimes,const tdouble2 *time_eta,unsigned &nwaves){
  unsigned sizedata=1000;
  StWvWavesData* waves=new StWvWavesData[sizedata];
  unsigned count=0;
  bool first=true;
  double hmin=DBL_MAX,hmax=-DBL_MAX;
  double t0=time_eta[0].x;
  double e0=time_eta[0].y;
  for(unsigned ct=0;ct<ntimes;ct++){
    const double t1=time_eta[ct].x;
    const double e1=time_eta[ct].y;
    const bool wavenew=(e0<e1 && e0<=0 && e1>=0);
    if(e0<e1 && e0<=0 && e1>=0){
      const double tini=fmath::InterpolationLinear(0,e0,e1,t0,t1);
      if(!first){
        waves[count].waveperiod=tini-waves[count].timeini;
        waves[count].waveheight=hmax-hmin;
        count++;
        if(count>=sizedata){
          sizedata+=1000;
          StWvWavesData* waves0=waves;
          waves=new StWvWavesData[sizedata];
          memcpy(waves,waves0,sizeof(StWvWavesData)*count);
          delete[] waves0;
        }
      }
      else first=false;
      waves[count].timeini=tini;
      hmin=hmax=e1;
    }
    else{
      if(hmin>e1)hmin=e1;
      if(hmax<e1)hmax=e1;
    }
    t0=t1;
    e0=e1;
  }
  if(!count){ delete[] waves; waves=NULL; }
  nwaves=count;
  return(waves);
}



















