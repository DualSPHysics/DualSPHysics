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

#include "JWaveSpeFocused.h"
#include "JWaveSpectrumGpu.h"
#include "JWaveRegular.h"
#include "JWaveDiscretise.h"
#include "OmpDefs.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "Functions.h"
#include "FunctionsMath.h"
#include "JTimeControl.h"
#include "JReadCsv.h"
#include "JSaveCsv2.h"
#include "randomc.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <fstream>
#include <algorithm>

using namespace std;

//##############################################################################
//# JWaveSpeFocused
//##############################################################################
//==============================================================================
// Constructor de objeto.
//==============================================================================
JWaveSpeFocused::JWaveSpeFocused(bool useomp,bool usegpu,JLog2 *log,std::string filename
  ,bool piston,bool jonswap,TpDiscret discret,bool wave2ndorder
  ,double waveheights,double waveperiodp,double gainstroke,double peakcoef
  ,double gravity,double depth,double variabledraft)
  :UseOmp(useomp),UseGpu(usegpu && false),Log(log),FileName(filename)
  ,Piston(piston),Jonswap(jonswap),Discret(discret),Wave2ndOrder(wave2ndorder)
  ,WaveHeights(waveheights),WavePeriodp(waveperiodp),GainStroke(gainstroke),PeakCoef(peakcoef)
  ,Gravity(fabs(gravity)),Depth(depth),VariableDraft(variabledraft)
  ,SqrtGDepth(sqrt(fabs(gravity)/depth))
{
  ClassName="JWaveSpeFocused";
  WaveSigma=NULL;
  WaveKL=NULL;
  WaveFang=NULL;
  WaveAnEta=NULL;  WaveAnMov=NULL;
  Wave2Freq=NULL;  Wave2Do=NULL;  Wave2A1=NULL;  Wave2B1=NULL;
  SizeWaveCoefs=0;  Order2Waves=NULL; Order2CoefsEta=NULL; Order2CoefsPos=NULL;
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JWaveSpeFocused::~JWaveSpeFocused(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWaveSpeFocused::Reset(){
  FocXf=FocPhase=FocPreTime=0;
  FocWavesNum=FocWavesTime=0;
  FocWaveMaxH=FocTf=FocTmin=0;
  FocTimef=0;
  RandomSeed=0;
  FreqMin=FreqMax=0;
  FreeMemoryWaves();
}

//==============================================================================
// Libera memoria de waves basicas.
//==============================================================================
void JWaveSpeFocused::FreeMemoryWaves(){
  WaveCount=0;
  delete[] WaveSigma;     WaveSigma=NULL;
  delete[] WaveKL;        WaveKL=NULL;
  delete[] WaveFang;      WaveFang=NULL;
  delete[] WaveAnEta;     WaveAnEta=NULL;
  delete[] WaveAnMov;     WaveAnMov=NULL;
  delete[] Wave2Freq;     Wave2Freq=NULL;
  delete[] Wave2Do;       Wave2Do=NULL;
  delete[] Wave2A1;       Wave2A1=NULL;
  delete[] Wave2B1;       Wave2B1=NULL;
  delete[] Order2Waves;    Order2Waves=NULL;  
  delete[] Order2CoefsEta; Order2CoefsEta=NULL;  
  delete[] Order2CoefsPos; Order2CoefsPos=NULL;  
  SizeWaveCoefs=0;
}

//==============================================================================
// Libera memoria para waves basicas.
//==============================================================================
void JWaveSpeFocused::AllocMemoryWaves(unsigned wavecount){
  FreeMemoryWaves();
  WaveCount=wavecount;
  try{
    WaveSigma  =new double[WaveCount];
    WaveKL     =new double[WaveCount];
    WaveFang   =new double[WaveCount];
    WaveAnEta  =new double[WaveCount];
    WaveAnMov  =new double[WaveCount];
    Wave2Freq  =new double[WaveCount];
    Wave2Do    =new double[WaveCount];
    Wave2A1    =new double[WaveCount];
    Wave2B1    =new double[WaveCount];
    SizeWaveCoefs=(WaveCount>1? (WaveCount-1)*(WaveCount-1) - (WaveCount-2)*(WaveCount-1)/2: 0);
    Order2Waves   =new StWvOrder2Waves[SizeWaveCoefs];
    Order2CoefsEta=new StWvCoefOrder2e[SizeWaveCoefs];
    Order2CoefsPos=new StWvCoefOrder2x[SizeWaveCoefs];
  }
  catch(const std::bad_alloc){
    Run_Exceptioon("Cannot allocate the requested memory.");
  }
}

//==============================================================================
// Returns number of waves to compute maximum wave height (def=1000 waves).
//==============================================================================
double JWaveSpeFocused::ComputeWaveMaxNum(double waveperiodp,double wmaxnum
  ,double wmaxtime)
{
  if(wmaxnum<=0 && wmaxtime<=0)wmaxnum=1000;
  if(wmaxnum>0)wmaxtime=wmaxnum*(waveperiodp/1.1);
  else         wmaxnum=wmaxtime/(waveperiodp/1.1);
  return(wmaxnum);
}

//==============================================================================
// Returns time to compute maximum wave height (def=1000 waves).
//==============================================================================
double JWaveSpeFocused::ComputeWaveMaxTime(double waveperiodp,double wmaxnum
  ,double wmaxtime)
{
  if(wmaxnum<=0 && wmaxtime<=0)wmaxnum=1000;
  if(wmaxnum>0)wmaxtime=wmaxnum*(waveperiodp/1.1);
  else         wmaxnum=wmaxtime/(waveperiodp/1.1);
  return(wmaxtime);
}

//==============================================================================
// Returns Maximum wave height in the study period.
//==============================================================================
double JWaveSpeFocused::ComputeWaveMaxH(double waveheights,double wmaxnum){
  return(0.706*waveheights*sqrt(log(wmaxnum)));
}

//==============================================================================
// Configura parametros de focused waves (focphase in radians).
//==============================================================================
void JWaveSpeFocused::ConfigFocus(double xf,double fphase,double pretime
  ,double wmaxnum,double wmaxtime)
{
  FocXf=xf;
  FocPhase=fphase; 
  FocPreTime=pretime;
  FocWavesNum =ComputeWaveMaxNum (WavePeriodp,wmaxnum,wmaxtime);
  FocWavesTime=ComputeWaveMaxTime(WavePeriodp,wmaxnum,wmaxtime);
  FocWaveMaxH=ComputeWaveMaxH(WaveHeights,FocWavesNum);
  if(Dg_Print)Log->Printf("ConfigFocus--> FocXf:%g  FocPhase:%g  FocPreTime:%g",FocXf,FocPhase,FocPreTime);
  if(Dg_Print)Log->Printf("ConfigFocus--> FocWavesNum:%f  FocWavesTime:%f  => FocWaveMaxH:%f",FocWavesNum,FocWavesTime,FocWaveMaxH);
}

//==============================================================================
// Crea olas base para generar serie irregular.
//==============================================================================
void JWaveSpeFocused::CreateWaves(unsigned nwaves,unsigned randomseed){
  RandomSeed=(Discret==DISCRET_Random? randomseed: 0);

  //-Reserva memoria para olas basicas.
  AllocMemoryWaves(nwaves);

  //-Discretiza el dominio de frecuencia segun Discret mode y obtiene frecuencia de cada ola.
  JWaveDiscretise wdiscret(Log,Jonswap,Discret,WaveHeights,WavePeriodp,PeakCoef);
  wdiscret.DiscretiseWaves(WaveCount,RandomSeed);
  if(Dg_LoadFreqWaves)wdiscret.DgLoadsFreqWaves();//-DBG:Carga datos de DG_FreqWaves.csv
  FreqMin=wdiscret.GetFreqMin();
  FreqMax=wdiscret.GetFreqMax();
  const double* wavefs=wdiscret.GetWaveFreqSize();
  const double* wavef=wdiscret.GetWaveFreq();
  memcpy(Wave2Freq,wavef,sizeof(double)*WaveCount);

  //-Defines times for focused waves (FocTf, FocTmin, FocTimef).
  CalcFocTimes();

  //-Calcula resto datos de la olas.
  double *wave_se   =new double[WaveCount]; //-Energy according to the frequency.
  double *wave_m1   =new double[WaveCount]; //-1st order Biesel function S/H.
  double m0se=0;  //-0th momentum of the spectrum.
  for(unsigned c=0;c<WaveCount;c++){
    const double fs=wavefs[c];  //WaveFreqSize[]
    const double fi=wavef[c];
    const double se=JWaveDiscretise::CalcFrequencyEnergy(Jonswap,fi,WaveHeights,WavePeriodp,PeakCoef);
    const double sigma=se*fs;
    const double wlen=JWaveRegular::CalcWaveLength(Gravity,Depth,1./fi);
    const double kl=TWOPI/wlen;
    WaveSigma   [c]=sigma;
    WaveKL      [c]=kl;
    WaveFang    [c]=TWOPI*fi;  //-Angular frequency of each linear component.
    wave_se     [c]=se;
    //wave_phase[c]=FocPhase+FocTf*WaveFang[c]-FocXf*kl; 
    //-Compute 1st order Biesel function S/H.
    {
      const double kld=kl*Depth;
      //h0=cond(7); % fix draft for CIEM or CIEMito generation
      const double l=(Piston? DBL_MAX: VariableDraft); //-Piston (l->Inf.) or Flap (l<0, rotation point above the bottom, Sand (1985)
      if(!Piston)Run_Exceptioon("Only piston is supported for focused waves...");
      const double lflap=(Piston? 0: (1.-cosh(kld)) / (kl*(Depth+l)) );
      wave_m1[c]=(4.*(sinh(kld)-sinh(kl*VariableDraft))/(sinh(2.*kld)+2.*kld)) *( sinh(kld) + lflap );
      //m1(m)=(4*(sinh(kL(m)*d)-sinh(kL(m)*h0))/(sinh(2*kL(m)*d)+2*kL(m)*d))*(sinh(kL(m)*d)+(1-cosh(kL(m)*d))/(kL(m)*(d+l))); %1st order Biesel function S/H
    }
    m0se+=sigma;
  }
  FocAmplitude=0.5*FocWaveMaxH/m0se;
  //-Compute coefficients for motion and eta.
  for(unsigned c=0;c<WaveCount;c++){
    WaveAnEta[c]=FocAmplitude*wave_se[c]*wavefs[c];
    WaveAnMov[c]=(WaveAnEta[c]*2./wave_m1[c])*GainStroke; //-stroke=(height/bisel)*gainstroke  
  }
  delete[] wave_se;  wave_se=NULL;
  delete[] wave_m1;  wave_m1=NULL;

  //-Computes values for Subharmonics.
  {
    for(unsigned c=0;c<WaveCount;c++){
      Wave2Do[c]=0.5*WaveFang[c]/PI*sqrt(Depth/Gravity);
      const double phase_foc=FocPhase+FocTf*WaveFang[c]-FocXf*WaveKL[c]; 
      Wave2A1[c]=cos(phase_foc)*WaveAnEta[c];
      Wave2B1[c]=sin(phase_foc)*WaveAnEta[c];
    }
  }

  //-Calcula coeficientes de 2nd orden para cada combinacion de olas.
  ComputeWaveCoefs();

  //-Saves CSV with mov, eta and vel 1st order (DEBUG).
  if(Dg_Print)DgComputeSerie(unsigned(round(FocTimef/0.02)),0.02,false);
  if(Dg_Print)DgComputeSerie(unsigned(round(FocTimef/0.02)),0.02,true);
  //if(Dg_Print)DgComputeSerie(unsigned(round(FocTimef/0.1)),0.1,false);
  //if(Dg_Print)DgComputeSerie(unsigned(round(FocTimef/0.1)),0.1,true);
}

//==============================================================================
// Calcula coeficientes para generacion de 2nd orden.
//==============================================================================
StWvCoefOrder2 JWaveSpeFocused::CalcCoefficientsOrder2(unsigned m,unsigned n)const
{
  StWvCoefOrder2 ret;
  //-Computes coefficients.
  const double* vf=Wave2Freq;
  const double* vomega=WaveFang;
  const double* vkl=WaveKL;
  const double* vd=Wave2Do;
  const double* va1=Wave2A1;
  const double* vb1=Wave2B1;
  const double N=WaveCount;
  const double d=Depth;
  const double l=(Piston? DBL_MAX: VariableDraft); //-Piston (l->Inf.) or Flap (l<0, rotation point above the bottom, Sand (1985)
  const double vrdr=l;
  {
    // for water surface elevation
    const double kL_n=vkl[n], kL_m=vkl[m];
    //printf("kL_n=%f  kL_m=%f\n",kL_n,kL_m);
    const double D_n=vd[n], D_m=vd[m];
    const double pi_2=(PI*PI);
    const double df=vf[n]-vf[m]; //delta_f
    const double dnm=vomega[n]-vomega[m]; //delta_omega
    const double dkL=kL_n-kL_m; //delta_wavenumber
    const double dkLd=dkL*d;
    const double dD=D_n-D_m;
    const double dD_2=(dD*dD);
    const double coth_dk=1./tanh(dkLd);
    const double cosh_dk=cosh(dkLd);

    const double g3=2.*pi_2*dD_2*dkLd;
    const double g2=(dkLd*dD*(kL_n*d*D_m+kL_m*d*D_n)*coth_dk) /(2.*D_m*D_n);
    const double g1=4.*pi_2*D_n*D_m*dkLd*cosh_dk/(cosh(kL_n*d+kL_m*d)-cosh_dk);
    const double gnm=(g1+g2-g3)/(4.*pi_2*dD_2*coth_dk-dkLd)/d;

    const double aa=(va1[m]*va1[n]+vb1[m]*vb1[n]);
    const double bb=(va1[m]*vb1[n]-va1[n]*vb1[m]);

    //for WAVEMAKER displacement
    const double Ldnm=JWaveRegular::CalcWaveLength(Gravity,d,1./df);  //Theorylength((1/df),d);
    const double deltak_nm=TWOPI/Ldnm;

    const double kldsum_n=kL_n+deltak_nm;
    const double kldres_n=kL_n-deltak_nm;
    const double kldsum_m=kL_m+deltak_nm;
    const double kldres_m=kL_m-deltak_nm;
        
    //if vrdr>=0
    double gamma1n=1;
    double gamma2n=1;
    double delta1n=0;
    double delta2n=0;
    double betan=1;
    double betap=1;

    double gamma1m=1;
    double gamma2m=1;
    double delta1m=0;
    double delta2m=0;
    double betam=1;

    double jn_inf=0;
    double jm_inf=0;

    if(vrdr<0){  //else  for FLAP
      gamma1n=cosh((kldsum_n)*vrdr)-(d+vrdr)*(kldsum_n)*sinh((kldsum_n)*vrdr);
      gamma2n=cosh((kldres_n)*vrdr)-(d+vrdr)*(kldres_n)*sinh((kldres_n)*vrdr);
      delta1n=sinh((kldsum_n)*vrdr);
      delta2n=sinh((kldres_n)*vrdr);
      betan=cosh(-kL_n*vrdr);
      betap=cosh(-deltak_nm*vrdr);

      gamma1m=cosh((kldsum_m)*vrdr)-(d+vrdr)*(kldsum_m)*sinh((kldsum_m)*vrdr);
      gamma2m=cosh((kldres_m)*vrdr)-(d+vrdr)*(kldres_m)*sinh((kldres_m)*vrdr);
      delta1m=sinh((kldsum_m)*vrdr);
      delta2m=sinh((kldres_m)*vrdr);
      betam=cosh(-kL_m*vrdr);

      jn_inf=(-cosh(kL_n*d)+betan)/(d+vrdr);
      jm_inf=(-cosh(kL_m*d)+betam)/(d+vrdr);
    }
    const double kL_n_2=(kL_n * kL_n);
    const double kldsum_n_2=(kldsum_n * kldsum_n);
    const double kldsum_m_2=(kldsum_m * kldsum_m);
    const double kldres_n_2=(kldres_n * kldres_n);
    const double kldres_m_2=(kldres_m * kldres_m);
    const double deltak_nm_2=(deltak_nm * deltak_nm);
    const double dkL_2=(dkL * dkL);

    const double pn=0.5*( (sinh( ( kldsum_n )*d )+delta1n)/( kldsum_n )+(sinh( ( kldres_n )*d )+delta2n)/( kldres_n ) );
    const double qn=0.5*( (gamma1n-cosh( ( kldsum_n )*d ))/kldsum_n_2+(gamma2n-cosh( ( kldres_n )*d ))/kldres_n_2);
    const double rn=0.5*( cosh( ( kldsum_n )*d )/( kldsum_n )+cosh( ( kldres_n )*d )/( kldres_n )-2.*kL_n/(kL_n_2-deltak_nm_2));
    const double jn=( cosh( kL_n*d )*sinh( kL_n*d )+( kL_n*d) )*kL_n/( 2.*sinh( kL_n*d )*( kL_n*sinh( kL_n*d )+  jn_inf  ));
    const double in_inf=(vrdr>=0? 0: qn/(d+vrdr)+rn/(kL_n*(d+vrdr)) );
    const double in=vomega[n]*kL_n*(pn + in_inf )/(2.0*sinh(kL_n*d));

    const double pm=0.5*( (sinh( ( kldsum_m )*d )+delta1m)/( kldsum_m )+(sinh( ( kldres_m )*d )+delta2m)/( kldres_m ) );
    const double qm=0.5*( (gamma1m-cosh( ( kldsum_m )*d ))/kldsum_m_2+(gamma2m-cosh( ( kldres_m )*d ))/kldres_m_2);
    const double rm=0.5*( cosh( ( kldsum_m )*d )/( kldsum_m )+cosh( ( kldres_m )*d )/( kldres_m )-2.*kL_m/(kL_n_2-deltak_nm_2));
    const double jm=( cosh( kL_m*d )*sinh( kL_m*d )+( kL_m*d) )*kL_m/( 2.*sinh( kL_m*d )*( kL_m*sinh( kL_m*d )+  jm_inf  ));
    const double im_inf=(vrdr>=0? 0: qm/(d+vrdr)+rm/(kL_m*(d+vrdr)) );
    const double im=vomega[m]*kL_m*(pm + im_inf )/(2.0*sinh(kL_m*d));

    const double knm_inf=(vrdr>=0? 0: (-cosh(deltak_nm*d)+betap)/(d+vrdr) );
    const double knm=deltak_nm_2/( dnm*(deltak_nm*sinh( deltak_nm*d )+  knm_inf  ));
    const double a11=dkLd+deltak_nm*d;
    const double b11=dkLd-deltak_nm*d;

    const double f12=knm*(im*jn+in*jm);
    const double f11_inf=(vrdr>=0? 0: (-cosh(deltak_nm*d)+betap)/(d+vrdr) );
    const double f11=gnm*deltak_nm_2*( ( dkL-deltak_nm )*sinh(a11)+( dkL+deltak_nm )*sinh(b11))/( 2.*( dkL_2-deltak_nm_2 )*sinh(dkLd)*(deltak_nm*sinh( deltak_nm*d )+  f11_inf  ));
    const double f1=f11+f12;

    //const double rtt=dnm * tt;
    //const double rttx=rtt - xx * dkL;
    //const double reta=(gnm*aa*cos(rttx)+gnm*bb*sin(rttx));
    //const double rmov=(f1*( aa*sin(rtt) - bb*cos(rtt) ));

    ret.aa=aa;
    ret.bb=bb;
    ret.dnm=dnm;
    ret.f1=f1;
    ret.gnm=gnm;
    ret.dkl=dkL;
  }
  return(ret);
}

//==============================================================================
// Calcula coeficientes para todas las combinaciones.
//==============================================================================
void JWaveSpeFocused::ComputeWaveCoefs(){
  Log->Print("**Computing coefficients for focused waves (2nd order).");
  //-Calcula interacciones de olas en Order2Waves[].
  if(WaveCount>65530)Run_Exceptioon("Number of waves is too high (maximum is 65530).");
  {
    unsigned cww=0;
    for(unsigned m=0;m<WaveCount;m++){
      for(unsigned n=m+1;n<WaveCount;n++,cww++){ 
        Order2Waves[cww].wave1=word(m);
        Order2Waves[cww].wave2=word(n);
      }
    }
    if(cww!=SizeWaveCoefs)Run_Exceptioon("Number of wave combinations is invalid.");
  }
  //-Calcula coeficientes para olas de 2nd orden.
  //if(UseOmp)Log->Printf("Threads for parallel execution: %d\n",omp_get_max_threads());
  //JTimer timer; timer.Start();  
  if(UseOmp && omp_get_max_threads()>1){
    //-Crea array de contadores.
    const int threads=omp_get_max_threads();
    const int ompstride=10;
    const int ompsize=threads*ompstride;
    int* thnum=new int[ompsize];
    memset(thnum,0,sizeof(int)*ompsize);
    JTimeControl tc(5,60);
    int ntot=0;
    const int nc=int(SizeWaveCoefs);
    #pragma omp parallel for schedule (static)
    for(int cww=0;cww<nc;cww++){
      const StWvOrder2Waves ww=Order2Waves[cww];
      const StWvCoefOrder2 coef=CalcCoefficientsOrder2(ww.wave1,ww.wave2);
      StWvCoefOrder2e ceta;
      ceta.dnm=coef.dnm;
      ceta.dkl=coef.dkl;
      ceta.aagnm=coef.aa*coef.gnm;
      ceta.bbgnm=coef.bb*coef.gnm;
      Order2CoefsEta[cww]=ceta;
      StWvCoefOrder2x cpos;
      cpos.dnm=coef.dnm;
      cpos.aaf1=coef.aa*coef.f1;
      cpos.bbf1=coef.bb*coef.f1;
      Order2CoefsPos[cww]=cpos;
      const int cth=omp_get_thread_num()*ompstride;
      thnum[cth]++;
      if(!cth && tc.CheckTime()){
        ntot=0;
        #pragma omp critical
        {
          for(int c=0;c<threads;c++)ntot+=thnum[c*ompstride];
        }
        Log->Print(string("  ")+tc.GetInfoFinish(double(ntot)/double(SizeWaveCoefs)));
      }
    }
    delete[] thnum;
  }
  else{
    JTimeControl tc(5,60);
    for(unsigned cww=0;cww<SizeWaveCoefs;cww++){
      const StWvOrder2Waves ww=Order2Waves[cww];
      const StWvCoefOrder2 coef=CalcCoefficientsOrder2(ww.wave1,ww.wave2);
      StWvCoefOrder2e ceta;
      ceta.dnm=coef.dnm;
      ceta.dkl=coef.dkl;
      ceta.aagnm=coef.aa*coef.gnm;
      ceta.bbgnm=coef.bb*coef.gnm;
      Order2CoefsEta[cww]=ceta;
      StWvCoefOrder2x cpos;
      cpos.dnm=coef.dnm;
      cpos.aaf1=coef.aa*coef.f1;
      cpos.bbf1=coef.bb*coef.f1;
      Order2CoefsPos[cww]=cpos;
      //if(tc.CheckTime())Log->Print(string("  ")+tc.GetInfoFinish(double(cww)/double(SizeWaveCoefs)));
    }
  }
  //timer.Stop();
  //if(UseOmp)printf("\nTime of operation: %.3f sec. (%d threads)\n",timer.GetSecs(),omp_get_max_threads());
  //else      printf("\nTime of operation: %.3f sec.\n",timer.GetSecs());
  //Run_Exceptioon("Stop");
}

//==============================================================================
// Defines times for focused waves (FocTf, FocTmin, FocTimef).
// The wave will focus in FocXf at time final FocTf calculated as the time 
// needed for the shortest wave component to reach FocXf.
//==============================================================================
void JWaveSpeFocused::CalcFocTimes(){
  const double ratio=FreqMax*WavePeriodp;
  const double lfmax=JWaveRegular::CalcWaveLength(Gravity,Depth,1./FreqMax);
  const double Tmax=1./FreqMax;
  const double cgmin=0.5*lfmax/Tmax*(1.+(4.*PI*Depth/lfmax)/sinh(4.*PI*Depth/lfmax)); //-Celeridad de ola mas lenta.
  FocTf=FocXf/cgmin+FocPreTime;     //-Time needed for the shortest wave component to reach FocXf.
  const double lfmin=JWaveRegular::CalcWaveLength(Gravity,Depth,1./FreqMin);
  const double Tmin=1./FreqMin;
  const double cgmax=0.5*lfmin/Tmin*(1.+(4.*PI*Depth/lfmin)/sinh(4.*PI*Depth/lfmin));
  FocTmin=FocXf/cgmax; //-Mminimum time related to the fastest wave in the group.
  FocTimef=FocTf+FocTmin*5;
  if(Dg_Print)Log->Printf("FocCalcTimes--> FocTf:%f   FocTmin:%f  FocTimef:%f\n",FocTf,FocTmin,FocTimef);
}

//==============================================================================
// Calcula posicion de paddle en el intante indicado.
// (Version corregida para olas de 2nd orden)
//==============================================================================
double JWaveSpeFocused::CalcPosition(double time,bool order2)const{
  const double flapdepth=Depth+VariableDraft;
  double ssum=0;
  if(!order2){
    if(Piston)for(unsigned c=0;c<WaveCount;c++)ssum-=(      (0.5*WaveAnMov[c])            *sin(-WaveKL[c]*FocXf - WaveFang[c]*(time-FocTf) + FocPhase));
    else      for(unsigned c=0;c<WaveCount;c++)ssum-=( atan((0.5*WaveAnMov[c])/flapdepth) *sin(-WaveKL[c]*FocXf - WaveFang[c]*(time-FocTf) + FocPhase));
  }
  else{
    double e1=0;
    if(Piston)for(unsigned c=0;c<WaveCount;c++)e1-=(      (0.5*WaveAnMov[c])            *sin(-WaveKL[c]*FocXf - WaveFang[c]*(time-FocTf) + FocPhase));
    else      for(unsigned c=0;c<WaveCount;c++)e1-=( atan((0.5*WaveAnMov[c])/flapdepth) *sin(-WaveKL[c]*FocXf - WaveFang[c]*(time-FocTf) + FocPhase));
    double e2=0;
    if(UseOmp){
      const int n=int(SizeWaveCoefs);
      #pragma omp parallel for schedule (static) reduction(+:e2)
      for(int cww=0;cww<n;cww++){
        const StWvCoefOrder2x &coef=Order2CoefsPos[cww];
        const double v=coef.dnm*time;
        e2+=coef.aaf1*sin(v) - coef.bbf1*cos(v);
      }
    }
    else{
      for(unsigned cww=0;cww<SizeWaveCoefs;cww++){
        const StWvCoefOrder2x &coef=Order2CoefsPos[cww];
        const double v=coef.dnm*time;
        e2+=coef.aaf1*sin(v) - coef.bbf1*cos(v);
      }
    }
    ssum=e1+e2;
  }
  return(ssum);
}

//==============================================================================
// Calcula elevacion del fluido en el intante indicado y posicion indicada.
// (Version corregida para olas de 2nd orden)
//==============================================================================
double JWaveSpeFocused::CalcElevation(double time,double x,bool order2)const{
  //-Computes 1st order component.
  double eta1=0;
  for(unsigned c=0;c<WaveCount;c++){
    eta1+= WaveAnEta[c] * cos( WaveKL[c] * (x-FocXf) - WaveFang[c] * (time-FocTf) + FocPhase );
  }
  //-Computes 2nd order components.
  double eta2=0;
  if(order2){
    if(UseOmp){
      const int n=int(SizeWaveCoefs);
      #pragma omp parallel for schedule (static) reduction(+:eta2)
      for(int cww=0;cww<n;cww++){
        const StWvCoefOrder2e &coef=Order2CoefsEta[cww];
        const double v=coef.dnm*time-x*coef.dkl;
        eta2+=coef.aagnm*cos(v) + coef.bbgnm*sin(v); 
      }
    }
    else{
      for(unsigned cww=0;cww<SizeWaveCoefs;cww++){
        const StWvCoefOrder2e &coef=Order2CoefsEta[cww];
        const double v=coef.dnm*time-x*coef.dkl;
        eta2+=coef.aagnm*cos(v) + coef.bbgnm*sin(v); 
      }    
    }
  }
  return(eta1+eta2);
}

//==============================================================================
// Calcula velocidad del fluido en una posicion concreta.
// x es la distacia al punto de generacion y z la distancia al fondo.
// Version corregida del 01-10-2022
//==============================================================================
tdouble3 JWaveSpeFocused::CalcVelocity(double time,double x,double z,bool order2)const{
  tdouble3 vel1=TDouble3(0),vel2=TDouble3(0);
  //-Computes velocity 1st order.
  const double tt=time-FocTf;    // =timef(j)-tf
  const double xx=x-FocXf;       // =xff-xf
  const double depthz=Depth+z;   // =d+z_v_xf
  for(unsigned c=0;c<WaveCount;c++){
    const double kl=WaveKL[c];
    const double fnf=cosh(kl*depthz)/sinh(kl*Depth);
    const double fng=sinh(kl*depthz)/sinh(kl*Depth);
    const double sigma=WaveSigma[c];  // =df.*Se
    const double omega=WaveFang[c];
    vel1.x+=(sigma*fnf*omega * cos(xx*kl+omega*tt+FocPhase));
    vel1.z-=(sigma*fng*omega * sin(xx*kl+omega*tt+FocPhase));
    //u_1FOCxf_zxf(j,1)= Am*sum((df.*Se.*(cosh(kL*(d+z_v_xf))./sinh(kL*d)).*omega.*cos((xff-xf)*kL+omega*(timef(j)-tf)+PH)),2); %horizontal velocity at wave focus location
    //w_1FOCxf_zxf(j,1)=-Am*sum((df.*Se.*(sinh(kL*(d+z_v_xf))./sinh(kL*d)).*omega.*sin((xff-xf)*kL+omega*(timef(j)-tf)+PH)),2); %horizontal velocity at wave focus location
  }
  vel1.x*=FocAmplitude;
  vel1.z*=FocAmplitude;
  //-Computes velocity 2nd order.
  if(order2){
    const double eta2=CalcElevation(time,x,true)-CalcElevation(time,x,false);
    vel2.x=eta2*SqrtGDepth;
  }
  return(vel1+vel2);
}

//==============================================================================
// Genera CSV con wave energy density spectra de un rango de frecuencias.
//==============================================================================
void JWaveSpeFocused::SaveCsvEnergy(std::string file){
  JWaveDiscretise wdiscret(Log,Jonswap,Discret,WaveHeights,WavePeriodp,PeakCoef);
  wdiscret.DiscretiseWaves(WaveCount,RandomSeed);
  if(Dg_LoadFreqWaves)wdiscret.DgLoadsFreqWaves();//-DBG:Carga datos de DG_FreqWaves.csv
  wdiscret.SaveCsvEnergy(file);
}

//==============================================================================
// Genera CSV con movimiento, elevacion y velocidad de la serie de olas.
//==============================================================================
void JWaveSpeFocused::DgComputeSerie(unsigned ndt,double dt,bool order2){
  if(order2)return;
  const int nth=(UseOmp? omp_get_max_threads(): 1);
  if(0){
    Log->Printf("**Computing motion and elevation for performance test (ndt:%u dt:%f order:%d).",ndt,dt,(order2? 2: 1));
    tdouble2 *data=new tdouble2[ndt];
    JTimer timer; timer.Start();
    for(unsigned ct=0;ct<ndt;ct++){
      const double t=dt*ct;
      const double pos2=CalcPosition(t,order2);
      const double eta2=CalcElevation(t,0,order2);
      data[ct]=TDouble2(pos2,eta2);
    }
    timer.Stop();
    Log->Printf("---> Time of operation: %.3f sec. (%d threads)\n",timer.GetSecs(),nth);
    delete[] data; data=NULL;
  }
  else{
    const int order=(order2? 2: 1);
    if(1){
      const double xf=FocXf,x0=0,xc=3.02;
      Log->Printf("**Computing motion and elevation order-%d ndt:%u dt:%g t:%g xf:%g x0:%g xc:%g",order,ndt,dt,dt*(ndt-1),xf,x0,xc);
      const string file=(order2? "DG_FOC_Eta_o2.csv": "DG_FOC_Eta.csv");
      jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
      scsv.SetHead();
      scsv << "Time [s]" << "Pos [m]"
        << fun::PrintStr("Eta_x0=%.2f",x0)
        << fun::PrintStr("Eta_xc=%.2f",xc)
        << fun::PrintStr("Eta_xf=%.2f",xf) << jcsv::Endl();
      scsv.SetData();
      JTimer timer; timer.Start();
      for(unsigned ct=0;ct<ndt;ct++){
        //printf("%d ",ct);
        const double t=dt*ct;
        scsv << t << CalcPosition(t,order2) 
          << CalcElevation(t,x0,order2) 
          << CalcElevation(t,xc,order2) 
          << CalcElevation(t,xf,order2) << jcsv::Endl();
      }
      timer.Stop();
      Log->Printf("---> Time of motion-eta order-%d: %.3f sec. (%d threads)\n",order,timer.GetSecs(),nth);
      //printf("\n");
      scsv.SaveData(true);
    }
    //-Saves CSV with vel 1st order (DEBUG).
    if(1){
      const double xv=0,z0=0,z1=-0.33125,z2=-0.6625;
      Log->Printf("**Computing velocity order-%d ndt:%u dt:%g t:%g x:%g z0:%g z1:%g z2:%g",order,ndt,dt,dt*(ndt-1),xv,z0,z1,z2);
      const string file=(order2? "DG_FOC_Vel_o2.csv": "DG_FOC_Vel.csv");
      jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
      scsv.SetHead();
      scsv << "Time [s]" << fun::PrintStr("vx_z=%.2f",z0) << fun::PrintStr("vx_z=%.2f",z1) << fun::PrintStr("vx_z=%.2f",z2);
      scsv               << fun::PrintStr("vz_z=%.2f",z0) << fun::PrintStr("vz_z=%.2f",z1) << fun::PrintStr("vz_z=%.2f",z2) << jcsv::Endl();
      scsv.SetData();
      JTimer timer; timer.Start();
      for(unsigned ct=0;ct<ndt;ct++){
        const double t=dt*ct;
        //const tdouble3 v0=CalcVelocityOld(t,xv,z0,order2);
        //const tdouble3 v1=CalcVelocityOld(t,xv,z1,order2);
        //const tdouble3 v2=CalcVelocityOld(t,xv,z2,order2);
        const tdouble3 v0=CalcVelocity(t,xv,z0,order2);
        const tdouble3 v1=CalcVelocity(t,xv,z1,order2);
        const tdouble3 v2=CalcVelocity(t,xv,z2,order2);
        scsv << t << v0.x << v1.x << v2.x << v0.z << v1.z << v2.z << jcsv::Endl();
      }
      timer.Stop();
      Log->Printf("---> Time of velocity order-%d: %.3f sec. (%d threads)\n",order,timer.GetSecs(),nth);
      scsv.SaveData(true);
    }
  }
}

