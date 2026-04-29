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

#include "JWaveDiscretise.h"
#include "JLog2.h"
#include "JAppInfo.h"
#include "Functions.h"
#include "JSaveCsv2.h"
#include "JReadCsv.h"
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
//# JWaveDiscretise
//##############################################################################
//==============================================================================
// Constructor de objeto.
//==============================================================================
JWaveDiscretise::JWaveDiscretise(JLog2 *log,bool jonswap,TpDiscret discret
  ,double waveheights,double waveperiodp,double peakcoef)
  :Log(log),Jonswap(jonswap),Discret(discret)
  ,WaveHeights(waveheights),WavePeriodp(waveperiodp),PeakCoef(peakcoef)
{
  ClassName="JWaveDiscretise";
  WaveFreqSize=NULL;
  WaveFreq=NULL;
  Reset();
}

//==============================================================================
// Destructor.
//==============================================================================
JWaveDiscretise::~JWaveDiscretise(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWaveDiscretise::Reset(){
  RandomSeed=0;
  FreqMin=FreqMax=0;
  FreeMemoryWaves();
}

//==============================================================================
// Libera memoria de waves basicas.
//==============================================================================
void JWaveDiscretise::FreeMemoryWaves(){
  WaveCount=0;
  delete[] WaveFreqSize;  WaveFreqSize=NULL;
  delete[] WaveFreq;      WaveFreq=NULL;
}

//==============================================================================
// Libera memoria para waves basicas.
//==============================================================================
void JWaveDiscretise::AllocMemoryWaves(unsigned wavecount){
  FreeMemoryWaves();
  WaveCount=wavecount;
  WaveFreqSize=new double[WaveCount];
  WaveFreq    =new double[WaveCount];
}

//==============================================================================
// Calcula energia para una frecuencia segun Jonswap o Pierson-Mmoskowitz spectrum.
//==============================================================================
double JWaveDiscretise::CalcFrequencyEnergy(bool jonswap,double freq
  ,double waveheights,double waveperiodp,double peakcoef)
{
  if(jonswap){//-JONSWAP spectrum.
    const double alfa=0.0624/(0.23+0.0336*peakcoef-(0.185/(1.9+peakcoef)));
    const double fp=1./waveperiodp;
    const double sigma=(freq<=fp? 0.07: 0.09);
    const double beta=exp(-(freq-fp)*(freq-fp)/(2*sigma*sigma*fp*fp));
    const double hs2=waveheights*waveheights;
    const double fp4=fp*fp*fp*fp;
    const double fi5=1/(freq*freq*freq*freq*freq);
    const double fpi=fp/freq;
    const double fpi4=fpi*fpi*fpi*fpi;
    return(freq? (alfa*hs2*fp4*fi5*pow(peakcoef,beta)*exp(-5./4*fpi4)): 0);
  }
  else{//-Pierson-Mmoskowitz spectrum.
    const double fp=1./waveperiodp;
    const double hs2=waveheights*waveheights;
    const double fp4=fp*fp*fp*fp;
    const double fi5=1/(freq*freq*freq*freq*freq);
    const double fpi=fp/freq;
    const double fpi4=fpi*fpi*fpi*fpi;
    return(freq? (5./16*hs2*fp4*fi5*exp(-5./4*fpi4)): 0);
  }
}

//==============================================================================
// Calcula rango de frecuencias a procesar.
//==============================================================================
void JWaveDiscretise::CalcFrequecyRange(double &freqmin,double &freqmax)const{
  const double fs=5;       //-Valor maximo de frecuencia a tener en cuenta.
  const unsigned nfs=1000; //-Numero de partes en que se divide fs.
  //-Genera CSV con wave energy density spectra.
  //SaveCsvEnergyOld(FileName+"_dg_EnergyFtot.csv",0,fs,nfs);
  //-Calcula rango de frecuencias a procesar.
  const double wavefreqp=1./WavePeriodp;
  const double energyp=CalcFrequencyEnergy(Jonswap,wavefreqp,WaveHeights,WavePeriodp,PeakCoef); //-Energia para frecuencia pico.
  //printf("-->frequency_p:%15.7E\n",wavefreqp);
  //printf("-->energy_p:%15.7E\n",energyp);
  double fstart=0,fstop=wavefreqp;
  {
    const double elimit=0.01*energyp;
    const double df=fs/nfs;
    for(unsigned c=0;c<=nfs;c++){
      const double fi=df*c;
      double energy=CalcFrequencyEnergy(Jonswap,fi,WaveHeights,WavePeriodp,PeakCoef);
      if(fi<wavefreqp){
        if(energy<=elimit)fstart=fi;
      }
      else{
        if(energy>=elimit)fstop=fi;
      }
    }
  }
  //printf("--> fstart:%f  fstop:%f\n",fstart,fstop);
  //fstart=0.6; fstop=2;
  //printf("-->fstart:%f  fstop:%f\n",fstart,fstop);
  freqmin=fstart; freqmax=fstop;
}

//==============================================================================
// Discretiza el dominio de frecuencia segun Discret mode.
//==============================================================================
void JWaveDiscretise::DiscretiseWaves(unsigned nwaves,unsigned randomseed){
  //-Calcula rango de frecuencias a procesar.
  CalcFrequecyRange(FreqMin,FreqMax);
  //SaveCsvEnergyOld(FileName+"_Energy.csv",FreqMin,FreqMax,400);

  //-Reserva memoria para olas basicas.
  AllocMemoryWaves(nwaves);
 
  //-Discretiza el dominio de frecuencia en intervalos iguales (Discretizacion regular).
  const double af=(FreqMax-FreqMin)/WaveCount;
  if(Discret==DISCRET_Regular || Discret==DISCRET_Random || Discret==DISCRET_Stretched){
    for(unsigned c=0;c<WaveCount;c++)WaveFreqSize[c]=af;
    //-Introduce reajuste aleatorio (Discretizacion random).
    if(Discret==DISCRET_Random){
      RandomSeed=randomseed;
      CRandomMersenne RanGen(RandomSeed);
      for(unsigned c=0;c<WaveCount;c++)RanGen.Random(); //-Obtiene primeros valores para mantener compatibilidad con versiones anteriores.
      for(unsigned c=0;c<WaveCount-1;c++){
        const double df=af*(RanGen.Random()-0.5);
        WaveFreqSize[c]+=df;
        WaveFreqSize[c+1]-=df;
      }
    }
    //-Divide en intervalos con la misma energia pero fijando un tamanho maximo de 2x af.
    if(Discret==DISCRET_Stretched){
      const unsigned af_res=100;
      const unsigned ne=WaveCount*af_res;
      const double afe=(FreqMax-FreqMin)/ne;
      double *energy=new double[ne];
      //-Calcula energia en intervalos de frecuencia.
      double ene0=CalcFrequencyEnergy(Jonswap,FreqMin,WaveHeights,WavePeriodp,PeakCoef);
      for(unsigned ce=0;ce<ne;ce++){
        const double fi=FreqMin+afe*(ce+1);
        const double ene=CalcFrequencyEnergy(Jonswap,fi,WaveHeights,WavePeriodp,PeakCoef);
        energy[ce]=(ene0+ene)/2; 
        ene0=ene;
      }

      //-Inicia distribucion en intervalos de igual energia.
      unsigned emin=0,emax=ne-1;         //-Intervalo de energy[] sin asignar.
      unsigned wmin=0,wmax=WaveCount-1;  //-Intervalo de waves[] sin dimension.
      double sumenergy=0;                //-Suma energia de intervalos restantes.
      while(wmax>wmin){
        //Log->Printf("waves: %u - %u ",wmin,wmax);
        //Log->Printf("esteps: %u - %u ",emin,emax);
        //-Calcula suma de energia y establece cantidad por wave.
        const unsigned nwaves=wmax-wmin+1;
        if(nwaves==WaveCount || (nwaves%10)==0){//-Actualiza sumenergy en la 1st iteracion y despues cada 10 iteraciones.
          sumenergy=0;
          for(unsigned ce=emin;ce<=emax;ce++)sumenergy+=energy[ce];
        }
        const double ewave=sumenergy/nwaves;
        const unsigned af_max=af_res*2; //-Doble del tamanho regular.
        const unsigned nmaximum=min(af_max,(emax-emin+1)-(nwaves-1));
        //Log->Printf("nwaves:%u  ewave:%g  nmaximum:%u",nwaves,ewave,nmaximum);
        //-Busca intervalo por la izquierda.
        unsigned nleft=0;
        double eleft=0;
        for(unsigned ce=emin;ce<=emax&&nleft<nmaximum&&eleft<ewave;ce++){ nleft++; eleft+=energy[ce]; }
        //-Busca intervalo por la derecha.
        unsigned nright=0;
        double eright=0;
        for(unsigned ce=emax;ce>=emin&&nright<nmaximum&&eright<ewave;ce--){ nright++; eright+=energy[ce]; }
        //-Selecciona intervalo con menor energia.
        //Log->Printf("left  -> n:%u e:%g",nleft,eleft);
        //Log->Printf("right -> n:%u e:%g",nright,eright);
        if(eleft<=eright){
          WaveFreqSize[wmin]=afe*nleft; wmin++; emin+=nleft;
          sumenergy-=eleft;
          //Log->Printf("--> wavefreqsize[%u]:%f n:%u (%f)",wmin-1,wavefreqsize[wmin-1],nleft,eleft);
        }
        else{
          WaveFreqSize[wmax]=afe*nright; wmax--; emax-=nright;
          sumenergy-=eright;
          //Log->Printf("--> wavefreqsize[%u]:%f n:%u (%f)",wmax+1,wavefreqsize[wmax+1],nright,eright);
        }
      }
      //-Asigna dimension restante a ultima wave.
      //Log->Printf("esteps: %u - %u ",emin,emax);
      WaveFreqSize[wmin]=afe*(emax-emin+1);
      //Log->Printf("--> wavefreqsize[%u]:%f n:%u",wmin,wavefreqsize[wmin],(emax-emin+1));
      //-Libera memoria.
      delete[] energy;
    }

    //-Calcula frecuencias centradas (wavefang[]) a partir wavefreqsize[].
    double fs0=0;
    for(unsigned c=0;c<WaveCount;c++){
      const double fs=WaveFreqSize[c];
      WaveFreq[c]=FreqMin+fs0+fs/2;
      fs0+=fs;
    }
  }
  else if(Discret==DISCRET_CosStretched){
    const double dw=(FreqMax-FreqMin)/WaveCount;
    const double wp=1./WavePeriodp;
    double *ff=new double[WaveCount];
    //-Calcula valores intermedios entre FreqMin y FreqMax, ambos incluidos.
    const double dis=(FreqMax-FreqMin)/(WaveCount-1);
    for(unsigned c=0;c<WaveCount;c++)ff[c]=FreqMin+dis*c;
    //-Selecciona valor pico.
    unsigned kind=0;
    for(unsigned r=0;r<WaveCount && ff[r]<wp;r++)kind=r;
    delete[] ff; ff=NULL;
    //-Calcula constantes.
    const double r1=wp-FreqMin;
    const double r2=FreqMax-wp;
    const double l1=TWOPI*r1;
    const double l2=TWOPI*r2;
    const double dl1=l1/(kind);
    const double dl2=l2/(WaveCount-kind);
    const double alfa1=PI/2*dl1/l1;
    const double alfa2=PI/2*dl2/l2;
    //-Calcula frecuencia para cada ola.
    for(unsigned k=0;k<WaveCount;k++){
      if(k<=kind)WaveFreq[k]=FreqMin+r1*sin(k*alfa1);
      else WaveFreq[k]=FreqMin+r1+r2-r2*cos((k-kind)*alfa2);
    }
    //-Calcula tamanho de intervalo de frecuencia para cada ola, marcando el limite en el punto intermedio.
    double f0=FreqMin;
    for(unsigned k=0;k<WaveCount;k++){
      const double fm=(k+1<WaveCount? (WaveFreq[k+1]+WaveFreq[k])/2: FreqMax);
      WaveFreqSize[k]=fm-f0;
      f0=fm;
    }
    ////-Calcula tamanho de intervalo de frecuencia para cada ola. (segun matlab de Corrado).
    //for(unsigned k=0;k<WaveCount;k++){
    //  if(k==0)wavefreqsize[k]=wavefang[k]-FreqMin; //-El primer valor es siempre nulo...
    //  else    wavefreqsize[k]=wavefang[k]-wavefang[k-1];
    //}
  }
}

//==============================================================================
// Carga datos de frecuencias de fichero CSV (Debug).
//==============================================================================
void JWaveDiscretise::DgLoadsFreqWaves(){
  //const string file="D:/JAR/TallerC4/_DataCasesBi4_/IrregularNew/w256/components.csv";
  const string file="DG_FreqWaves.csv";
  JReadCsv csv;
  csv.LoadFile(file);
  const unsigned nrows=csv.Rows()-1;
  const unsigned nw=nrows;
  Log->Print("\n**** Carga frecuencias de fichero CSV ****");
  Log->Printf("DgLoadsFreqWaves--> file:[%s]",file.c_str());
  Log->Printf("DgLoadsFreqWaves--> Waves:%d",nw);
  if(WaveCount!=nw)Run_Exceptioon(fun::PrintStr("El numero de olas definidas en el CSV no coincide con el %d del XML.",WaveCount));
  //-Carga datos de fichero CSV.
  for(unsigned c=0;c<nw;c++){
    const unsigned r=c+2;
    if(c==0)FreqMin=csv.GetValueDouble(r,3);
    if(c+1==nw)FreqMax=csv.GetValueDouble(r,3);
    WaveFreqSize[c]=csv.GetValueDouble(r,1);
    WaveFreq    [c]=csv.GetValueDouble(r,3); //-Toma frecuencia lineal q despues transforma en angular.
  }
  Log->Printf("DgLoadsFreqWaves--> FreqMin:%f FreqMax:%f",FreqMin,FreqMax);
}

//==============================================================================
// Genera CSV con wave energy density spectra de un rango de frecuencias.
//==============================================================================
void JWaveDiscretise::SaveCsvEnergy(std::string file){
  if(!WaveCount)Run_Exceptioon("Number of waves is undefined.");
  Log->Print(fun::TextWithShortFileName("**Saving wave energy in ","",file,78));
  Log->AddFileInfo(file,"Saves wave energy for irregular waves.");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  scsv.SetHead();
  //-Graba informacion general.
  scsv << fun::PrintStr("Spectrum: %s",(Jonswap? "JONSWAP": "Pierson-Moskowitz")) << jcsv::Endl();
  scsv << fun::PrintStr("Discretization: %s",GetNameDiscretization(Discret)) << jcsv::Endl();
  scsv << fun::PrintStr("Number of basic waves: %u",WaveCount) << jcsv::Endl();
  scsv << fun::PrintStr("WaveHeight-significant: %g [m]",WaveHeights) << jcsv::Endl();
  scsv << fun::PrintStr("WavePeriod-peak: %g [s]",WavePeriodp) << jcsv::Endl();
  if(Jonswap)scsv << fun::PrintStr("Peak coefficient: %g",PeakCoef) << jcsv::Endl();
  else       scsv << fun::PrintStr("Peak coefficient: NONE") << jcsv::Endl();
  scsv << fun::PrintStr("Random seed: %u",RandomSeed) << jcsv::Endl();
  scsv << fun::PrintStr("Frequency range: %g - %g [Hz]",FreqMin,FreqMax) << jcsv::Endl();
  scsv << jcsv::Endl();
  //-Graba cabecera.
  scsv << "Frequency [Hz];Energy [m^2*s];Af;;;BarFreq;BarEnergy" << jcsv::Endl();
  //-Graba detalle.
  scsv.SetData();
  scsv << jcsv::Fmt(jcsv::TpDouble1,"%20.12E");
  unsigned row=0;
  double fi=FreqMin;
  for(unsigned c=0;c<WaveCount;c++){
    const double freq=WaveFreq[c];
    const double energy=CalcFrequencyEnergy(Jonswap,freq,WaveHeights,WavePeriodp,PeakCoef);
    if(row<WaveCount){ const double fp=WaveFreq[row]; scsv << fp << CalcFrequencyEnergy(Jonswap,fp,WaveHeights,WavePeriodp,PeakCoef) << WaveFreqSize[row]; } else scsv << jcsv::Sep(2);
    scsv << jcsv::Sep(2) << fi << 0 << jcsv::Endl(); row++;
    if(row<WaveCount){ const double fp=WaveFreq[row]; scsv << fp << CalcFrequencyEnergy(Jonswap,fp,WaveHeights,WavePeriodp,PeakCoef) << WaveFreqSize[row]; } else scsv << jcsv::Sep(2);
    scsv << jcsv::Sep(2) << fi << energy << jcsv::Endl(); row++;
    fi+=WaveFreqSize[c];
    if(row<WaveCount){ const double fp=WaveFreq[row]; scsv << fp << CalcFrequencyEnergy(Jonswap,fp,WaveHeights,WavePeriodp,PeakCoef) << WaveFreqSize[row]; } else scsv << jcsv::Sep(2);
    scsv << jcsv::Sep(2) << fi << energy << jcsv::Endl(); row++;
    //-Cierra grafica.
    if(c+1==WaveCount)scsv << jcsv::Sep(4) << fi << 0 << jcsv::Endl();
  }
  scsv.SaveData(true);
}

//==============================================================================
// Genera CSV con wave energy density spectra de un rango de frecuencias.
//==============================================================================
void JWaveDiscretise::SaveCsvEnergyOld(std::string file,double freqmin,double freqmax,unsigned nf){
  if(!WaveCount)Run_Exceptioon("Number of waves is undefined.");
  Log->Print(fun::TextWithShortFileName("**Saving wave energy in ","",file,78));
  Log->AddFileInfo(file,"Saves wave energy for irregular waves (simple mode).");
  jcsv::JSaveCsv2 scsv(file,false,AppInfo.GetCsvSepComa());
  scsv.SetHead();
  //-Graba informacion general.
  scsv << fun::PrintStr("Spectrum: %s",(Jonswap? "JONSWAP": "Pierson-Moskowitz")) << jcsv::Endl();
  scsv << fun::PrintStr("Discretization: %s",GetNameDiscretization(Discret)) << jcsv::Endl();
  scsv << fun::PrintStr("Number of basic waves: %u",WaveCount) << jcsv::Endl();
  scsv << fun::PrintStr("WaveHeight-significant: %g [m]",WaveHeights) << jcsv::Endl();
  scsv << fun::PrintStr("WavePeriod-peak: %g [s]",WavePeriodp) << jcsv::Endl();
  if(Jonswap)scsv << fun::PrintStr("Peak coefficient: %g",PeakCoef) << jcsv::Endl();
  else       scsv << fun::PrintStr("Peak coefficient: NONE") << jcsv::Endl();
  scsv << fun::PrintStr("Random seed: %u",RandomSeed) << jcsv::Endl();
  scsv << fun::PrintStr("Frequency range: %g - %g [Hz]",FreqMin,FreqMax) << jcsv::Endl();
  scsv << jcsv::Endl();
  //-Graba cabecera.
  scsv << "Frequency [Hz];Energy [m^2*s]" << jcsv::Endl();
  //-Graba detalle.
  scsv.SetData();
  scsv << jcsv::Fmt(jcsv::TpDouble1,"%20.12E");
  const double fp=1./WavePeriodp;  //-Frecuencia pico.
  const double df=(freqmax-freqmin)/nf;
  bool fpok=false;
  for(unsigned c=0;c<=nf;c++){
    const double fi=df*c+freqmin;
    if(!fpok && fi>=fp){
      scsv << fp << CalcFrequencyEnergy(Jonswap,fp,WaveHeights,WavePeriodp,PeakCoef) << jcsv::Endl();
      fpok=true;
    }
    scsv << fi << CalcFrequencyEnergy(Jonswap,fi,WaveHeights,WavePeriodp,PeakCoef) << jcsv::Endl();
  }
  scsv.SaveData(true);
}

