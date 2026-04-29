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

#include "JWavePaddles.h"
#include "JWavePaddle.h"
#include "JWavePaddleSol.h"
#include "JWavePaddleReg.h"
#include "JWavePaddleSpe.h"
#include "JWavePaddleFoc.h"
#include "JLog2.h"
#include "JXml.h"
#include "Functions.h"
#include "FunGeo3d.h"

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>
#include <iostream>
#include <fstream>


using namespace std;

//##############################################################################
//# JWavePaddles
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JWavePaddles::JWavePaddles(JLog2 *log,std::string dirdata
  ,bool useomp,bool usegpu,double gravity)
 :Log(log),DirData(dirdata),UseOmp(useomp),UseGpu(usegpu),Gravity(fabs(gravity))
{
  ClassName="JWavePaddles";
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JWavePaddles::~JWavePaddles(){
  DestructorActive=true;
  Reset();
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JWavePaddles::Reset(){
  for(unsigned c=0;c<unsigned(List.size());c++)delete List[c];
  List.clear();
  Use_Awas=false;
}

//==============================================================================
// Devuelve la memoria reservada en cpu.
//==============================================================================
llong JWavePaddles::GetAllocMemoryCpu()const{  
  llong s=0;
  return(s);
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void JWavePaddles::ReadXml(const JXml *sxml,TiXmlElement* lis){
  Use_Awas=false;
  //-Loads list of paddles.
  {
    TiXmlElement* ele=lis->FirstChildElement(); 
    while(ele){
      string cmd=ele->Value();
      if(cmd.length() && cmd[0]!='_' && sxml->CheckElementActive(ele)){
        TpPaddle padtype=PADDLE_Null;
        TpWaves wavetype=WAVE_Null;
        if(cmd=="piston"){    padtype=PADDLE_Piston; wavetype=WAVE_Regular; }
        else if(cmd=="flap"){ padtype=PADDLE_Flap;   wavetype=WAVE_Regular; }
        else if(cmd=="piston_spectrum"){ padtype=PADDLE_Piston; wavetype=WAVE_Spectrum; }
        else if(cmd=="flap_spectrum"  ){ padtype=PADDLE_Flap;   wavetype=WAVE_Spectrum; }
        else if(cmd=="piston_focused" ){ padtype=PADDLE_Piston; wavetype=WAVE_Focused;  }
        else if(cmd=="piston_solitary"){ padtype=PADDLE_Piston; wavetype=WAVE_Solitary; }
        else sxml->ErrReadElement(ele,cmd,false);

        //-Parametros de generales.
        const word mkbound=(word)sxml->ReadElementUnsigned(ele,"mkbound","value");
        const double depth=sxml->ReadElementDouble(ele,"depth","value");
        const double fixeddepth0=sxml->ReadElementDouble(ele,"fixeddepth","value",true,0);
        double variabledraft=sxml->ReadElementDouble(ele,"variabledraft","value",true,0);
        if(sxml->ExistsElement(ele,"fixeddepth")){
          if(sxml->ExistsElement(ele,"variabledraft"))sxml->ErrReadElement(ele,"variabledraft",false,"Parameters fixeddepth and variabledraft are not compatible.");
          variabledraft=-fixeddepth0;
        }
        const word waveorder=(word)sxml->ReadElementUnsigned(ele,"waveorder","value",true,1);
        if(waveorder!=1 && waveorder!=2)Run_Exceptioon("Wave order value is invalid.");
        const bool wave2ndorder=(waveorder==2);
        const double start=sxml->ReadElementDouble(ele,"start","value",true,0);
        const double duration=sxml->ReadElementDouble(ele,"duration","value",true,0);
        tdouble3 pistondir=TDouble3(0),flapaxis0=TDouble3(0),flapaxis1=TDouble3(0);
        //-Parametros exclusivos de piston.
        if(padtype==PADDLE_Piston){
          pistondir=TDouble3(1,0,0);
          if(sxml->ExistsElement(ele,"pistondir"))pistondir=fgeo::VecUnitary(sxml->ReadElementDouble3(ele,"pistondir"));
        }
        //-Parametros exclusivos de flap.
        if(padtype==PADDLE_Flap){
          flapaxis0=sxml->ReadElementDouble3(ele,"flapaxis0");
          flapaxis1=sxml->ReadElementDouble3(ele,"flapaxis1");
        }

        //-Creacion de paddle for solitary waves.
        if(wavetype==WAVE_Solitary){
          string extranames;
          for(unsigned w=2;w<=JWavePaddleSolitary::MAXWAVES;w++)extranames=extranames+fun::PrintStr(" startcoef%u durationcoef%u waveheight%u",w,w,w); 
          sxml->CheckElementNames(ele,true,string("mkbound start depth pistondir theory durationcoef waveheight *savemotion waves")+extranames);
          int itheory=sxml->ReadElementInt(ele,"theory","value",true,2);
          const TpSolitary theory=(itheory==1? TPSOL_Serre: (itheory==2? TPSOL_Goring: (itheory==3? TPSOL_Clamond: TPSOL_Null)));
          if(theory==TPSOL_Null)sxml->ErrReadElement(ele,"theory",false,"Number of theory is invalid.");
          const double durationcoef=sxml->ReadElementDouble(ele,"durationcoef","value",true,1.1);
          const double waveheight=sxml->ReadElementDouble(ele,"waveheight","value");
          unsigned wavescount=sxml->ReadElementUnsigned(ele,"waves","value",true,1);
          if(!wavescount)Run_Exceptioon("Minimum number of solitary waves is 1.");
          if(wavescount>JWavePaddleSolitary::MAXWAVES)Run_Exceptioon(fun::PrintStr("Maximum number of solitary waves is %u.",JWavePaddleSolitary::MAXWAVES));
          JWavePaddleSolitary::StSolWavesConfig config;
          config.wavescount=wavescount;
          config.startcoef[0]=0;
          config.durationcoef[0]=durationcoef;
          config.waveheight[0]=waveheight;
          for(unsigned w=1;w<JWavePaddleSolitary::MAXWAVES;w++){
            config.startcoef   [w]=sxml->ReadElementDouble(ele,fun::PrintStr("startcoef%u"   ,w+1),"value",true,1);
            config.durationcoef[w]=sxml->ReadElementDouble(ele,fun::PrintStr("durationcoef%u",w+1),"value",true,config.durationcoef[w-1]);
            config.waveheight  [w]=sxml->ReadElementDouble(ele,fun::PrintStr("waveheight%u"  ,w+1),"value",true,config.waveheight  [w-1]);
          }

          //-Load svmotion configuration.
          std::vector<StWvSaveMotion> vecsvmotion;
          TiXmlElement* elesv=ele->FirstChildElement("savemotion"); 
          while(elesv){
            sxml->CheckAttributeNames(elesv,"time timedt xpos comment");
            StWvSaveMotion svmotion={0,0,0,DBL_MAX};
            svmotion.ttime=max(0.,sxml->GetAttributeDouble(elesv,"time",true));
            svmotion.dt=max(0.,sxml->GetAttributeDouble(elesv,"timedt",true));
            svmotion.xpos=sxml->GetAttributeDouble(elesv,"xpos",true,0);
            vecsvmotion.push_back(svmotion);
            elesv=elesv->NextSiblingElement("savemotion");
          }
          if(vecsvmotion.empty()){
            StWvSaveMotion svmotion={0,0,0,DBL_MAX};
            vecsvmotion.push_back(svmotion);
          }

          if(GetPaddleByMk(mkbound)!=NULL)Run_Exceptioon("There is already a piston with the specified MkBound.");
          JWavePaddle *pa=new JWavePaddleSolitary(Log,padtype,wavetype,mkbound,theory,Gravity
            ,depth,config,start,pistondir,vecsvmotion);
          List.push_back(pa);
        }

        //-Creacion de paddle regular.
        if(wavetype==WAVE_Regular){
          if(padtype==PADDLE_Piston)sxml->CheckElementNames(ele,true,"mkbound start duration depth pistondir                                              waveorder waveheight waveperiod gainstroke phase ramp *savemotion awas_zsurf usefiledata");
          if(padtype==PADDLE_Flap)  sxml->CheckElementNames(ele,true,"mkbound start duration depth           fixeddepth variabledraft flapaxis0 flapaxis1 waveorder waveheight waveperiod gainstroke phase ramp *savemotion awas_zsurf");
          double waveheight=sxml->ReadElementDouble(ele,"waveheight","value");
          double waveperiod=sxml->ReadElementDouble(ele,"waveperiod","value");
          double gainstroke=sxml->ReadElementDouble(ele,"gainstroke","value",true,1.);
          double phase=sxml->ReadElementDouble(ele,"phase","value",true,0)*PI;
          double ramp=sxml->ReadElementDouble(ele,"ramp","value",true,0)*waveperiod;
          string usefilename;
          double usefileswlmod=0;
          if(sxml->ExistsElement(ele,"usefiledata")){
            usefilename=DirData+sxml->ReadElementStr(ele,"usefiledata","file",false);
            usefileswlmod=sxml->ReadElementDouble(ele,"usefiledata","swlmod",true,0);
          }
          //-Load svmotion configuration.
          std::vector<StWvSaveMotion> vecsvmotion;
          TiXmlElement* elesv=ele->FirstChildElement("savemotion"); 
          while(elesv){
            sxml->CheckAttributeNames(elesv,"periods periodsteps xpos zpos comment");
            StWvSaveMotion svmotion={0,0,0,DBL_MAX};
            svmotion.ttime=waveperiod*max(0u,sxml->GetAttributeUint(elesv,"periods",true));
            const unsigned periodsteps=max(0u,sxml->GetAttributeUint(elesv,"periodsteps",true));
            svmotion.dt=(periodsteps? waveperiod/periodsteps: 0);
            svmotion.xpos=sxml->GetAttributeDouble(elesv,"xpos",true,0);
            svmotion.zpos=sxml->GetAttributeDouble(elesv,"zpos",true,DBL_MAX);
            vecsvmotion.push_back(svmotion);
            elesv=elesv->NextSiblingElement("savemotion");
          }
          if(vecsvmotion.empty()){
            //StWvSaveMotion svmotion={waveperiod*2+ramp,waveperiod/20,0,DBL_MAX};
            StWvSaveMotion svmotion={0,0,0,DBL_MAX};
            vecsvmotion.push_back(svmotion);
          }

          if(GetPaddleByMk(mkbound)!=NULL)Run_Exceptioon("There is already a piston with the specified MkBound.");
          JWavePaddle *pa=new JWavePaddleRegular(Log,padtype,wavetype,mkbound,Gravity,depth,variabledraft
            ,wave2ndorder,ramp,start,duration,vecsvmotion,pistondir,flapaxis0,flapaxis1
            ,waveheight,waveperiod,gainstroke,phase,usefilename,usefileswlmod);
          if(sxml->CheckElementActive(ele,"awas_zsurf")){
            TiXmlElement* eawasz=ele->FirstChildElement("awas_zsurf");
            if(eawasz){
              if(padtype!=PADDLE_Piston)Run_ExceptioonFile("AWAS is only supported by piston-type wave generation.",sxml->ErrGetFileRow(eawasz));
              pa->DefineAwasZsurf(sxml,eawasz);
              Use_Awas=true;
            }
          }
          List.push_back(pa);
        }

        //-Creacion de paddle spectrum y focused.
        if(wavetype==WAVE_Spectrum || wavetype==WAVE_Focused){
          const bool focused=(wavetype==WAVE_Focused);
          if(!focused){
            if(padtype==PADDLE_Piston)sxml->CheckElementNames(ele,true,"mkbound start duration depth                                   pistondir spectrum discretization waveorder waveheight waveperiod gainstroke peakcoef waves randomseed serieini ramptime *savemotion saveserie saveseriewaves calcserielength awas_zsurf");
            if(padtype==PADDLE_Flap)  sxml->CheckElementNames(ele,true,"mkbound start duration depth variabledraft flapaxis0 flapaxis1           spectrum discretization waveorder waveheight waveperiod gainstroke peakcoef waves randomseed serieini ramptime *savemotion saveserie saveseriewaves calcserielength awas_zsurf");
          }
          else{
            if(padtype==PADDLE_Piston)sxml->CheckElementNames(ele,true,"mkbound start duration depth                                   pistondir spectrum discretization waveorder waveheight waveperiod gainstroke peakcoef waves randomseed xf fphase maxwaveh ramptime fpretime fmovtime fmovramp *savemotion awas_zsurf");
            if(padtype==PADDLE_Flap)  sxml->CheckElementNames(ele,true,"mkbound start duration depth variabledraft flapaxis0 flapaxis1           spectrum discretization waveorder waveheight waveperiod gainstroke peakcoef waves randomseed xf fphase maxwaveh ramptime fpretime fmovtime fmovramp *savemotion awas_zsurf");
          }
          const string spec=sxml->ReadElementStr(ele,"spectrum","value");
          if(spec!="jonswap" && spec!="pierson-moskowitz")sxml->ErrReadElement(ele,"spectrum",false);
          const bool jonswap=(spec=="jonswap");
          const string disc=sxml->ReadElementStr(ele,"discretization","value",true,(focused? "regular": "stretched"));
          TpDiscret discret=DISCRET_Null;
          if(disc=="regular")discret=DISCRET_Regular;
          else if(disc=="random")discret=DISCRET_Random;
          else if(disc=="stretched")discret=DISCRET_Stretched;
          else if(disc=="cosstretched")discret=DISCRET_CosStretched;
          else sxml->ErrReadElement(ele,"discretization",false);
          const double waveheights=sxml->ReadElementDouble(ele,"waveheight","value");
          const double waveperiodp=sxml->ReadElementDouble(ele,"waveperiod","value");
          const double gainstroke=sxml->ReadElementDouble(ele,"gainstroke","value",true,1.);
          const double peakcoef=sxml->ReadElementDouble(ele,"peakcoef","value",true,3.3);
          const unsigned wavescount=sxml->ReadElementUnsigned(ele,"waves","value",true,(focused? 128: 50));
          const unsigned randomseed=sxml->ReadElementUnsigned(ele,"randomseed","value");
          const double ramp=sxml->ReadElementDouble(ele,"ramptime","value",true,0);
          //-Load svmotion configuration.
          std::vector<StWvSaveMotion> vecsvmotion;
          TiXmlElement* elesv=ele->FirstChildElement("savemotion"); 
          while(elesv){
            sxml->CheckAttributeNames(elesv,"time timedt xpos zpos comment");
            StWvSaveMotion svmotion={0,0,0,DBL_MAX};
            svmotion.ttime=max(0.,sxml->GetAttributeDouble(elesv,"time",true));
            svmotion.dt=max(0.,sxml->GetAttributeDouble(elesv,"timedt",true));
            svmotion.xpos=sxml->GetAttributeDouble(elesv,"xpos",true,0);
            svmotion.zpos=sxml->GetAttributeDouble(elesv,"zpos",true,DBL_MAX);
            vecsvmotion.push_back(svmotion);
            elesv=elesv->NextSiblingElement("savemotion");
          }

          //-Loads specific configuration for Spectrum waves and creates the paddle.
          if(wavetype==WAVE_Spectrum){
            const double serieini=sxml->ReadElementDouble(ele,"serieini","value",true,0);
            const bool autofit=sxml->ReadElementBool(ele,"serieini","autofit",true,false);
            //-Loads default svmotion configuration for Spectrum waves.
            if(vecsvmotion.empty()){
              //StWvSaveMotion svmotion={waveperiodp*4+ramp,waveperiodp/20,0,DBL_MAX};
              StWvSaveMotion svmotion={0,0,0,DBL_MAX};
              vecsvmotion.push_back(svmotion);
            }
            //-Load other output configurations.
            StWvSaveSerie svserie={0,0,0,0};
            if(sxml->ExistsElement(ele,"saveserie")){
              svserie.tmin=sxml->ReadElementDouble(ele,"saveserie","timemin");
              svserie.tmax=sxml->ReadElementDouble(ele,"saveserie","timemax");
              svserie.dt=sxml->ReadElementDouble(ele,"saveserie","timedt");
              svserie.xpos=sxml->ReadElementDouble(ele,"saveserie","xpos",true,0);
            }
            StWvSaveSerieWaves svseriewaves={0,0,0};
            if(sxml->ExistsElement(ele,"saveseriewaves")){
              svseriewaves.tmin=sxml->ReadElementDouble(ele,"saveseriewaves","timemin");
              svseriewaves.tmax=sxml->ReadElementDouble(ele,"saveseriewaves","timemax");
              svseriewaves.xpos=sxml->ReadElementDouble(ele,"saveseriewaves","xpos",true,0);
            }
            const double calcserielength=sxml->ReadElementDouble(ele,"calcserielength","timemax",true,0);
            //-Creates Spectrum paddle.
            if(GetPaddleByMk(mkbound)!=NULL)Run_Exceptioon("There is already a piston with the specified MkBound.");
            JWavePaddle *pa=new JWavePaddleSpectrum(UseOmp,UseGpu,Log,padtype,wavetype,mkbound,Gravity,depth
              ,variabledraft,wave2ndorder,ramp,start,duration,vecsvmotion,pistondir,flapaxis0,flapaxis1
              ,jonswap,discret,waveheights,waveperiodp,gainstroke,peakcoef,wavescount,randomseed
              ,serieini,autofit,svserie,svseriewaves,calcserielength);
            if(sxml->CheckElementActive(ele,"awas_zsurf")){
              TiXmlElement* eawasz=ele->FirstChildElement("awas_zsurf");
              if(eawasz){
                if(padtype!=PADDLE_Piston)Run_ExceptioonFile("AWAS is only supported by piston-type wave generation.",sxml->ErrGetFileRow(eawasz));
                pa->DefineAwasZsurf(sxml,eawasz);
                Use_Awas=true;
              }
            }
            List.push_back(pa);
          }

          //-Loads specific configuration for Focused waves and creates the paddle.
          if(wavetype==WAVE_Focused){
            const double xf=sxml->ReadElementDouble(ele,"xf","value");
            const double fphase=sxml->ReadElementDouble(ele,"fphase","value",true,0);
            const double maxwaveh_t=sxml->ReadElementDouble(ele,"maxwaveh","time",true,0);
            const double maxwaveh_w=(maxwaveh_t>0? 0: sxml->ReadElementDouble(ele,"maxwaveh","nwaves",true,1000));
            const double fpretime=sxml->ReadElementDouble(ele,"fpretime","value",true,5);
            const double fmovtime=sxml->ReadElementDouble(ele,"fmovtime","value",true,0);
            const double fmovramp=sxml->ReadElementDouble(ele,"fmovramp","value",true,0);
            //-Loads default svmotion configuration for Focused waves.
            if(vecsvmotion.empty()){
              //StWvSaveMotion svmotion={waveperiodp*4+ramp,waveperiodp/20,0,DBL_MAX};
              StWvSaveMotion svmotion={0,0,xf,DBL_MAX};
              vecsvmotion.push_back(svmotion);
            }
            //-Creates Focused paddle.
            JWavePaddle *pa=new JWavePaddleFocused(UseOmp,(UseGpu && false),Log
              ,padtype,wavetype,mkbound,Gravity,depth,variabledraft,wave2ndorder
              ,ramp,start,duration,vecsvmotion,pistondir,flapaxis0,flapaxis1
              ,jonswap,discret,waveheights,waveperiodp,gainstroke,peakcoef
              ,wavescount,randomseed
              ,xf,fphase*TORAD,fpretime,maxwaveh_w,maxwaveh_t
              ,fmovtime,fmovramp);
            if(sxml->CheckElementActive(ele,"awas_zsurf")){
              TiXmlElement* eawasz=ele->FirstChildElement("awas_zsurf");
              if(eawasz){
                Run_ExceptioonFile("AWAS is not supported by focused wave generation.",sxml->ErrGetFileRow(eawasz));
              }
            }
            List.push_back(pa);
          }
        }
      }
      ele=ele->NextSiblingElement();
    }
  }
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void JWavePaddles::LoadXml(const JXml *sxml,const std::string &place){
  Reset();
  TiXmlNode* node=sxml->GetNodeSimple(place,true);
  if(!node)Run_Exceptioon(string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node))ReadXml(sxml,node->ToElement());
}

//==============================================================================
// Load data from file XML.
//==============================================================================
void JWavePaddles::LoadFileXml(const std::string &filexml,const std::string &place){
  if(!fun::FileExists(filexml))Run_ExceptioonFile("Case configuration was not found.",filexml);
  JXml xml; xml.LoadFile(filexml);
  LoadXml(&xml,place);
}

//==============================================================================
// Prepara movimiento de paddles de forma simple (AWAS no sopoertado).
//==============================================================================
void JWavePaddles::InitSimple(double timemax,double timeout){
  StWvDimensions awasdims0,awasdimsbeg;
  memset(&awasdims0,0,sizeof(StWvDimensions));
  awasdimsbeg=awasdims0;
  //JTimer tm; tm.Start();
  for(unsigned c=0;c<unsigned(List.size());c++){
    if(List[c]->GetAwasZsurf()!=NULL)Run_Exceptioon("Group initialisation is not valid when AWAS is used by some paddle.");
    List[c]->Init(timemax,timeout,awasdims0,awasdimsbeg);
  }
  //tm.Stop();
  //Log->Printf("---> Time JWavePaddles::Init(): %f sec",tm.GetSecs());
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void JWavePaddles::VisuConfig(std::string txhead,std::string txfoot){
  if(!txhead.empty())Log->Print(txhead);
  for(unsigned c=0;c<GetCount();c++){
    const JWavePaddle* pa=GetPaddle(c);
    Log->Printf("Paddle_%u (mkb:%u)",c,pa->GetMkBound());
    std::vector<std::string> lines;
    pa->GetConfig(lines,true);
    for(unsigned i=0;i<unsigned(lines.size());i++){
      Log->Print(string("  ")+lines[i]);
      const int pos=int(fun::StrTrim(lines[i]).find("Warning: "));
      if(pos>=0){
        string tx=fun::StrTrim(lines[i]);
        Log->AddWarning(string("Wave generation> ")+tx.substr(pos+9));
      }
    }
  }
  if(!txfoot.empty())Log->Print(txfoot);
}

//==============================================================================
/// Devuelve el paddle solicitado.
//==============================================================================
JWavePaddle* JWavePaddles::GetPaddle(unsigned num)const{
  if(num>=GetCount())Run_Exceptioon("The requested paddle is not valid.");
  return(List[num]);
}

//==============================================================================
/// Devuelve paddle con el mkbound indicado, NULL si no existe.
//==============================================================================
JWavePaddle* JWavePaddles::GetPaddleByMk(word mkbound)const{
  JWavePaddle *pa=NULL;
  for(unsigned c=0;c<GetCount() && !pa;c++)if(List[c]->GetMkBound()==mkbound)pa=List[c];
  return(pa);
}

//==============================================================================
/// Devuelve si hay algun paddle con el tipo de ola indicado.
//==============================================================================
bool JWavePaddles::UseWavesType(TpWaves type)const{
  bool ret=false;
  for(unsigned c=0;c<GetCount() && !ret;c++)ret=(List[c]->GetWaveType()==type);
  return(ret);
}





