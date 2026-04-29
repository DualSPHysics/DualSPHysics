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

#include "JMLPistons.h"
#include "JMLPistonsGpu.h"
#include "JMLPiston1D.h"
#include "JMLPiston2D.h"
#include "JLog2.h"
#include "JXml.h"
#include "Functions.h"
//#include "JWaveAwasZsurf.h" ->awaspdte

#include <cstring>
#include <cstdlib>
#include <cmath>
#include <cfloat>
#include <climits>

using std::string;

//##############################################################################
//# JMLPistons
//##############################################################################
//==============================================================================
// Constructor.
//==============================================================================
JMLPistons::JMLPistons(bool usegpu,JLog2 *log,std::string dirdata)
  :UseGpu(usegpu),Log(log),DirData(dirdata),Cpu(!usegpu){
  ClassName="JMLPistons";
  PistonId=NULL;  MovVel=NULL; 
  PistonsGpu=NULL;
  if(UseGpu)PistonsGpu=new JMLPistonsGpu();
  Reset();
}

//==============================================================================
/// Destructor.
//==============================================================================
JMLPistons::~JMLPistons(){
  DestructorActive=true;
  Reset();
  delete PistonsGpu; PistonsGpu=NULL;
}

//==============================================================================
// Initialization of variables.
//==============================================================================
void JMLPistons::Reset(){
  TimeMod=0;
  for(unsigned c=0;c<unsigned(List1d.size());c++)delete List1d[c];
  List1d.clear();
  for(unsigned c=0;c<unsigned(List2d.size());c++)delete List2d[c];
  List2d.clear();
  PistonsReady=false;
  PoszMin=0;
  PoszCount=0;
  delete[] PistonId; PistonId=NULL;
  delete[] MovVel;   MovVel=NULL;
  if(PistonsGpu)PistonsGpu->FreeMemoryGpu();
  Use_AwasZsurf=false;
}

//==============================================================================
// Devuelve la memoria reservada en CPU.
//==============================================================================
llong JMLPistons::GetAllocMemoryCpu()const{  
  llong s=0;
  for(unsigned cp=0;cp<GetPiston1dCount();cp++)s+=List1d[cp]->GetAllocMemoryCpu();
  for(unsigned cp=0;cp<GetPiston2dCount();cp++)s+=List2d[cp]->GetAllocMemoryCpu();
  if(PistonId)s=sizeof(byte)*PistonIdSize;
  if(MovVel)s=sizeof(double)*Piston1dCount*PoszCount*2;
  return(s);
}

//==============================================================================
// Devuelve la memoria reservada en GPU.
//==============================================================================
llong JMLPistons::GetAllocMemoryGpu()const{  
  llong s=0;
  if(PistonsGpu)s=PistonsGpu->GetAllocMemoryGpu();
  for(unsigned cp=0;cp<GetPiston2dCount();cp++)s+=List2d[cp]->GetAllocMemoryGpu();
  return(s);
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void JMLPistons::ReadXml(const JXml *sxml,TiXmlElement* lis){
  //-Loads list of piston1d.
  {
    TiXmlElement* ele=lis->FirstChildElement("piston1d"); 
    while(ele){
      if(sxml->CheckElementActive(ele)){
        const word mkbound=(word)sxml->ReadElementUnsigned(ele,"mkbound","value");
        const string filevelx=sxml->ReadElementStr(ele,"filevelx","value");
        const double incposz=sxml->ReadElementDouble(ele,"incz","value",true,0);
        const unsigned smooth=sxml->ReadElementUnsigned(ele,"smooth","value",true,0);
        const double timedataini=sxml->ReadElementDouble(ele,"timedataini","value",true,0);
        if(ExistsPistonByMk(mkbound))Run_Exceptioon("There is already a piston with the specified MkBound.");
        const string filezsurf=sxml->ReadElementStr(ele,"filezsurf","value",true);
        const double depth=sxml->ReadElementDouble(ele,"depth","value",true,0);
        if(sxml->CheckElementActive(ele,"awas_zsurf")){
          TiXmlElement* eawasz=ele->FirstChildElement("awas_zsurf");
          if(eawasz && filezsurf.empty())Run_Exceptioon("File with z-surf infmormation is neccesary for AWAS.");
        }
        JMLPiston1D *pis=new JMLPiston1D(Log,Cpu,mkbound,filevelx,incposz,timedataini,smooth);
        List1d.push_back(pis);
      }
      ele=ele->NextSiblingElement("piston1d");
    }
  }
  //-Loads list of piston2d.
  {
    TiXmlElement* ele=lis->FirstChildElement("piston2d"); 
    while(ele){
      if(sxml->CheckElementActive(ele)){
        const word mkbound=(word)sxml->ReadElementUnsigned(ele,"mkbound","value");
        const double incposz=sxml->ReadElementDouble(ele,"incz","value",true,0);
        const unsigned smoothz=sxml->ReadElementUnsigned(ele,"smoothz","value",true,0);
        const unsigned smoothy=sxml->ReadElementUnsigned(ele,"smoothy","value",true,0);
        if(ExistsPistonByMk(mkbound))Run_Exceptioon("There is already a piston with the specified MkBound.");
        JMLPiston2D *pis=new JMLPiston2D(Log,Cpu,mkbound,incposz,smoothz,smoothy);
        List2d.push_back(pis);
        TiXmlElement* ele2=ele->FirstChildElement("veldata"); 
        while(ele2){
          const string filevelx=sxml->ReadElementStr(ele2,"filevelx","value");
          const double posy=sxml->ReadElementDouble(ele2,"posy","value");
          const double timedataini=sxml->ReadElementDouble(ele2,"timedataini","value",true,0);
          pis->AddVelData(filevelx,posy,timedataini);
          ele2=ele2->NextSiblingElement("veldata");
        }
      }
      ele=ele->NextSiblingElement("piston2d");
    }
  }
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void JMLPistons::LoadXml(const JXml *sxml,const std::string &place){
  Reset();
  TiXmlNode* node=sxml->GetNodeSimple(place);
  if(!node)Run_Exceptioon(std::string("Cannot find the element \'")+place+"\'.");
  if(sxml->CheckNodeActive(node))ReadXml(sxml,node->ToElement());
}

//==============================================================================
// Load data from file XML.
//==============================================================================
void JMLPistons::LoadFileXml(const std::string &filexml,const std::string &place){
  if(!fun::FileExists(filexml))Run_ExceptioonFile("Case configuration was not found.",filexml);
  JXml xml; xml.LoadFile(filexml);
  LoadXml(&xml,place);
}

//==============================================================================
// Configura piston con datos de las particulas.
//==============================================================================
bool JMLPistons::ConfigPiston(word mkbound,word pistonid,unsigned idbegin,unsigned np,double timemax){
  if(PistonsReady)Run_Exceptioon("This method can not be executed when object is ready.");
  bool ok=false;
  if(pistonid>=255)Run_Exceptioon("The id value is higher than 254.");
  //-Busca en List1d.
  for(unsigned c=0;c<unsigned(List1d.size()) && !ok;c++)if(List1d[c]->GetId()==USHRT_MAX && List1d[c]->GetMkBound()==mkbound){
    List1d[c]->Config(pistonid,idbegin,np,timemax,DirData);
    ok=true;
  }
  //-Busca en List2d.
  if(!ok){
    for(unsigned c=0;c<unsigned(List2d.size()) && !ok;c++)if(List2d[c]->GetId()==USHRT_MAX && List2d[c]->GetMkBound()==mkbound){
      List2d[c]->Config(pistonid,idbegin,np,timemax,DirData);
      ok=true;
    }
  }
  return(ok);
}

//==============================================================================
// Comprueba si existe un piston con el mk indicado.
//==============================================================================
bool JMLPistons::ExistsPistonByMk(word mkbound){
  bool ret=false;
  for(unsigned c=0;c<unsigned(List1d.size()) && !ret;c++)ret=(List1d[c]->GetMkBound()==mkbound);
  for(unsigned c=0;c<unsigned(List2d.size()) && !ret;c++)ret=(List2d[c]->GetMkBound()==mkbound);
  return(ret);
}

//==============================================================================
// Comprueba si todos los paddles estan configurados.
//==============================================================================
void JMLPistons::CheckPistons(){
  for(unsigned c=0;c<unsigned(List1d.size());c++)if(List1d[c]->GetId()==USHRT_MAX)Run_Exceptioon("Piston 1-D without range of motion particles valid.");
  for(unsigned c=0;c<unsigned(List2d.size());c++)if(List2d[c]->GetId()==USHRT_MAX)Run_Exceptioon("Piston 2-D without range of motion particles valid.");
}

//==============================================================================
// Configura pistones 1D segun informacion de particulas.
//==============================================================================
void JMLPistons::PreparePiston1d(double dp,unsigned np,const tdouble3* pos)
{
  //-Carga PistonId[] a partir del id de cada piston.
  PistonId=new byte[PistonIdSize];
  memset(PistonId,255,sizeof(byte)*PistonIdSize);
  for(unsigned cp=0;cp<GetPiston1dCount();cp++){
    word id=List1d[cp]->GetId();
    if(id>=PistonIdSize)Run_Exceptioon("Piston id is invalid.");
    PistonId[id]=cp;
  }
  //-Calcula Z minima y maxima de las particulas de todos los pistones.
  double zmin=DBL_MAX,zmax=-DBL_MAX;
  for(unsigned cp=0;cp<GetPiston1dCount();cp++){
    JMLPiston1D* pis=List1d[cp];
    if(pis->GetId()==USHRT_MAX)Run_Exceptioon("Piston without id configuration.");
    const unsigned idmin=pis->GetIdBegin(),idmax=idmin+pis->GetNp()-1;
    for(unsigned p=idmin;p<=idmax;p++){
      const double pz=pos[p].z;
      if(zmin>pz)zmin=pz;
      if(zmax<pz)zmax=pz;
    }
    //for(unsigned p=0;p<np;p++)if(idmin<=idp[p] && idp[p]<=idmax){
    //  const double pz=pos[p].z;
    //  if(zmin>pz)zmin=pz;
    //  if(zmax<pz)zmax=pz;
    //}
  }
  //-Calcula numero de valores de Z.
  PoszCount=unsigned((zmax-zmin+dp*1.1)/dp); 
  PoszMin=zmin;
  //-Configura pistones.
  for(unsigned cp=0;cp<GetPiston1dCount();cp++)List1d[cp]->Prepare(dp,PoszMin,PoszCount);
  //-Reserva memoria.
  MovVel=new double[Piston1dCount*PoszCount*2];

  //-Prepares GPU memory for Pistons1d.
  if(PistonsGpu)PistonsGpu->PreparePiston1d(PistonIdSize,PistonId,Piston1dCount*PoszCount*2);

}

//==============================================================================
// Configura pistones segun informacion de particulas.
//==============================================================================
void JMLPistons::PreparePiston(double dp,unsigned np,const tdouble3* pos){
  if(PistonsReady)
    Run_Exceptioon("This method can not be executed when object is ready.");
  //-Prepara pistones 1D.
  Piston1dCount=GetPiston1dCount();
  if(Piston1dCount)PreparePiston1d(dp,np,pos);
  //-Prepara pistones 2D.
  for(unsigned cp=0;cp<GetPiston2dCount();cp++)List2d[cp]->Prepare(dp,np,pos);
  PistonsReady=true;
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void JMLPistons::VisuConfig(std::string txhead,std::string txfoot){
  if(!txhead.empty())Log->Print(txhead);
  //-Muestra informacion de pistones 1D.
  for(unsigned c=0;c<GetPiston1dCount();c++){
    JMLPiston1D* pis=List1d[c];
    Log->Printf("Piston1D_%u (mkb:%u)",c,pis->GetMkBound());
    std::vector<std::string> lines;
    pis->GetConfig(lines,true);
    for(unsigned i=0;i<unsigned(lines.size());i++)Log->Print(string("  ")+lines[i]);
  }
  //-Muestra informacion de pistones 2D.
  for(unsigned c=0;c<GetPiston2dCount();c++){
    JMLPiston2D* pis=List2d[c];
    Log->Printf("Piston2D_%u (mkb:%u)",c,pis->GetMkBound());
  }
  if(!txfoot.empty())Log->Print(txfoot);
}

//==============================================================================
/// Adjust motion paddles for the first simulation instant.
//==============================================================================
void JMLPistons::SetTimeMod(double timemod){ 
  TimeMod=timemod;
}

//==============================================================================
/// Adjust motion paddles for the first simulation instant for restarting.
//==============================================================================
void JMLPistons::CalculateMontionInit(double timeinit){
  const double t=timeinit+TimeMod;
  //Log->Printf("CalculateMontionInit-> t:%f  timeinit:%f  TimeMod:%f",t,timeinit,TimeMod);
  if(t>0){
    CalculateMotion1d(timeinit);
    const unsigned n2=GetPiston2dCount();
    for(unsigned c2=0;c2<n2;c2++)CalculateMotion2d(c2,timeinit);
  }
}

//==============================================================================
// Calcula desplazamiento y velocidad de pistones 1D para el instante indicado.
//==============================================================================
void JMLPistons::CalculateMotion1d(double time){
  if(!PistonsReady)Run_Exceptioon("This object is not ready.");
  const double tt=time+TimeMod;
  const unsigned count=GetPiston1dCount();
  if(count){
    const unsigned sdata=sizeof(double)*PoszCount;
    unsigned mdat=0,vdat=Piston1dCount*PoszCount;
    for(unsigned cp=0;cp<count;cp++){
      List1d[cp]->CalculateMotion(tt);
      memcpy(MovVel+mdat,List1d[cp]->GetMovx(),sdata);
      memcpy(MovVel+vdat,List1d[cp]->GetVelx(),sdata);
      mdat+=PoszCount;
      vdat+=PoszCount;
    }
    //-Copies MovVel data on GPU memory.
    if(PistonsGpu)PistonsGpu->CopyMovVel(Piston1dCount*PoszCount*2,MovVel);
  }
}

//==============================================================================
// Devuelve puntero al piston 1D indicado.
//==============================================================================
JMLPiston1D* JMLPistons::GetPiston1d(unsigned num)const{
  if(num>=GetPiston1dCount())Run_Exceptioon("The piston 1D requested does not exist.");
  return(List1d[num]);
}

//==============================================================================
// Devuelve puntero GPU a PistonIdg.
//==============================================================================
const byte* JMLPistons::GetPistonIdGpu()const{
  return(PistonsGpu? PistonsGpu->GetPistonIdg(): NULL);
}

//==============================================================================
// Devuelve puntero GPU a mov de movvelg.
//==============================================================================
const double* JMLPistons::GetMovxGpu()const{
  const double* movvelg=(PistonsGpu? PistonsGpu->GetMovVelg(): NULL);
  return(movvelg);
}

//==============================================================================
// Devuelve puntero GPU a vel de movvelg.
//==============================================================================
const double* JMLPistons::GetVelxGpu()const{
  const double* movvelg=(PistonsGpu? PistonsGpu->GetMovVelg(): NULL);
  return(movvelg? movvelg+(PoszCount*Piston1dCount): NULL);
}

//==============================================================================
// Devuelve puntero al piston 2D indicado.
//==============================================================================
JMLPiston2D* JMLPistons::GetPiston2d(unsigned num)const{
  if(num>=GetPiston2dCount())Run_Exceptioon("The piston 2D requested does not exist.");
  return(List2d[num]);
}

//==============================================================================
// Calcula y devuelve datos de movimiento para un piston3d.
//==============================================================================
JMLPistons::StMotionInfoPiston2D JMLPistons::CalculateMotion2d(unsigned num,double time){
  const double tt=time+TimeMod;
  JMLPiston2D* pis=GetPiston2d(num);
  pis->CalculateMotion(tt);
  StMotionInfoPiston2D mot;
  mot.np=pis->GetNp();
  mot.idbegin=pis->GetIdBegin();
  mot.posymin=pis->GetPosyMin();
  mot.poszmin=pis->GetPoszMin();
  mot.poszcount=pis->GetPoszCount();
  mot.movyz=(Cpu? pis->GetMovyz(): pis->GetMovyzGpu());
  mot.velyz=(Cpu? pis->GetVelyz(): pis->GetVelyzGpu());
  return(mot);
}


