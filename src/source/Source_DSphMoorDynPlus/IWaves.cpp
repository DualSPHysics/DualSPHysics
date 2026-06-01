/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by Ivan Martinez Estevez

Ivan Martinez Estevez and Jose M. Dominguez (Universidade de Vigo, Spain)
Matt Hall (github.com/mattEhall)

This file is part of MoorDynPlus. MoorDynPlus is free software: you can 
redistribute it and/or modify it under the terms of the GNU General Public 
License as published by the Free Software Foundation, either version 3 of 
the License, or (at your option) any later version.

Linking the MoorDynPlus library statically or dynamically with other modules is
making a combined work based on this library. Thus, the terms and conditions
of the GNU General Public License cover the whole combination. As a special
exception, the copyright holders of MoorDynPlus give you permission to dynamically
link this library with the program DualSPHysics to produce a combined model
featuring the capabilities of both DualSPHysics and MoorDynPlus. This exception
is strictly limited to linking between the compiled MoorDynPlus library and
DualSPHysics. It does not extend to other programs or the use of the MoorDynPlus
source code beyond the stipulations of the GPL. When the exception is used,
this paragraph must be included in the copyright notice.

MoorDynPlus is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
FOR A PARTICULAR PURPOSE. See the GNU General Public License for details.

You should have received a copy of the GNU General Public License along with
MoorDynPlus. If not, see <http://www.gnu.org/licenses/>.
===================================================================================*/

/// \file IWaves.cpp \brief Implements the class \ref IWaves.

#include "IWaves.h"
#include "IEnvironment.h"

//-Tools from DualSPHysics
#include "Functions.h"

//-Standard libraries
#include <cmath>
#include <limits>      
#include <cstdlib>

//==============================================================================
/// Constructor.
//==============================================================================
IWaves::IWaves(JLog2* log):Log(log) {
	Reset();
	ClassName="IWaves";
}

//==============================================================================
/// Destructor.
//==============================================================================
IWaves::~IWaves() {
	Reset();
	Log=NULL;
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void IWaves::Reset() {
  PistonPos=TDouble3(0);  ///<Absolute position of the wave maker
  Depth=WaveH=WaveT=WaveL=0; ///<Wave properties
  Start=0;
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void IWaves::LoadXml(JXml* sxml,const std::string& place) {
	TiXmlNode* node=sxml->GetNode(place,false);
	if(!node)Run_Exceptioon("Cannot find the element \'"+place+"\'.");
	ReadXml(sxml,node->ToElement());
}

//==============================================================================
/// Returns XML format options handled by IWaves.
//==============================================================================
std::string IWaves::GetXmlFormat(){
  std::string fmt=R"xml(		
<!-- --------------------------------------------------------------------------- -->
<!-- *** Regular waves in <moordynplus>.<waves>.							   						 *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <waves>
    <start value="4" comment="Start time. (default=0)" units_comment="s"/>
    <depth value="8" comment="Fluid depth for wave generation." units_comment="m"/>
    <pistonpos x="-15.5" y="0" z="0" comment="Position of the piston-type wavemaker. (default=(1,0,0))" units_comment="m"/>
    <waveheight value="2" comment="Regular wave height." units_comment="m"/>
    <waveperiod value="4" comment="Regular wave period." units_comment="s"/>
    </waves>
</moordynplus>
 )xml";
  return fmt;
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void IWaves::ReadXml(JXml* sxml,TiXmlElement* lis) {
	const std::string function="ReadXml";
//-Loads solverOptions zone.
	TiXmlElement* ele=lis->FirstChildElement("waves");
	if(ele) { //Only one solverOptions
    sxml->CheckElementNames(ele,false,"depth waveheight waveperiod pistonpos start");
		Depth=sxml->ReadElementDouble(ele,"depth","value",false);
		WaveH=sxml->ReadElementDouble(ele,"waveheight","value",false);
		WaveT=sxml->ReadElementDouble(ele,"waveperiod","value",false);
    Start=sxml->ReadElementDouble(ele,"start","value",false);
    PistonPos=sxml->ReadElementDouble3(ele,"pistonpos",false);
		ele=ele->NextSiblingElement();
  }
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void IWaves::Setup(double gravity){
  const double tt=(WaveT*WaveT);
  const double tolerance=1e-10;
  const double pi2=2*PI;
  double lambda=gravity*tt/(pi2);
  double diff=0;
  do{
    const double flambda=gravity*tt/(pi2)*std::tanh(pi2*Depth/lambda)-lambda; // Function f(lambda) in the equation for wavelength
    const double fprimelambda=-gravity*Depth*std::pow(WaveT/lambda,2)*std::pow(1/std::cosh(pi2*Depth/lambda),2)-1;// Derivative f1(lambda) in the equation for wavelength
    const double newlambda=lambda-flambda/fprimelambda; // Update lambda using the Newton-Raphson formula
    diff=std::abs(newlambda-lambda); // Check for convergence
    if (diff<tolerance) break;  // Convergence achieved
    lambda=newlambda; // Update lambda for next iteration
  }while(diff>tolerance);
  WaveL=lambda;// The final value of lambda (wavelength WaveL)
}

//==============================================================================
// Function to calculate horizontal and vertical particle velocities (U, W)
//==============================================================================
tdouble3 IWaves::CalculateWaveVel(double gravity,double hswl,double depth
  ,double time,tdouble3 node)const{
  const double dx=node.x-PistonPos.x;
  const double dz=node.z-hswl;
  const double pi2=2*PI;
  const double pi4=4*PI;
  const double pi2dl=pi2*depth/WaveL;
  const double pi4zdl=pi4*(dz+depth)/WaveL;
  const double pi2xltt=pi2*dx/WaveL-pi2*time/WaveT;
  const double pi4xltt=pi4*dx/WaveL-pi4*time/WaveT;
  const double pihl=PI*WaveH/WaveL;
  const double pihl2=pihl*pihl;
  const double spi2dl4=std::pow(std::sinh(pi2dl),4);
  tdouble3 vel;
  double u=0,w=0;
  if (dz<hswl){
    const double c=gravity*WaveT/2.0/PI*std::tanh(pi2dl); // Node below the free surface
    //- U component (horizontal velocity)
    const double u1=WaveH*gravity*WaveT/2/WaveL*std::cosh(pi2*(dz+depth)/WaveL)/std::cosh(pi2dl)*std::cos(pi2xltt);
    const double u2=3.0/4.0*pihl2*c*std::cosh(pi4zdl)/spi2dl4*std::cos(pi4xltt);
    //- W component (vertical velocity)
    const double w1=pihl*c*std::sinh(pi2*(dz+depth)/WaveL)/std::sinh(pi2dl)*std::sin(pi2xltt);
    const double w2=3.0/4.0*pihl2*c*std::sinh(pi4zdl)/spi2dl4*std::sin(pi4xltt);
    //- Stores U and W
    u=u1+u2;
    w=w1+w2;
  }
  vel=TDouble3(u,0,w);
  return (vel);
}

//==============================================================================
// Function to calculate surface elevation 
//==============================================================================
double IWaves::CalculateEtaS(tdouble3 node,double time,double depth)const{
  const double dx=node.x-PistonPos.x;
  const double pi2=2*PI;
  const double pi4=4*PI;
  const double pi2dl=pi2*depth/WaveL;
  //- First part of the equation
  const double fst=WaveH/2.0*cos(pi2*dx/WaveL-pi2*time/WaveT);
  //- Second part of the equation
  const double snd1=(PI*std::pow(WaveH,2)/8.0/WaveL)*std::cosh(pi2dl)/std::pow(std::sinh(pi2dl),3);
  const double snd2=(2.0+std::cosh(pi4*depth/WaveL))*std::cos(pi4*dx/WaveL-pi4*time/WaveT);
  return (fst+(snd1*snd2));
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void IWaves::VisuConfig()const{	
  Log->Print ("Wave properties:");	
  Log->Printf("  H..............: %g [m]",WaveH);
  Log->Printf("  T..............: %g [s]",WaveT);
  Log->Printf("  L..............: %g [m]",WaveL);
  Log->Printf("  Depth..........: %g [m/s^2]",Depth);
  Log->Printf("  Start time.....: %g [s",Start);
  Log->Printf("  Piston position: %s [m]",fun::Double3gStr(PistonPos).c_str());
}
