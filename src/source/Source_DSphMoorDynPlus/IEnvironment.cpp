/*===================================================================================
<MOORDYNPLUS> Copyright (c) 2026 by I. Martinez-Estevez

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

/// \file IEnvironment.cpp \brief Implements the class \ref IEnvironment.

#include "IEnvironment.h"
#include "IFloorGeo.h"

//-Standard libraries
#include <cmath>        
#include <cstdlib>

//==============================================================================
/// Constructor.
//==============================================================================
IEnvironment::IEnvironment(JLog2* log):Log(log) {
	Reset();
	ClassName="IEnvironment";
}

//==============================================================================
/// Destructor.
//==============================================================================
IEnvironment::~IEnvironment() {
	Reset();
	if(FloorGeo)delete FloorGeo; FloorGeo=NULL;
	Log=NULL;
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void IEnvironment::Reset() {
	G={0,0,0}; // gravity vector (m/s^2)
	TimeMax=0.0; // Time of simulation
	Depth=DBL_MAX; // Water depth
	Rho_w=0.0; // density
	Kb=0.0; // bottom stiffness (Pa/m)
	Cb=0.0; // bottom damping   (Pa/m/s)
	WaveKin=0; // wave kinematics flag (0=off, >0=on)
	WriteUnits=0; // a global switch for whether to show the units line in the output files (1, default), or skip it (0)
	FricCoeff=0.0; // general bottom friction coefficient, as a start
	FricDamp=0.0; // a damping coefficient used to model the friction at speeds near zero
	StatDynFricScale=0.0; // a ratio of static to dynamic friction (=mu_static/mu_dynamic)
	ICDfac=0.0; // factor by which to boost drag coefficients during dynamic relaxation IC generation
	ICdt=0.0; // convergence analysis time step for IC generation
	ICTmax=0.0; // max time for IC generation
	ICthresh=0.0; // threshold for relative change in tensions to call it converged
	DtM0=0.0; // maximum value for desired mooring model time step
	FreeSurface=0.0;
	DtMmod=false;
	DtMauto=true;
	FloorGeo=NULL;
}

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void IEnvironment::LoadXml(JXml* sxml,const std::string& place) {
	TiXmlNode* node=sxml->GetNode(place,false);
	if(!node)Run_Exceptioon("Cannot find the element \'"+place+"\'.");
	ReadXml(sxml,node->ToElement());
}

//==============================================================================
/// Returns XML format options handled by IEnvironment.
//==============================================================================
std::string IEnvironment::GetXmlFormat(){
  std::string fmt=R"xml(
<!-- --------------------------------------------------------------------------- -->
<!-- *** Solver options in <moordynplus>.<solver>.													 *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <!-- A complete example. -->
    <solver>
        <depth value="0.5" comment="Water depth. Legacy alias: waterDepth (depth takes precedence). Required when <floorgeo> is not defined." units_comment="m"/>
        <freesurface value="0" comment="Z position of the water free surface. (default=0)" units_comment="m"/>
        <rho value="1000" comment="Water density. (default=1000)" units_comment="kg/m^3"/>
        <dtM value="0.0001" auto="true" comment="Maximum mooring model time step. auto=true reduces it dynamically when needed. The last substep may be shortened to reach the target time. (default=0.0001, auto=true)" units_comment="s"/>
        <kBot value="3.0e6" comment="Bottom stiffness constant. Larger values require smaller dtM. (default=3.0e6)" units_comment="Pa/m"/>
        <cBot value="3.0e5" comment="Bottom damping constant. Large damping can dominate the automatic dtM limit. (default=3.0e5)" units_comment="Pa*s/m"/>
        <friction value="0" comment="General bottom friction coefficient. (default=0.0)"/>
        <fricDamp value="200" comment="Damping coefficient used to model friction with speeds near zero. (default=200.0)" units_comment="N*s/m"/>
        <statDynFricScale value="1.0" comment="Ratio between static and dynamic friction. (default=1.0)"/>
        <dtIC value="1.0" comment="Period to analyse convergence of dynamic relaxation for initial conditions. (default=1.0)" units_comment="s"/>
        <cdScaleIC value="5" comment="Factor to scale drag coefficients during dynamic relaxation for initial conditions. (default=5)"/>
        <threshIC value="0.001" comment="Convergence threshold for initial conditions. (default=0.001)"/>
        <tmaxIC value="1" comment="Maximum time for initial conditions without convergence. (default=0)" units_comment="s"/>
    </solver>

    <!-- dtM automatic control. -->
    <solver>
        <!-- auto=true  -> dtM value is only a maximum. MoorDynPlus can reduce the internal substep from the current line stiffness, bending stiffness and bottom-contact damping. -->
        <!-- auto=false -> dtM value is fixed except for the last substep, which may be shortened to reach the target time. Use only after checking stability for the selected line discretisation and contact parameters. -->
        <!-- Typical robust option for contact-heavy cases: -->
        <dtM value="0.001" auto="true" comment="MoorDynPlus internal step." units_comment="s"/>
        <!-- Alternative fixed-step option (use instead of the previous dtM): -->
        <!-- <dtM value="3.0e-5" auto="false" comment="MoorDynPlus internal step." units_comment="s"/> -->
    </solver>

    <!-- Bottom contact model used when <contact activate="true"/> is enabled in a line. -->
    <solver>
        <kBot value="3.0e6" comment="Bottom stiffness constant. Larger values require smaller dtM. (default=3.0e6)" units_comment="Pa/m"/>
        <cBot value="3.0e5" comment="Bottom damping constant. Large damping can dominate the automatic dtM limit. (default=3.0e5)" units_comment="Pa*s/m"/>
        <friction value="0" comment="General bottom friction coefficient. (default=0.0)"/>
        <fricDamp value="200" comment="Damping coefficient used to model friction with speeds near zero. (default=200.0)" units_comment="N*s/m"/>
        <statDynFricScale value="1.0" comment="Ratio between static and dynamic friction. (default=1.0)"/>
    </solver>

    <!-- Initial-condition dynamic relaxation. -->
    <solver>
        <dtIC value="1.0" comment="Period to analyse convergence of dynamic relaxation for initial conditions. (default=1.0)" units_comment="s"/>
        <cdScaleIC value="5" comment="Factor to scale drag coefficients during dynamic relaxation for initial conditions. (default=5)"/>
        <threshIC value="0.001" comment="Convergence threshold for initial conditions. (default=0.001)"/>
        <tmaxIC value="0" comment="Maximum time for initial conditions without convergence. (default=0)" units_comment="s"/>
    </solver>
)xml";
  fmt+=IFloorGeo::GetXmlFormat();
	fmt+="</moordynplus>\n";
  return fmt;
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void IEnvironment::ReadXml(JXml* sxml,TiXmlElement* lis) {
	const std::string function="ReadXml";
	//-Loads solverOptions or solver zone.
	TiXmlElement* ele=lis->FirstChildElement("solver");
	if(!ele) ele=lis->FirstChildElement("solverOptions");
	if(ele) { //Only one solverOptions or solver
#ifdef DISABLE_DSPH
		sxml->CheckElementNames(ele,false,"gravity timeMax waterDepth kBot cBot waveKin writeUnits friction frictionCoefficient fricDamp statDynFricScale rho cdScaleIC dtIC tmaxIC threshIC dtM freesurface floorgeo");
		G=TFloat3(0,0,-float(std::abs(sxml->ReadElementDouble(ele,"gravity","value",true,9.81))));
		TimeMax=sxml->ReadElementDouble(ele,"timeMax","value",true,UINT32_MAX);  // Time of simulation
#else
		sxml->CheckElementNames(ele,false,"waterDepth depth kBot cBot waveKin writeUnits friction frictionCoefficient fricDamp statDynFricScale rho cdScaleIC dtIC tmaxIC threshIC dtM freesurface floorgeo");
#endif // DISABLE_DSPH

		Depth=sxml->ReadElementDouble(ele,"depth","value",true,DBL_MAX);
		if(Depth==DBL_MAX)
			Depth=sxml->ReadElementDouble(ele,"waterDepth","value",true,DBL_MAX);
		
		Kb=sxml->ReadElementDouble(ele,"kBot","value",true,3.0e6);
		Cb=sxml->ReadElementDouble(ele,"cBot","value",true,3.0e5);
		
		std::string writeUnits_str=sxml->ReadElementStr(ele,"writeUnits","value",true,"yes");
		std::transform(writeUnits_str.begin(),writeUnits_str.end(),writeUnits_str.begin(),::tolower);
		const std::size_t yes=writeUnits_str.find("y");
		const std::size_t no=writeUnits_str.find("n");
		WriteUnits=(yes!=std::string::npos?1:no!=std::string::npos?0:1);
		FricCoeff=sxml->ReadElementDouble(ele,"friction","value",true,DBL_MAX); // general bottom friction coefficient,as a start
		if(FricCoeff==DBL_MAX)FricCoeff=sxml->ReadElementDouble(ele,"frictionCoefficient","value",true,DBL_MAX); // general bottom friction coefficient,as a start
		FricCoeff=(FricCoeff==DBL_MAX?0.0:FricCoeff);
		
		FricDamp=sxml->ReadElementDouble(ele,"fricDamp","value",true,200.0); // a damping coefficient used to model the friction at speeds near zero
		StatDynFricScale=sxml->ReadElementDouble(ele,"statDynFricScale","value",true,1.0); // a ratio of static to dynamic friction (=mu_static/mu_dynamic)
		Rho_w=sxml->ReadElementDouble(ele,"rho","value",true,1000);
		ICDfac=sxml->ReadElementDouble(ele,"cdScaleIC","value",true,5); // factor by which to boost drag coefficients during dynamic relaxation IC generation
		ICdt=sxml->ReadElementDouble(ele,"dtIC","value",true,1.0); // convergence analysis time step for IC generation
		ICTmax=sxml->ReadElementDouble(ele,"tmaxIC","value",true,0); // max time for IC generation
		ICthresh=sxml->ReadElementDouble(ele,"threshIC","value",true,0.001); // threshold for relative change in tensions to call it converged
		FreeSurface=sxml->ReadElementDouble(ele,"freesurface","value",true,0.0);// Water free surface
		DtM0=sxml->ReadElementDouble(ele,"dtM","value",true,0.0001);  // maximum value for desired mooring model time step
		if(sxml->ExistsElement(ele,"dtM"))DtMauto=sxml->GetAttributeBool(ele->FirstChildElement("dtM"),"auto",true,true);
		WaveKin=sxml->ReadElementInt(ele,"waveKin","value",true,0); // Default=0
		if(WaveKin)Log->PrintfWarning("Option \'<waveKin>\' is deprecated. Use section <waves> instead to add wave kinematics.");
		
    //-Loads floor geometry, if defined.
		if(sxml->ExistsElement(ele,"floorgeo")){
			FloorGeo=new IFloorGeo(Log);
			FloorGeo->LoadXml(sxml,ele,FreeSurface,Depth);
		}
		
		//-Next xml elemnt
		ele=ele->NextSiblingElement();
	}
	if(Depth==DBL_MAX && !GetUseFloorGeo())Run_Exceptioon("Water depth or an external sea floor geometry must be defined.");
}

//==============================================================================
/// Returns true when external seabed geometry is enabled.
//==============================================================================
bool IEnvironment::GetUseFloorGeo()const{
	return FloorGeo && FloorGeo->IsEnabled();
}

//==============================================================================
/// Returns seabed Z according to external geometry.
//==============================================================================
double IEnvironment::GetFloorGeoZ(const double x,const double y)const{
	return FloorGeo? FloorGeo->GetBottomZ(x,y): FreeSurface-Depth;
}

//==============================================================================
/// Returns local water depth according to external geometry.
//==============================================================================
double IEnvironment::GetFloorGeoDepth(const tdouble3& p)const{
	return FloorGeo? FloorGeo->GetDepth(p): std::abs(FreeSurface-GetFloorGeoZ(p.x,p.y));
}

//==============================================================================
/// Returns true if point is above or touching seabed.
//==============================================================================
bool IEnvironment::IsInTouchFloorGeo(const tdouble3& p)const{
	return FloorGeo? FloorGeo->IsPointAboveOrTouching(p): p.z+1e-6>=GetFloorGeoZ(p.x,p.y);
}

//==============================================================================
/// Saves VTK with the seabed contact geometry, when enabled.
//==============================================================================
void IEnvironment::SaveFloorGeoVtk(const std::string& dirout)const{
  if(FloorGeo)FloorGeo->SaveVtkContactGeometry(dirout);
}

//==============================================================================
/// Shows object configuration using Log.
//==============================================================================
void IEnvironment::VisuConfig()const{	
  Log->Print ("Environment properties:");	
  Log->Printf("  DtM..........: %g [s] %s",DtM0,DtMauto?"- Auto max":"");
  if(GetUseFloorGeo())FloorGeo->VisuConfig();
  else Log->Printf("  Water Depth..: %g [m]",Depth);
  Log->Printf("  Free Surface.: %g [m]",FreeSurface);
  Log->Printf("  Gravity......: (%g, %g, %g) [m/s^2]",G.x,G.y,G.z);
}
