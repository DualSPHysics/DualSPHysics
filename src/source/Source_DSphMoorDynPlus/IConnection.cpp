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

/// \file IConnection.cpp \brief Implements the class \ref IConnection.

#include "IConnection.h"
#include "IEnvironment.h"
#include "ILine.h"
#include "FunMoorDynPlus.h"

//-Tools from DualSPHysics
#include "Functions.h"
#include "FunctionsMath.h"

//==============================================================================
/// Constructor.
//==============================================================================
IConnection::IConnection(JLog2* log,TpConnection tpc):Log(log),Type(tpc){
	Reset();
	ClassName="IConnection";
}

//==============================================================================
/// Destructor.
//==============================================================================
IConnection::~IConnection(){
	Reset();
	Log=NULL;
}

//==============================================================================
/// Initialization of variables.
//==============================================================================
void IConnection::Reset() {
  UseMass=Disabled=UseVol=false;
  ZAuto=false;

  TimeStep=T0=0; NumExec=0;
  ConM=0; ConV=0; ConCdA=0; ConCa=0;
  Ref=0; AttachCount=0; AttachCount=0;

  Pos=TDouble3(0);  ForceIni=TDouble3(0);
  R=TDouble3(0);    R_ves=TDouble3(0);
  Rd=TDouble3(0);   Rd_ves=TDouble3(0);
  Fnet=TDouble3(0); Fnet_i=TDouble3(0);
  Q=TDouble3(0);    RHS=TDouble3(0);
  M=M_i=S=TMatrix3d(0);

  Attached.clear(); Top.clear();
}	

//==============================================================================
/// Loads initial conditions of XML object.
//==============================================================================
void IConnection::LoadXml(JXml* sxml,const std::string& place,TiXmlElement* elec,int id) {
	std::string function="LoadXml";
	//TiXmlNode* node=sxml->GetNode(place,false);
	//if(!node)Run_Exceptioon("Cannot find the element \'"+place+"\'.");
	if(!elec)Run_Exceptioon("Cannot find the element \'"+place+"\'.");
	ReadXml(sxml,elec,id);
}

//==============================================================================
/// Returns XML format options for dynamic connections declared in <connects>.
//==============================================================================
std::string IConnection::GetXmlFormatConnect(){
	std::string fmt=R"xml(
<!-- --------------------------------------------------------------------------- -->
<!-- *** Shared connections in <moordynplus>.<connects>.							   		 *** -->
<!-- --------------------------------------------------------------------------- -->
<moordynplus>
    <connects>
        <connect conref="0" x="-50.0" y="0.0" z="-20.0" M="1000" V="120" comment="Shared dynamic connection." units_comment="x/y/z:m, M:kg, V:m^3" />
        <connect conref="1" x="-60.0" y="0.0" z="-20.0" M="1000" V="120" comment="Shared dynamic connection." units_comment="x/y/z:m, M:kg, V:m^3">
            <coeffini cda="0.0" ca="0.0" comment="Optional hydrodynamic coefficients for dynamic connect nodes." units_comment="cda:m^2"/>
        </connect>
    </connects>
</moordynplus>
)xml";
  return fmt;
}

//==============================================================================
/// Returns XML format options for line-local connections.
//==============================================================================
std::string IConnection::GetXmlFormatLineConnections(){
  return R"xml(        <vesselconnection bodyref="45" x="0.5" y="0.0" z="-2.0" M="0" V="0" comment="Fairlead linked to a body reference." units_comment="x/y/z:m, M:kg, V:m^3"/>
        <fixconnection x="-0.5" y="0.0" z="auto" M="0" V="0" comment="Fixed anchor. z can be numeric or 'auto' when <floorgeo> is enabled." units_comment="x/y/z:m, M:kg, V:m^3"/>
        <connect conref="1" comment="Reference to a shared dynamic connection in <connects>."/>
)xml";
}

//==============================================================================
/// Reads list of initial conditions in the XML node.
//==============================================================================
void IConnection::ReadXml(JXml* sxml,TiXmlElement* eleConn,int id) {
	std::string function="ReadXml";
	//-Loads connections zones.
	std::string value=eleConn->Value(); // Text of connection tag

	//-If the current connection tag exists
	if(eleConn) {
		Idn=id; //Stores a sequential number of connections for each connection

		//-Check if z attribute is "auto" for automatic bathymetry lookup
		if(sxml->ExistsAttribute(eleConn,"z")) {
			std::string zval=sxml->GetAttributeStr(eleConn,"z",false);
			if(zval=="auto") {
				ZAuto=true;
				//-Read x and y separately, z will be set from bathymetry
				Pos.x=sxml->GetAttributeDouble(eleConn,"x",false);
				Pos.y=sxml->GetAttributeDouble(eleConn,"y",false);
				Pos.z=DBL_MAX;  //-Temporary value, will be set from bathymetry in SetEnv() or Setup()
			} else {
				//-Normal case: z is a numeric value
				Pos=sxml->GetAttributeDouble3(eleConn);
			}
		} else {
			//-z attribute not specified, use default parsing
			Pos=sxml->GetAttributeDouble3(eleConn);
		}

	 	//-Gets Mass and volum attributes
		ConM=sxml->GetAttributeDouble(eleConn,"M",true,0);
		ConV=sxml->GetAttributeDouble(eleConn,"V",true,0);
		if(ConM!=0)UseMass=true;
		if(ConV!=0)UseVol=true;

		//-Gets forces
		//if(sxml->ExistsElement(eleConn,"forceini")){
		//	TiXmlElement* eleConnF=eleConn->FirstChildElement("forceini");
		//	ForceIni=sxml->GetAttributeDouble3(eleConnF);
		//}
	}
}

//==============================================================================
///  Makes the setup for this IConnection. Initializes the position of this
//==============================================================================
void IConnection::Setup(IEnvironment* env_in) {
	Env=env_in;
	R=Pos;

	//-Double-check: if z="auto" and not yet set, query bathymetry or waterdepth
	if(ZAuto && Env && Pos.z==DBL_MAX) {
		double zfloor=0;

		//-Check if external bottom geometry is available
		if(Env->GetUseFloorGeo()) zfloor=Env->GetFloorGeoZ(Pos.x,Pos.y);
		else { //-Use water depth as fallback
			const double depth=Env->GetDepth();
			if(depth != DBL_MAX) zfloor=-depth;
		}
		//-Apply the computed Z coordinate
		R.z=zfloor;
		Pos.z=zfloor;
	}
}

//==============================================================================
// This function handles assigning a line to a connection node
//==============================================================================
void IConnection::AddLineToConnect(ILine* line) {
	if(std::find(Attached.begin(),Attached.end(),line)==Attached.end()) {
		//-Attached doesn't contain line
		unsigned top=line->GetN(); // Gets the number of segments
		const IConnection* startnode=line->GetStartNode();
		if(startnode==this)top=0;
		Attached.push_back(line);
		Top.push_back(top);
		AttachCount += 1;
	}
}

//==============================================================================
/// Restores dynamic state for restart.
//==============================================================================
void IConnection::SetRestartState(bool disabled,const tdouble3& pos
  ,const tdouble3& vel,const tdouble3& fnet,const tdouble3& rhs
  ,const tdouble3& rves,const tdouble3& rdves,double t0,double timestep)
{
  Disabled=disabled;
  R=pos;
  Rd=vel;
  Fnet=fnet;
  RHS=rhs;
  R_ves=rves;
  Rd_ves=rdves;
  T0=t0;
  TimeStep=timestep;
}

////==============================================================================
///// Function to return net force on fairlead (just to allow public reading of Fnet)
////==============================================================================
//void IConnection::GetFnet(tdouble3& fnet_out) {
//	fnet_out=Fnet;
//	//fnet[2] += M[0][0]*(-env.g); // add weight  NO this is already in Fnet !!! (removed Oct 20)
//	// should it include inertial "force"?  i.e.	for(int J=0; J<3; J++)  fnet += M[I][J]*acceleration[J]
//}

//==============================================================================
/// Initialize Positions and velocities of fairlead.
/// pX -> Positions sent by LinesInit()
//==============================================================================
void IConnection::InitFairlead(const tdouble3 pX,const tmatrix3d& transMat) {
	std::string function="InitFairlead";
	Run_Exceptioon(fun::PrintStr("This function is only valid for fairlead connections."));
}

//==============================================================================
/// Initialize the positions and velocities of this IConnection
//==============================================================================
void IConnection::InitConnect(double* X) {
	std::string function="InitConnect";
	Run_Exceptioon(fun::PrintStr("This function is only valid for connect connections."));
}

//==============================================================================
/// Helper function to sum forces and mass from attached lines
/// Used for connect dynamics and fair/anch tensions
//==============================================================================
void IConnection::GetNetForceAndMass() {
	// loop through each connected line,summing to get the final result
	const unsigned Nl=AttachCount;				// Number of attached line segments
	// clear before re-summing
	Fnet=TDouble3(0);	M=TMatrix3d(0);

	// loop through attached lines
	for(unsigned l=0;l<Nl;l++) {	// get quantities
		if(Top[l]==0) (Attached[l])->GetAnchStuff(Fnet_i,M_i);// if attached to bottom/anchor of a line...
		else 	        (Attached[l])->GetFairStuff(Fnet_i,M_i);// attached to top/fairlead
		// sum quantities
		Fnet=Fnet+Fnet_i;
		M=M+M_i;
	}
	PrepareMassVol();
	// add Constant quantities for IConnection if applicable from input file
	const float buoyancy=float(ConV*(Env->GetRho_w())-ConM);
	const tdouble3 gforce=ToTDouble3((Env->GetG())*buoyancy); // Buoyancy and weight of the connection
	Fnet.x+=ForceIni.x+gforce.x;
	Fnet.y+=ForceIni.y+gforce.y;
	Fnet.z+=ForceIni.z+gforce.z;
	M=M+ConM;
}

//==============================================================================
/// This function calculates the Mass and Volumn of the Connect Connections if
/// the user didn't introduce value for them
//==============================================================================
void IConnection::CalculateMassVol(){
	//-Calculates Mass
	if(!UseMass){
		ConM=0;
		unsigned numF=0; //Number of connects that are "Fairs"
		for(unsigned lm=0; lm<AttachCount; lm++){
			const unsigned posm=Top[lm]; //Gets the node of this connection in the current line
			if(posm>0){
				ConM+=Attached[lm]->GetM(posm);
				numF++;
			} //If the connect is an "fairlead"
		}
		ConM /= numF ? numF : 1; //Divides by number of lines that have Connect<------>Anchor Connections
	}
	//-Calculates Volumn
	if(!UseVol){
		ConV=0;
		for(unsigned lv=0; lv<AttachCount; lv++){
			const unsigned posv=Top[lv];//Gets the node of this connection in the current line
			if(posv>0) ConV+=Attached[lv]->GetV(0)*posv*Attached[lv]->GetLength();
		}
	}
	if(NumExec>2){UseMass=UseVol=true; }
	else NumExec++;
}

//==============================================================================
/// This is the function that updates the States. Also includes hydrodynamic forces
//==============================================================================
void IConnection::DoRHS(const double* X,double* Xd,double time) {
	std::string function="DoRHS";

	TimeStep=time;
	Run_Exceptioon(fun::PrintStr("DoRHS() is only valid for connect connections."));
}

//==============================================================================
/// Called at the beginning of each coupling step to update the boundary conditions
/// (fairlead kinematics) for the proceeding line time steps
//==============================================================================
void IConnection::InitiateStep(const tdouble3 rFairIn,const tdouble3 rdFairIn
   ,const double time) {
	T0=time; // set start time for BC functions
}

//==============================================================================
/// Updates the positions and velocities for the tine passed
//==============================================================================
void IConnection::UpdateFairlead(const double time) {
	std::string function="UpdateFairlead";
	TimeStep=time;
	Run_Exceptioon(fun::PrintStr("UpdateFairlead() is only valid for fairlead connections."));
}

//==============================================================================
/// Returns the connection Type
//==============================================================================
std::string IConnection::GetTypeStr()const {
	std::string tp="";
	switch (Type){
		case fixed  : tp="Anchor" ; break;
		case vessel : tp="Fair";    break;
		case connect: tp="Connect"; break;
		default: Run_Exceptioon(fun::PrintStr("Wrong connection Type given. Something's not right.")); 	break;
	}
	return (tp);
}

//==============================================================================
/// Visualises the properties of the connection
//==============================================================================
void IConnection::VisuProperties()const{
	printf("Connection=%u:\n",Idn);
	printf("  R...:"); printf(" (%g,%g,%g)\n",  R.x,  R.y,   R.z);
	printf("  Rd..:"); printf(" (%g,%g,%g)\n",  Rd.x,Rd.y,Rd.z);
	printf("  Q...:"); printf(" (%g,%g,%g)\n",   Q.x,   Q.y,   Q.z);
	printf("  Fnet:"); printf(" (%g,%g,%g)\n",Fnet.x,Fnet.y,Fnet.z);
}

//##############################################################################
//# IAnchor
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
IAnchor::IAnchor(JLog2* log):IConnection(log,TpConnection::fixed){
	ClassName="IAnchor";
}

//==============================================================================
/// Reads anchor connection data.
//==============================================================================
void IAnchor::ReadXml(JXml* sxml,TiXmlElement* elec,const int id){
	IConnection::ReadXml(sxml,elec,id);
}

//##############################################################################
//# IFairlead
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
IFairlead::IFairlead(JLog2* log):IConnection(log,TpConnection::vessel){
	ClassName="IFairlead";
}

//==============================================================================
/// Reads fairlead connection data.
//==============================================================================
void IFairlead::ReadXml(JXml* sxml,TiXmlElement* elec,const int id){
	IConnection::ReadXml(sxml,elec,id);
	Ref=sxml->GetAttributeUnsigned(elec,"bodyref",false);
}

//==============================================================================
/// Initialize positions and velocities of fairlead.
//==============================================================================
void IFairlead::InitFairlead(const tdouble3 pX,const tmatrix3d& transMat){
	R=Pos;
	R_ves=R;
	Rd=TDouble3(0);
	Rd_ves=TDouble3(0);
}

//==============================================================================
/// Updates fairlead boundary conditions for the following line time steps.
//==============================================================================
void IFairlead::InitiateStep(const tdouble3 rFairIn,const tdouble3 rdFairIn,const double time){
	T0=time;
	R_ves=rFairIn;
	Rd_ves=rdFairIn;
}

//==============================================================================
/// Updates fairlead position and velocity.
//==============================================================================
void IFairlead::UpdateFairlead(const double time){
	TimeStep=time;
	R=R_ves+Rd_ves*(time-T0);
	Rd=Rd_ves;
}

//##############################################################################
//# IConnect
//##############################################################################
//==============================================================================
/// Constructor.
//==============================================================================
IConnect::IConnect(JLog2* log):IConnection(log,TpConnection::connect){
	ClassName="IConnect";
}

//==============================================================================
/// Reads connect connection data.
//==============================================================================
void IConnect::ReadXml(JXml* sxml,TiXmlElement* elec,const int id){
	IConnection::ReadXml(sxml,elec,id);
	Ref=sxml->GetAttributeUnsigned(elec,"conref",false);
	if(sxml->ExistsElement(elec,"coeffini")){
		const TiXmlElement* eleCoeff=elec->FirstChildElement("coeffini");
		ConCdA=sxml->GetAttributeDouble(eleCoeff,"cda",false);
		ConCa=sxml->GetAttributeDouble(eleCoeff,"ca",false);
	}
}

//==============================================================================
/// Initialize positions and velocities of dynamic connect.
//==============================================================================
void IConnect::InitConnect(double* X){
	X[3+0]=R.x; X[3+1]=R.y; X[3+2]=R.z;
	X[  0]=Rd.x;X[  1]=Rd.y;X[  2]=Rd.z;
}

//==============================================================================
/// Prepares dynamic connect mass/volume.
//==============================================================================
void IConnect::PrepareMassVol(){
	CalculateMassVol();
}

//==============================================================================
/// Updates dynamic connect states.
//==============================================================================
void IConnect::DoRHS(const double* X,double* Xd,double time){
	TimeStep=time;
	if(TimeStep==0) {
		for(int i=0;i<3;i++) {
			Xd[3+i]=X[i];
			Xd[i]=0.;
			fmdp::UpdateStates(3,X,Xd,TMatrix3d(0),TDouble3(0));
		}
	}
	else {
		R =TDouble3(X[3+0],X[3+1],X[3+2]);
		Rd=TDouble3(X[  0],X[  1],X[  2]);
		Fnet.x-=0.5*(Env->GetRho_w())*Rd.x*abs(Rd.x)*ConCdA;
		Fnet.y-=0.5*(Env->GetRho_w())*Rd.y*abs(Rd.y)*ConCdA;
		Fnet.z-=0.5*(Env->GetRho_w())*Rd.z*abs(Rd.z)*ConCdA;
		M=M+ConV*(Env->GetRho_w())*ConCa;
		S=fmath::InverseMatrix3x3(M);
    //-Update states
		fmdp::UpdateStates(3,X,Xd,S,Fnet);
	}
}
