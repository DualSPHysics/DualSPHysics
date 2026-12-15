#!/bin/bash 

fail () { 
 echo Execution aborted. 
 read -n1 -r -p "Press any key to continue..." key 
 exit 1 
}

# Defines the case name and output directories.

export name=Dambreak
export dirout=${name}_out
export diroutdata=${dirout}/data

# Defines executable paths.

export dirbin=../../../bin/linux
export LD_LIBRARY_PATH=${LD_LIBRARY_PATH}:${dirbin}
export gencase="${dirbin}/GenCase_linux64"
export dualsphysicscpu="${dirbin}/DualSPHysics6.0CPU_linux64"
export dualsphysicsgpu="${dirbin}/DualSPHysics6.0_linux64"
export boundaryvtk="${dirbin}/BoundaryVTK_linux64"
export partvtk="${dirbin}/PartVTK_linux64"
export partvtkout="${dirbin}/PartVTKOut_linux64"
export measuretool="${dirbin}/MeasureTool_linux64"
export computeforces="${dirbin}/ComputeForces_linux64"
export isosurface="${dirbin}/IsoSurface_linux64"
export flowtool="${dirbin}/FlowTool_linux64"
export floatinginfo="${dirbin}/FloatingInfo_linux64"
export tracerparts="${dirbin}/TracerParts_linux64"

option=-1
 if [ -e $dirout ]; then
 while [ "$option" != 1 -a "$option" != 2 -a "$option" != 3 ] 
 do 

    echo -e "The folder "${dirout}" already exists. Choose an option.
  [1]- Delete it and continue.
  [2]- Execute post-processing.
  [3]- Abort and exit.
"
 read -n 1 option 
 done 
  else 
   option=1 
fi 

if [ $option -eq 1 ]; then
# Removes the existing output directory before a new simulation.
if [ -e ${dirout} ]; then rm -r ${dirout}; fi

# Runs the case using its existing execution options.

# Executes GenCase to create initial files for simulation.
${gencase} ${name}_Def ${dirout}/${name} -save:all
if [ $? -ne 0 ] ; then fail; fi

# Executes DualSPHysics to run the SPH simulation.
${dualsphysicsgpu} -gpu ${dirout}/${name} ${dirout}
if [ $? -ne 0 ] ; then fail; fi

fi

if [ $option -eq 2 -o $option -eq 1 ]; then

# Executes PartVTK to create VTK files with fluid particles.
export dirout2=${dirout}/particles
${partvtk} -dirdata ${diroutdata} -savevtk ${dirout2}/PartFluid -onlytype:-all,+fluid -continue:1
if [ $? -ne 0 ] ; then fail; fi

# Executes PartVTKOut to create VTK files with excluded particles.
${partvtkout} -dirdata ${diroutdata} -savevtk ${dirout2}/PartFluidOut -SaveResume ${dirout2}/_ResumeFluidOut
if [ $? -ne 0 ] ; then fail; fi

# Executes MeasureTool to export the selected measurements to CSV files.
export dirout2=${dirout}/measure
${measuretool} -dirdata ${diroutdata} -points elevation.txt -onlytype:-all,+fluid -elevation:0.5 -savecsv ${dirout2}/SurfaceElevation
if [ $? -ne 0 ] ; then fail; fi

# Executes MeasureTool to export the selected measurements to CSV files.
${measuretool} -dirdata ${diroutdata} -points elevation.txt -onlytype:-all,+fluid -elevation:0.5 -hvars:+depthfirst -savecsv ${dirout2}/WaterColumn
if [ $? -ne 0 ] ; then fail; fi

# Executes MeasureTool to export the selected measurements to CSV files.
${measuretool} -dirdata ${diroutdata} -points pressure_points.txt -onlytype:-all,+fluid -vars:-all,+press -kcusedummy:0 -kclimit:0.01 -savecsv ${dirout2}/Pressure
if [ $? -ne 0 ] ; then fail; fi

# Executes IsoSurface to create VTK files with fluid surfaces or slices.
export dirout2=${dirout}/surface
${isosurface} -dirdata ${diroutdata} -saveiso ${dirout2}/Surface 
if [ $? -ne 0 ] ; then fail; fi

fi
if [ $option != 3 ];then
 echo All done
 else
 echo Execution aborted
fi

read -n1 -r -p "Press any key to continue..." key
