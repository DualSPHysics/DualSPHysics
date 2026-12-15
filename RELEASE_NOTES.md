# Release notes - DualSPHysics

This file preserves historical DualSPHysics package release notes. The format below intentionally follows the original package-note style instead of the current changelog format.

DualSPHysics Package v6.0 (07-07-2026)
======================================
Major SPH Solver novelties:
 - New multi-GPU SPH solver with dynamic load balancing for multi-GPU servers.
 - New single-phase geomechanics solver based on DualSPHysics v5.2 (GEOMECH).
 - New coupling with FEA module based on Project Chrono v9.
 - New restart option for DBC, mDBC, floating bodies and wave generation with AWAS.
 - New restart option for MoorDynPlus and Chrono using saved states.
 - New improved mDBC mode (TanVel0) that impose v=0 to boundary particles velocity with penetration correction.
 - The mDBC kernel correction and penetration control method is also applied to floating body particles.
 - Combination of multiple BC configurations to MK (Mixed BC).
 - A divergence cleaning formulation for filtering acoustic waves.
 - Staggered time-stepping scheme within the TLSPH (FlexStruct).
 - MoorDynPlus v2.2 with one-way fluid-mooring interaction.
 - Project Chrono v9 with significant performance improvements.
 - Wave generation code was included (precompiled JWaveGenLib library dependency removed).
 - Improves I/O error checking and the information provided on binary files.
 - Extends the information about the cause that aborts the execution: infinity or NaN values in particles.
 - New gauge mesh options to store fluid information while reducing the amount of particle data saved.

Major pre-processing novelties:
 - Fluid properties initialisation based on previous 2D or 3D simulations. 
 - Free drawing mode with points defined in external files. 
 - General improvements in performance and memory management.

Major post-processing novelties:
 - New option -elevationrel to compute fluid elevation from bottom line definition (MeasureTool).
 - New option -savevtkmesh to generate VTK files as triangle meshes instead of points with fluid properties like velocity or pressure (MeasureTool).
 - Important performance improvement in moment calculation (ComputeForces).

Other improvements in DualSPHysics solver:
 - Fixed bug on generated meshdata files larger than 4GB.
 - Creates CSV files with excluded boundary particles before aborting execution.
 - Shows information on NaN and infinity values when boundary particles are excluded before aborting execution.
 - Checks NaN values for floating body update computed by SPH and Chrono.
 - Improved pressure calculation using Monaghan’s equation for gamma=7
 - Adds pressure to the VTK and CSV particle files generated during execution.
 - Gauges: Extends the calculation time for gauges when tmax is changed during execution.
 - Gauges: Mesh gauge (<mesh>) provides pressure values computed from the density.
 - Gauges: New option <kcdummyvtk> to remove dummy points in VTK files.
 - Gauges: Checks the configuration parameters for each type of gauge.
 - Gauges: New option <savevtksdir> to create VTK files in different subfolders.
 - Damping: Saves VTK with damping on initial fluid by option svcfgpart.
 - SPH coupling based on near-field flow nesting by relaxation zone with meshdata.
 - Replace the Cubic Spline kernel with Wendland C6.
 - Review the default options: Symplectic and DDT3.
 - Remove obsolete parameters: PosDouble, PartsOutMax, IncZ, DomainFixed, DomainFixedXmin/max, DomainFixedYmin/max, DomainFixedZmin/max.
 - Checks key parameter names against the valid key list.


DualSPHysics Package v5.4 (20-03-2025)
======================================
Major SPH Solver novelties:
 - New variable resolution model.
 - Improved mDBC formulation for density and pressure.
 - New mDBC modes: No-slip and Free-slip.
 - New particle penetration control for new mDBC slip modes.
 - mDBC can be applied to FlexStruct.
 - Major improvement in inlet-outlet by using mesh data.
 - New shifting model with accurate free-surface detection.
 - Filters for output particle data (space saving).
 - New Laminar viscosity option without SPS for performance improvement.
 - Improved implementation for particle arrays on CPU and GPU.
 - New simpler and faster implementation for few floating bodies.
 - Precompiled library dependencies removed (MoorDynPlus, JVtkLib, JNumexLib).

Major pre-processing novelties:
 - Advanced particle generation for variable resolution simulations.
 - Triangles drawing with FreeDraw mode is supported by a new algorithm.
 - Supports new XML-VTK formats of PolyData (VTK, VTP) and UnstructuredGrid (VTU) automatically.
 - External geometries with a huge number of triangles are supported.
 - Major performance and memory usage improvements on advanced drawing mode.
 - Significant performance improvements on automatic normal calculation.
 - Automatic normal calculation supports a large number of triangles and particles.
 - Full definition of normals during pre-processing and storage of data in BI4 files.
 - Evaluates user-defined expressions in <case><execution><special> for output XML.
 - Supports output files larger than 4 GB to generate hundreds of millions of particles.

Major post-processing novelties:
 - Variable resolution output is automatically supported.
 - New option -trackmk to apply MK motion to interpolation points (MeasureTool).
 - Much faster motion processing by avoiding particle data loading (FloatingInfo & BoundaryVTK).
 - Supports files with higher frequency output (FloatingInfo & BoundaryVTK).
 - Improved boxes definition by XML file with many options (FlowTool).

Other improvements in DualSPHysics solver:
 - mDBC: Normals data is loaded from general input file BI4 (GenCase v5.4.350 or higher).
 - Chrono: Force scaling can be applied dynamically by interpolating given values in a time series using <scaleforce> (DSPHChronoLib v4.0.23).
 - Chrono: Save the total forces of floating bodies (fluid+collision+constraints) and the force exerted by spring-damper actuators in CSV files using <savedata> (DSPHChronoLib v4.0.24).
 - Moorings: Improvements for saving data of nodes and segments in CSV files (MoorDynPlus v2.044)
 - Moorings: Lines can have virtual inter connections at both ends (MoorDynPlus v2.043)
 - Moorings: Add latest version of MoorDynPlus v2.1.1
 - Inlet: Definition of inlet velocity as flow in l/s, gal/s or gal/min.
 - Inlet: Velocity definition for circular jet.
 - Inlet: New option <rotateadv> for Davenport chained rotations (includes Euler and Tait-Bryan rotations).
 - Inlet: New rotation options for 2-D and 3-D inlet definitions (line2d, box3d, circle3d, fluid points 2D and 3D).
 - Inlet: Automatic domain calculation from any inlet definition.
 - Inlet: Arbitrary direction for circle3d inlet definition is supported.
 - Inlet: Arbitrary direction for inlet definition based on initial fluid particles is supported.
 - Inlet: Suggest direction vector calculated from 3D particles when not defined in the XML.
 - JMotion: New movement options <mvrotadvfile> and <mvpathfile> for complex rotations and path definition.
 - Improved output on motion and floating bodies information for faster post-processing execution.
 - Higher frequency output data on motion and floating information by TimeOutExtra parameter.
 - OutputParts: New feature to select output particle data according to position, type and mk.
 - OutputParts: New filter option to follow motion of floating bodies.
 - OutputParts: New option for grouping and combining complex filters.
 - OutputParts: Ignore filters every n PARTs or when -svextraparts is applied.
 - New particle arrays implementation (higher level of coding without loss of efficiency).
 - Floatings: Improve performance with many floating bodies using CUDA streams.
 - Parameter PartsOutMax was replaced with MinFluidStop more useful for inlet simulations.
 - Optimisation for Wendland kernels calculation.
 - Improved names and comments for kernel and SPS turbulence model calculation.
 - Displays and saves additional information during the simulation execution.
 - Saves RunPARTs.csv with extra information on simulated PARTs.
 - Use standard error output for exception messages.
 - More user-friendly display of large numbers.
 - Save VTKs files in a new folder called vtks instead of data.
 - Supports active option to enable or disable each parameter (<parameter>).
 - Symmetry: Remove option and code for Symmetry calculation.
 - Improved JDebugXXX code with CSV output and user filters for debug.
 - Improves warnings on wave generation due to user-defined configuration.
 - Fixed bug on predefined velocity with NONE values for floating bodies.
 - Fixed bug in normals with inlet, floating bodies and mDBC.
 - Fixed bug when FtPause, MoorDynPlus and initial floating velocity were used together.

Other improvements in Pre-processing tool (GenCase):
 - Extended memory limits for large and high resolution drawing domains.
 - New parameter "format" to define the output format (VTK, VTP or VTU) for operation <shapeout>.
 - New option <endpoint> for <fillbox>, <redrawbox>, <redrawnearbox>.
 - New operation <rotateadv> for Davenport chained rotations (includes Euler and Tait-Bryan rotations).
 - Clip box operation supports angles as a ParaView filter.
 - More user-friendly display of large numbers.
 - Improved error checking of user-defined configuration.
 - More detailed and clearer error messages.
 - New tracer options for X, Y or Z direction and reverse mode using advanced drawing mode.
 - New option <clipdomain> for drawing external geometry (STL, PLY, VTKs and VTM).
 - ShapeOut operation allows generation of STL files instead of VTK files.
 - New movement options <mvrotadvfile> and <mvpathfile> for complex rotations and path definition.
 - New transformation option drawcenter in <drawfilevtk/vtm/stl/ply/csv> and <drawbody> operations.
 - Fixed performance bug in <fillXXX> operations.
 - Maximum normal size is applied to fix normal output.

Other improvements in Post-processing tools:
 - New option -units to define output units as l/s, gal/s or gal/min (FlowTool).
 - New options for filtering output fields using regular expressions in the XML configuration (FlowTool).
 - New options to compute several water elevations in the same water column (MeasureTool).
 - Option for thousand separators in CSV output and it is disabled by default (FlowTool).
 - New movement options <mvrotadvfile> and <mvpathfile> for complex rotations and path definition (BoundaryVTK).
 - Fixed bug in TKE calculation (MeasureTool).
 - Correction for 2-D isosurfaces to avoid interpolation issues due to y-distance (IsoSurface).
 - Shows clearer information on filter restrictions when generating CSV/ASCII output (ComputeForces).
 - Fixed loss of performance with large arrays in calculations by particle interaction (PartVTK).
 - 3-D Flow calculation starting from points or geometry files (MeasureTool).
 - Fixed error in PartVTK, MeasureTool and others for output with zero particles.
 - Fixed bug using the option -saveposmotion (BoundaryVTK).


DualSPHysics Package v5.2 (01) (09-05-2023)
===========================================
Major SPH Solver novelties:
 - DualSPHysics updated for latest compilers (Visual Studio 2022 (v143), gcc 11.2, CUDA 11.7).
 - DualSPHysics compiled for AMD GPUs as well.
 - mDBC can be applied now to floating bodies.
 - New options to define normal vectors in DualSPHysics.
 - Focused waves generation (1st and 2nd order theory).
 - Lagrangian formulation for flexible-structure interaction (FSI).

Major pre-processing novelties:
 - Advanced method to fill external geometries especially useful for mDBC (filling depth configurable by depthmin and depthmax).
 - Improved management of data for normal vectors (simpler, faster and less space required).
 - Automatic bathymetry from elevation points.
 - Initial distribution with degree of randomness for non-deterministic simulations.
 - Improved initial density gradient for complex simulations.

Major post-processing novelties:
 - New post-processing tool for particle trajectories (TracerParts).
 - New options to calculate fluid elevation and depth.
 - Calculation of fluid energy with PartVTK.
 - Simple definition of measurement positions by execution parameters.
 - Calculation of intrinsic and extrinsic moment forces.

Other improvements in DualSPHysics solver:
 - New option -ddtramp to configure initial ramp for ddt value.
 - CFL number configuration by execution parameters.
 - BoundCorr feature was replaced with mDBC.
 - mDBC: Execution parameter for saving VTK with normals during simulation.
 - Chrono: Chrono features can be used with different RigidAlgorithm options.
 - Moorings: Updates mooring library with MoorDynPlus v2.041.
 - Inlet: Advanced refilling rate to increase performance.
 - GainStroke is applied to stroke calculation for focused waves.
 - Gauges: Add timers for gauge tasks.
 - Fixed calculation of extrapolated velocity for inlet/outlet zones in 3D.
 - Fixed bug in distance restricted to 0.1*dp using shifting (GPU and CPU codes).
 - Fixed bug in variable draft for flap wave generation.

Other improvements in Pre-processing tool (GenCase):
 - New initial density configuration in <constants> for simulations with floating bodies.
 - Normals: Avoids normal data file and creates file with final normals for mDBC.
 - Initials: New option <moverandom> to define random displacements in fluid.
 - Creates VTK with domains of <fillbox>, <redrawnearbox> and <redrawnearbox> for easy check.
 - Surface position can be computed automatically starting from particles and gravity in <densitydepth>.
 - Fixed bug in null triangles in the creation of spheres.

Other improvements in Post-processing tools:
 - Automatic viscosity setting from XML or BI4 for ComputeForces, PartVTK, MeasureTool and IsoSurface.
 - ViscoBoundFactor is supported by ComputeForces, PartVTK, MeasureTool and IsoSurface.
 - Supports single and double precision mixing of PARTs.
 - Fixed bug in -saveenergy option of PartVTK.
 - Fixed sign of pitch rotation (FloatingInfo).
 - Fixed sign of X, Y and Z-axis moment of force (FloatingInfo).
 - Fixed moment force calculation for floating bodies (ComputeForces).


DualSPHysics Package v5.0 (05) (23-05-2022)
===========================================
Improvements in DualSPHysics solver:
 - New option (enabled by default) to remove execution-dependent values from BI4 files.
 - Moorings: Start time of the application of mooring forces with configurable ramp time.
 - Moorings: New VTK files (very light) with moorings.
 - Moorings: Simulation with MoorDynPlus is enabled during FtPause time.
 - Floatings: Improved implementation of external forces on floating bodies.
 - Moorings: Fixed error on angular force exerted by moorings.
 - Moorings: Saves force-points data in PartFloat.fbi4.
 - Restart with Chrono active is allowed by execution option RestartChrono.
 - mDBC: Restart option is supported by mDBC and floatings using JDsExtraData code.
 - MLPistons: Restart option is supported by Multi-Layer Pistons.
 - Handles the error in binary files larger than 4 GB.
 - Damping: New configuration according a cylinder domain.
 - Damping: New configuration according a box domain.
 - Damping: Improved implementation to expand damping options.
 - mDBC: New options (clear, cylinder limits) for normal initialization.
 - Shifting: Fixed bug in distance restricted to 0.1*dp (GPU and CPU codes).
 - Fixed minor bug in JDsTimers code.
 - Improved code on timers, cells and others.
 - MoorDynPlus: Clear content of CSV files on first save (v2.038 / 12-05-2022)
 - MoorDynPlus: Show the maximum stretched length of the line when it is longer than its maximum possible value with seabed interaction (v2.036 / 23-11-2021)
 - MoorDynPlus: dtM can be user-defined or automatically calculated by using: <dtM value="X" auto=[true|false] (default:auto=true)/> (v2.035 / 24-11-2021)
 - MoorDynPlus: Show the initial tensions on the connections of each mooring line and use of a JLog2 to show information about bodies and connections (v2.034 / 24-11-2021)
 - MoorDynPlus: Fix bug in the tangential relative flow calculation (v2.033 / 24-11-2021)
 - MoorDynPlus: Young's Modulus can be defined in the XML input file (<e>) and EA will be calculated by E*Area (v2.032 / 23-11-2021)
 - MoorDynPlus: Show a summary of the line configuration (v2.031 / 23-11-2021)
 - MoorDynPlus: Adjust the dtM used for the time integration and send a warning when it is modified (v2.030 / 23-11-2021)
 - MoorDynPlus: Allow to select different depths for each mooring line (v2.029 / 24-10-2021)
 - MoorDynPlus: Fix bug in volume calculation (v2.028 / 22-10-2021)
 - MoorDynPlus: Allow the use of user-defined variables from the XML (v2.027 / 30-07-2021)
 - MoorDynPlus: Create VTK files of the mooring lines when MoorDynPlus is working standalone and save the nodes as VTK points instead of spheres. (v2.026 / 30-07-2021)
 - MoorDynPlus: Add timer for mooring calculations.
 - BI4-format: Option NoRtimes is enabled by default.

Improvements in Pre-processing tool (GenCase):
 - Handles the error in binary files (bi4 formats) larger than 4 GB.
 - FreeDraw: Improved cylinder drawing.
 - FreeDraw: Fixed minor error when free particles are removed.
 - Command <setmknextauto> is supported by <drawbox>, <drawsphere> and <drawcylinder>.
 - JNumex: It is supported by <drawpoint>, <setlinebegin> and <drawlineto>.
 - JNumex: Fixed minor bug.
 - New operation <drawbathymetry> to define a bathymetry starting from a set of points with many options.
 - Operation <drawfilevtk> supports positions in double precision.
 - FrDraw: Avoid generating different numbers of particles due to minimal differences using drawbox.
 - JNumex: Numeric operations inside text expressions are solved.
 - JNumex: Input text value of the Dp is maintained in the output XML file.
 - It is no longer necessary to provide the output file.
 - New execution option -clean to save a clean version of the configuration XML file.
 - JNumex: New execution option -evars to redefine new values for variables in XML file.
 - JNumex: -evars checks variables and difference between upper and lower case letters.
 - Replace * in output name with input name.
 - Initials: Active attribute is supported by the initial configurations.
 - Initials: OnlyPos option is supported by velocity and density configurations.
 - Initials: New option to define uniform density.
 - Initials: New options <densityuniform>, <densitygradient> and <densitydepth>.
 - New output mode of version info using -ver:X:X.
 - BI4-format: Option NoRtimes is enabled by default.

Improvements in Post-processing tools:
 - Handles the error in binary files (bi4 formats) larger than 4 GB.
 - New output mode of version info using -ver:X:X.
 - BI4-format: Option NoRtimes is enabled by default.
 - BoundaryVTK: The -savemotion option stores the transformation matrix instead of displacements and rotation angles.
 - BoundaryVTK: The option -saveposmotion supports advanced grid point definitions.
 - ComputeForces: New option to compute floating balance data.
 - ComputeForces: Center of floating body for balance (also with moorings) is obtained automatically for option -balancex.
 - ComputeForces: Fixed minor issue on CSV for fixed particles.
 - ComputeForces: New option -fixedfilter to maintain the initial particle selection.
 - ComputeForces: New option -onlyidfile to define id values from a TXT file.
 - IsoSurface: New option -savedepth to create depth data files.
 - MeasureTool: New option -kcmass to enable or disable Kernel Correction on Mass variable.
 - MeasureTool: New option -savecsvnopos to save CSV files per PART data without position values.
 - MeasureTool: New option -pointsdef to define interpolation points by command line.
 - MeasureTool: Saves VTK with initial interpolation points defined by -points or -pointsdef.
 - MeasureTool: New variables available: depth, pressh and pressh0.
 - PartVTK: New variables available: depth, pressh and pressh0.




DualSPHysics Package v5.0 (04) (26-07-2021)
===========================================
Improvements in DualSPHysics solver:
 - mDBC: Minor improvements in calculation of normal vectors.
 - Updates CUDA information for Ampere GPUs (SM 8.0 and 8.6).
 - Initialize: Configuration of some options of <initialize> by execution command.
 - Initialize: New option of <initialize><boundnormal_parts> to define normals starting from particles.
 - Inlet: New option <flowvelocity> to read velocity values as flow velocity [l/s].
 - MoorDynPlus: Save data in CSV using <output> and <savedata> to keep the compatibility with old versions.
 - MoorDynPlus: New method to save the data of the connections of each mooring line in csv files.
 - MoorDynPlus: Disable the exception when the unstretched length of the line is less than the distance between connections.
 - Chrono: Fixed the issue when FtPause is used with Chrono.
 - Chrono: Attach two bodies using <link_pointline>.
 - Chrono: New option to multiply the forces of the bodies by a coefficient by using <scaleforce>.
 - Chrono: New option to use different values of static friction (Sfric) and kinetic friction (Kfric) when a body collides with another.
 - New output section with references to the used features.
Improvements in Pre-processing tool (GenCase):
 - New optional item <pointref> in <definition> to fit according to reference position and Dp value.
 - Supports a more general STL ASCII format.
 - Fixed error in 2-D extrude operation.
 - Improvements in XML programming: 
   - Ignores the creation of new variables when it already exists with the same value.
   - Operation <delvar> to delete variables with wildcards.
   - Operations <varssave> and <varsload> to save and restore state of variables.
Improvements in Post-processing tools:
 - MeasureTool: Computes new height data values (eta,bottom,depthsum,depthmax,depthfirst,depthlast,depthrhop).
 - PartVTK: New computed energy variables (kinetic, potential, internal, total).
 - PartVTK: Automatic option -SaveEnergy to compute the total energy values.
 - MeasureTool: New option -hsort to define sorting mode of height results.
 - PosFilterFile:  (v5.0.155 / 19-05-2021)  
 - All tools: New filtering options. Combination of filters using OR or AND operations.
 - All tools: New filtering options. New XML filter for planes defined by 3 points or point+vector.


DualSPHysics Package v5.0 (03) (25-02-2021)
============================================
Improvements in DualSPHysics solver:
 - Motion: Predefined motion is supported by paddles but applies when wave generation is not active.
 - Fixed bug on OpenMP activation for mDBC and some tasks of Inlet/outlet on CPU.
 - Removes ALMOSTZERO condition in the interaction of ghost nodes for mDBC.
 - Fixed minor bug in Run.csv file when hostname was available.
 - New execution option to fix the cell domain to maximum limits.
 - Improved output format of configuration values according to precision type.

DualSPHysics Package v5.0 (27-01-2021) 
=======================================
Improvements in DualSPHysics solver:
 - Fixed bug on inlet when zsurf is undefined on Linux.
 - Fixed bug on cell-position on GPU when X-Cell higher than 4095 was used.
Improvements in Pre-processing tool (GenCase):
 - New option savenormal in <shapeout> to create VTK with normal lines.
 - Supports negative values in domain size of <clipbox>, <drawbox>, <fillbox>, <redrawbox> and <redrawnearbox>.
 - Operation <frdrawpartsvtk> supports external points with data.
Improvements in Post-processing tools:
 - MeasureTool: Fixed option to save template files.
 - MeasureTool: New option POINTSENDLIST to define interpolation positions.
 - MeasureTool: New option -savecsvpart to create one file per PART.

DualSPHysics Package v5.0 (26-11-2020) 
=======================================
Improvements in DualSPHysics solver:
 - Chrono: New option to impose kfric and sfric value of a body when it collides with another.
 - Chrono: Allow variable stiffness and damping for all kind of ChLinks.
 - Chrono: Shows number of collision shapes.
 - Fixed bug when no fluid or floating particles in velocity reduction and PIPs calculation on GPU.
 - Inlet: Improves the use of interpolated velocity.
 - mDBC: Option MDBCFastSingle for using fast single precision calculation on GPU.  
 - Initialize: New filter onlypos according to particle position.
 - Code cleaning.
Improvements in Pre-processing tool (GenCase):
 - Fixed error in cylinder drawing with FrDraw mode.
 - New options in Initials section of XML to define the velocity or density of fluid particles from mesh-data file.
 - New commands to clip output geometry: <clipdomain>, <clipplane>, <clipbox> and <clipreset>.
 - Clip commands are also applied to draw points.
 - Drawing cylinders with solid mode is best suited to the size of the cylinder.
 - Improvements in XML programming: 
   - String variables are supported by the parameter layers of DrawBox, DrawExtrude, DrawSphere, DrawCylinder, DrawParabolicBeach, DrawRevolution.
   - It is applied to AutoFill in <drawfilevtk>, <drawfilestl>, <drawfileply> and <frdrawpartsvtk>.
   - New fuction rand(vmin,vmax).
   - It is applied to XML operation <setdpctes>.
   - The option IF is supported by section <predefinition>.
   - Supports arrays (variable name + [number] as namenumber variable).
 - Performance improvement (20-150x) in the calculation of normals data.
 - Performance improvement (40-800x) removing overlapped free-particles.
Improvements in Post-processing tools:
 - BoundaryVTK: Supports PartFloatMotion.fbi4 with position data and high frequency.
 - BoundaryVTK: New option -motionfocus to move boundaries according to selected Mk.
 - FloatingInfo: Saves acceleration data from new format of PartFloat.fbi4.
 - FloatingInfo: Supports PartFloatMotion.fbi4 with high frequency data.
 - FloatingInfo: PartMotion.fbi4 is used with -savemotion option improving the performance.
 - BIFileInfo: New tool to export structure and data of binary files.
 - MeasureTool: Computes Turbulent Kinetic Energy (TKE).
General:
 - Ignores empty execution parameters to avoid problems and other improvements.
  

DualSPHysics Package v5.0 (24-07-2020) [NEW RELEASE]
=====================================================
Novelties in pre-processing tools:
 - New mode to create particles at free positions instead of following the cartesian grid
 - Definition of variables in the XML file that makes easier the particle generation of complex cases with GenCase and the configuration of DualSPHysics
 - Computation of normal vectors for boundary particles (to be used with new boundary conditions)
 - Option to create several layers of particles (to be used with new boundary conditions)
Novelties simulating fluid-driven objects:
 - Problems dealing with objects with density very different from water are solved
 - Floating objects can be combined with imposed linear and angular velocity
New SPH formulations:
 - Density Diffusion Term (DDT) [Fourtakas et al. 2019]
 - Modified Dynamic Boundary Conditions (mDBC) [English et al. 2019]
Improvements in performance:
 - Both CPU and GPU implementations use now double precision for arrays of position and for updating magnitudes
 - GPU executions are more efficient using relative position of the particles instead of absolute position
 - Greater robustness, usability and efficiency of the inlet/outlet implementation
New coupling with MoorDynPlus+ library:
 - Mooring lines can be simulated modelling axial elasticity and bottom friction
 - Several mooring lines can be connected to a floating device and a mooring line can be connected to different floating devices
 - Numerical tensions are solved at fairleads and anchor points
 - Maximum breaking tension can be also defined by the user
New functionalities in the coupling with Project Chrono:
 - Collisions can be solved using non-smooth contacts or smooth contacts
 - Multicore implementation is now available for collisions
 - Springs can be simulated as linear dampers or using Coulomb friction
 - New constraints such as “pulleys” are now possible
New rheology models, non-Newtonian formulations and multiphase flows:
 - Velocity gradients calculated by a finite differences method (FDM) or an SPH gradient
 - Explicit calculation of shear rates and apparent viscosity for non-Newtonian fluids
 - Viscous forces modelled by the [Morris et al. 1997] operator or the SPH deviatoric stress tensor
 - Combination of Newtonian and non-Newtonian fluids (Newtonian, dilatant and pseudo-plastic) using the generalised Herschel–Bulkley-Papanastasiou model
 - Capable of modelling Power law, Bingham and any other non-linear fluid
 - Platform for implementation of any non-Newtonian formulation
 - Up to nine different phases per simulation
Improved documentation:
 - New structure of the online Documentation
 - XML_GUIDE for Open boundaries, Chrono, MoorDynPlus, mDBC and multi-phase


DualSPHysics Package v5.0 beta (26-04-2020)
=======================================
 - Inlet: Interpolated velocity with AWAS to generate waves.
 - AccInput: Supports a time interval for activation. 
 - AccInput: External linear and angular acceleration also for floating bodies.
 - BondaryVTK: Major improvements in performance.
 - Chrono: Smooth Contacts with OpenMP.


DualSPHysics Package v5.0 beta (06-04-2020)
============================================
 - Novelties in pre-processing tools
   - New mode to create particles at free positions instead of following the cartesian grid
   - Definition of variables in the XML file that makes easier the particle generation of complex cases with GenCase and the configuration of DualSPHysics
   - Computation of normal vectors for boundary particles (to be used with new boundary conditions)
   - Option to create several layers of particles (to be used with new boundary conditions)
  
 - Novelties simulating fluid-driven objects
   - Problems dealing with objects with density very different from water are solved
   - Floating objects can be combined with imposed linear and angular velocity

 - New SPH formulations
   - Density Diffusion Term (DDT) [Fourtakas et al. 2020]
   - Modified Dynamic Boundary Conditions (mDBC) [English et al. 2019]

 - Improvements on performance
   - GPU executions are more efficient using relative position of the particles instead of absolute position
   - Greater robustness, usability and efficiency of the inlet/outlet implementation
  
 - New coupling with MoorDynPlus+ library
   - Mooring lines can be simulated modelling axial elasticity and bottom friction
   - Several mooring lines can be connected to a floating device and a mooring line can be connected to different floating devices
   - Numerical tensions are solved at fairleads and anchor points
   - Maximum breaking tension can be also defined by the user

 - New functionalities in the coupling with Project Chrono
   - Collisions can be solved using non-smooth contacts or smooth contacts
   - Multicore implementation is now available for collisions
   - Springs can be simulated as linear dampers or using Coulomb friction
   - New constraints such as "pulleys" are now possible

 - New rheology models, non-Newtonian formulations and multiphase flows
   - Velocity gradients calculated by a finite differences method (FDM) or an SPH gradient
   - Explicit calculation of shear rates and apparent viscosity for non-Newtonian fluids
   - Viscous forces modelled by the [Morris et al. 1997] operator or the SPH deviatoric stress tensor
   - Combination of Newtonian and non-Newtonian fluids (Newtonian, dilatant and pseudo-plastic) using the generalised Herschel–Bulkley-Papanastasiou model
   - Capable of modelling Power law, Bingham and any other non-linear fluid
   - Platform for implementation of any non-Newtonian formulation
   - Up to nine different phases per simulation
  
 - Improved documentation
   - New structure of the Documentation
   - XML_GUIDE for Open boundaries, Chrono, MoorDynPlus, mDBC and multi-phase

#########################################################################################  

DualSPHysics Package v4.4 (12-02-2020)
=======================================
 - Inlet: Fixed minor bug in system update step for inlet/outlet particles.
 - Several improvements in wave generation:
   - Fixed bug when piston with AWAS does not start in x=0.
   - Wave generation uses the gravity value of simulation.
   - Several <savemotion> can be defined for each paddle.
   - <savemotion> uses TimeMax and TimePart of the simulation by default.

DualSPHysics Package v4.4 (19-01-2020)
=======================================
 - Several improvements in inlet/outlet code:
   - Three options for refilling mode (Simple-Full, Simple-Zsurf, Advanced).
   - Three options for input treatment (No changes, Convert, Remove).
   - Shows warnings for problematic combinations of configurations.
   - Generates error for invalid combinations of configurations.
   - Checks XML configuration.
 - GenCase: Improved numerical expression engine and other improvements.
 - Improves force computation using relative position (PosCell) instead of PosDouble on GPU.
 - New zones definition for Shifting application.
 - Allows for compilation without any precompiled library dependence: VtkLib (VTK format files), ChronoLib (Chrono coupling) and WaveGen (Wave-Paddles, Multi-Layer Pistons and Relaxation Zones).
 - New XML parameter FtIgnoreFtRadius to ignore floating radius according periodic dimension.
 - New XML parameter WrnPartsOut to active/disable warning according to number of out particles.

DualSPHysics Package v4.4 (05-12-2019)
=======================================
 - Several improvements in GenCase:
   - Concave shapes are supported by drawpolygon, drawpyramid, drawprism and drawbeach.
   - Fixed bug when gravity is zero and drawing some concave shapes.
   - New operation <drawfilecsv> to draw bathymetry starting from a CSV file.
   - Checks GenCase version according "requiredversion" in XML.
   - Checks valid elements in XML operations.

DualSPHysics Package v4.4 (12-11-2019)
=======================================
 - Fixed bug in 1st order correction used in Inlet & BoundCorr features for 3D simulations.
 - Adds VS projects for CPU compilation without CUDA SDK installation.
 - GenCase: New XML operations <drawextrude> and <drawfilecsv>.

DualSPHysics Package v4.4 (04-11-2019)
=======================================
 - Removes CUDA library dependencies in LiquidGas and LiquidSediment approaches.
 - GenCase: New XML operations.

DualSPHysics Package v4.4 (25-09-2019)
=======================================
 - Improved scripts to launch the simulations.
 - Improved exception management and other improvements in the code.
 - DeltaSPH parameter was replaced by DensityDT and DensityDTvalue parameters.
 - Fixed minor bug in Inlet code when userefilling=true on CPU.

DualSPHysics Package v4.4 (23-06-2019)
=======================================
 - Fixed bug in fun::::FileType() for files larger than 2GB.


DualSPHysics Package v4.4 (18-06-2019)
=======================================
 - Fixed bug in previous version using AWAS.
 - Check that the values read from XML are valid integer or real numbers.
 - PartVTK: New option -symparts to create mirrored particles for simulations with Symmetry.
 - GenCase: New option for drawing different layers in drawbox operation.
 - GenCase: New variant of <drawbox> using endpoint instead of size.


DualSPHysics Package v4.4 (24-05-2019)
=======================================
 - Symmetry in plane y=0 for CPU and GPU simulations on 3D. The code of gauges and post-processing tools were also updated for symmetry calculations in the edge.
 - GenCase: New option AutoFill in <drawfilestl>, <drawfilevtk> and <drawfileply> to fill external geometries automatically.


DualSPHysics Package v4.4 (11-04-2019)
=======================================
 - Coupling with chrono
   - Folder in examples\chrono
   - XML templates in doc\xml_format: _FmtXML_Chrono.xml
 - Coupling with wave propagation models
   - Folder in examples\wavecoupling
   - XML templates in doc\xml_format: _FmtXML_MLPistons.xml & _FmtXML_RelaxationZones.xml
 - Open boundaries; inlet and outlet conditions
   - Folder in examples\inletoutlet
   - XML templates in doc\xml_format: _FmtXML_InOut.xml
 - Gauge system to measure water level, fluid velocity and forces during the simulation.
 - Several improvements in Chrono feature:
   - Several links with the same bodies are allowed since the name is corrected automatically.
   - PointLine link also defines not spheric joints using rotvector and rotvector2.
   - Improved representation of PointLine link.
 - ReadSwash2: Allows the use of DYN as NONST in SWS files.
 - ComputeForces: Allows to compute moment about an axis.
 - Solitary waves: Generation using 3 different theorie & multiple solitary waves.
 - Damping: Saves VTK scheme of damping configuration and improves XML configuration to define domain for damping.  
 - Motion constraints for floating bodies using SPH, DEM or Chrono.  
 - Simulationdomain: New definition of domain limits.

  
DualSPHysics Package v4.2 (04-06-2018)
=======================================
 - Updates Visual Studio project and Makefiles for CUDA 9.2.
 - Code changes to improve compatibility with new features.
 - DualSPHysics output data directories are created automatically when necessary.
 - Updates post-processing tools for automatically creating the output directories
 - Updated examples using new features on automatic output directory creation.
 - Important improvements in wave generation:
   - Computes X-velocity for irregular 2nd order waves.
   - Velocity for regular waves 1st and 2nd order using flaps is saved in CSV files.
   - The theory for 2nd order irregular waves using flap was implemented.
 - Minor fixes:
   - CaseDambreak_FileBoxes.txt
   - Fixed Makefiles for Linux when gcc 5 is used.
   - EXP_FloatingWavesVal_Hadzic_et_al_2005.ods

  
DualSPHysics Package v4.2 (11-05-2018)
=======================================
 - New structure of package (now linux and windows in only one package)
 - Multiphase code: LiquidGas
   - Source code and examples
 - New capacity to simulate up to 65,000 floating or moving bodies
   - Pre-processing and post-processing tools are adapted to this
   - Compiling option for this functionality
 - Wave generation and absorption
   - 2nd Order Stokes: piston and flap
   - Passive absorption using sponge layers
   - Active absorption: AWAS for piston
 - New test cases (all can be visualised in Youtube)
   - Poiseuille flow
   - Many floating objects
   - Dike with AWAS where overtopping is computed
 - New post-processing tools
   - FlowTool.exe; to compute inflow, outflow… overtopping!
   - IsoSurface.exe; now also creates slices
 - Graphical User Interface using FreeCAD
   - DesignSPHysics: http://design.sphysics.org/
 - Advanced visualisation using Blender
   - VisualSPHysics: http://visual.sphysics.org/
 - Other changes
   - Several bugs are solved: shifting correction and others reported by users
   - CUDA 9.1
   - Visual Studio Community 2015 (free)
   - Improvements in the code documentation (WIKI)
   - Improved implementation of floating objects to facilitate coupling with other models
   - New functionalities in the XML of GenCase to create more complex cases
   - New output VTK file 1000 times less heavy to easily visualise huge cases
 -  New license of the code: LGPL v2.1 - GNU Lesser General Public License (LGPL)
   - Software can be incorporated into both free software and proprietary software
   - Developers and companies can integrate LGPL software into their software without being required to release the source code of their own software-parts
   - Libraries linked to DualSPHysics can be closed source
   - LGPL can be used in commercial applications
