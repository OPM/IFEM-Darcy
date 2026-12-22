// $Id$
//==============================================================================
//!
//! \file main_Darcy.C
//!
//! \date Mar 27 2015
//!
//! \author Yared Bekele
//!
//! \brief Main program for an isogeometric solver for Darcy flow.
//!
//==============================================================================

#include "CompatibleDarcy.h"
#include "DarcyAdvection.h"
#include "DarcyArgs.h"
#include "DarcyTransport.h"
#include "SIMDarcy.h"
#include "SIMDarcyAdap.h"
#include "SIMDarcySchedule.h"

#include "ASMenums.h"
#include "ASMmxBase.h"
#include "IFEM.h"
#include "Profiler.h"
#include "SIM2D.h"
#include "SIM3D.h"
#include "SIMoptions.h"
#include "SIMSolver.h"
#include "TimeIntUtils.h"
#include "TimeStep.h"


/*!
  \brief Template class for stationary simulator driver.
*/

template<class T> class SIMDarcyStat : public SIMSolverStat<T>
{
public:
  //! \brief The constructor forwards to the parent class constructor.
  explicit SIMDarcyStat(T& s) : SIMSolverStat<T>(s) {}

  //! \brief Returns a const reference to dummy time stepping information.
  const TimeStep& getTimePrm() const
  {
    static TimeStep dummy;
    return dummy;
  }

  //! \brief Dummy method.
  void setStopTime(bool) {}
};


/*!
  \brief Launch a simulator using a specified solver template.
  \param infile The input file to parse
  \param args Darcy arguments
*/

template<class Dim, template<class T> class Solver>
int runSimulator (char* infile, const DarcyArgs& args)
{
  const int torder = TimeIntegration::Order(args.timeMethod);

  Darcy* itg = nullptr;
  std::vector<unsigned char> fields;
  if (ASMmxBase::Type == ASMmxBase::DIV_COMPATIBLE)
  {
    itg = new CompatibleDarcy(Dim::dimension,args.usePiola);
    fields.resize(Dim::dimension+1,1);
  }
  else if (args.tracer)
  {
    itg = new DarcyTransport(Dim::dimension,torder);
    fields.resize(1,2);
  }
  else if (torder > 0)
  {
    itg = new DarcyTransient(Dim::dimension,torder);
    fields.resize(1,1);
  }
  else
  {
    itg = new Darcy(Dim::dimension);
    fields.resize(1,1);
  }

  SIMDarcy<Dim> darcy(itg,fields);
  if (!darcy.setAdaptiveNorm(args.adNorm))
    return 1;

  Solver solver(darcy);

  utl::profiler->start("Model input");

  if (!darcy.read(infile) || !solver.read(infile))
    return 1;

  if (torder > 0 && args.stopTime > 0.0)
    solver.setStopTime(args.stopTime);

  utl::profiler->stop("Model input");

  if (!darcy.preprocess())
    return 2;

  darcy.init();

  if (darcy.opt.dumpHDF5(infile))
    solver.handleDataOutput(darcy.opt.hdf5,darcy.getProcessAdm());

  int res = solver.solveProblem(infile,"Solving Darcy problem");
  if (!res)
    darcy.printFinalNorms(solver.getTimePrm());

  return res;
}


/*!
  \brief Launch a coupled simulator using a specified solver template.
  \param infile The input file to parse
  \param args Darcy arguments
*/

template<class Dim>
int runCoupledSimulator (char* infile, const DarcyArgs& args)
{
  const int torder = TimeIntegration::Order(args.timeMethod);

  Darcy* flow = nullptr;
  std::vector<unsigned char> fields;
  if (ASMmxBase::Type == ASMmxBase::DIV_COMPATIBLE)
  {
    flow = new CompatibleDarcy(Dim::dimension,args.usePiola);
    fields.resize(Dim::dimension+1,1);
  }
  else
  {
    flow = new Darcy(Dim::dimension);
    fields.resize(1,1);
  }

  SIMDarcy<Dim>          darcy(flow,fields);
  SIMDarcyAdvection<Dim> dcadv(new DarcyAdvection(Dim::dimension,torder));
  SIMDarcySchedule<Dim>  schedule(darcy,dcadv);
  SIMSolver              solver(schedule);

  utl::profiler->start("Model input");

  if (!darcy.read(infile))
    return 1;

  ASMmxBase::MixedType ourType = ASMmxBase::Type;
  if (args.useLoworderAD)
    ASMmxBase::Type = ASMmxBase::LOWER_ORDER;
  if (!dcadv.read(infile))
    return 1;
  if (args.useLoworderAD)
    ASMmxBase::Type = ourType;

  if (!schedule.read(infile) || !solver.read(infile))
    return 1;

  if (torder > 0 && args.stopTime > 0.0)
    solver.setStopTime(args.stopTime);

  utl::profiler->stop("Model input");

  if (!darcy.preprocess())
    return 2;

  if (args.useLoworderAD)
    ASMmxBase::Type = ASMmxBase::LOWER_ORDER;
  if (!dcadv.preprocess())
    return 2;
  if (args.useLoworderAD)
    ASMmxBase::Type = ourType;

  darcy.init();
  dcadv.init();
  schedule.setupDependencies();

  if (darcy.opt.dumpHDF5(infile))
    solver.handleDataOutput(darcy.opt.hdf5,
                            darcy.getProcessAdm(),
                            darcy.opt.saveInc,
                            darcy.opt.restartInc);

  int res = solver.solveProblem(infile,"Solving Darcy advection problem");
  if (!res)
    darcy.printFinalNorms(solver.getTimePrm());

  return res;
}


/*!
  \brief Choose a solver template and then launch a simulator.
  \param infile The input file to parse
  \param args Simulator arguments
*/

template<class Dim>
int runSimulator1 (char* infile, const DarcyArgs& args)
{
  bool invalid = true;
  if (ASMmxBase::Type == ASMmxBase::DIV_COMPATIBLE)
  {
    if (args.scheduled)
    {
      if (args.adap)
        std::cerr <<" *** Scheduled div-compatible simulations do not"
                  <<" support adaptive refinement."<< std::endl;
      else if (args.usePiola && Dim::dimension != 2)
        std::cerr <<" *** Scheduled Piola simulations are not yet"
                  <<" supported in 3D."<< std::endl;
      else
        invalid = false;
    }
    else if (args.tracer)
      std::cerr <<" *** The div-compatible formulation does not support"
                <<" monolithic tracer simulations."<< std::endl;
    else if (args.timeMethod != TimeIntegration::NONE)
      std::cerr <<" *** The div-compatible formulation is not yet"
                <<" implemented for transient simulations."<< std::endl;
    else
      invalid = false;
  }
  else if (args.usePiola)
    std::cerr <<" *** Piola mapping requires the div-compatible formulation."
              << std::endl;
  else
    invalid = false;

  if (invalid)
    return 1;
  else if (args.adap)
    return runSimulator<Dim,SIMDarcyAdap>(infile,args);
  else if (args.scheduled)
    return runCoupledSimulator<Dim>(infile,args);
  else if (args.timeMethod != TimeIntegration::NONE)
    return runSimulator<Dim,SIMSolver>(infile,args);
  else
    return runSimulator<Dim,SIMDarcyStat>(infile,args);
}


/*!
  \brief Main program for the isogeometric Darcy solver.

  The input to the program is specified through the following
  command-line arguments. The arguments may be given in arbitrary order.

  \arg \a input-file : Input file with model definition
  \arg -dense :   Use the dense LAPACK matrix equation solver
  \arg -spr :     Use the SPR direct equation solver
  \arg -superlu : Use the sparse SuperLU equation solver
  \arg -samg :    Use the sparse algebraic multi-grid equation solver
  \arg -petsc :   Use equation solver from PETSc library
  \arg -lag : Use Lagrangian basis functions instead of splines/NURBS
  \arg -spec : Use Spectral basis functions instead of splines/NURBS
  \arg -LR : Use LR-spline basis functions instead of tensorial splines/NURBS
  \arg -nGauss \a n : Number of Gauss points over a knot-span in each direction
  \arg -vtf \a format : VTF-file format (-1=NONE, 0=ASCII, 1=BINARY)
  \arg -nviz \a nviz : Number of visualization points over each knot-span
  \arg -nu \a nu : Number of visualization points per knot-span in u-direction
  \arg -nv \a nv : Number of visualization points per knot-span in v-direction
  \arg -nw \a nw : Number of visualization points per knot-span in w-direction
  \arg -hdf5 : Write primary and projected secondary solution to HDF5 file
  \arg -stopTime \a t : Run simulation only up to the specified stop time
  \arg -2D : Use two-parametric simulation driver
  \arg -adap : Use adaptive simulation driver with LR-splines discretization
  \arg -compatible : Use a div-compatible mixed basis
  \arg -piola : Apply Piola mapping to the div-compatible flux basis
  \arg -loworderAD : Use p-1 order basis for tracer concentration field
*/

int main (int argc, char** argv)
{
  Profiler prof(argv[0]);
  utl::profiler->start("Initialization");

  IFEM::Init(argc,argv,"Darcy solver");

  DarcyArgs args;
  char* infile = args.preParse(argc, argv, [argc,argv,&args](int& i) {
                                 if (!strcmp(argv[i],"-stopTime") && i < argc-1)
                                   args.stopTime = atof(argv[++i]);
                                 else
                                   return false;
                                 return true;
                               });
  if (!infile)
  {
    std::cout <<"usage: "<< argv[0]
              <<" <inputfile> [-dense|-spr|-superlu[<nt>]|-samg|-petsc]\n"
              <<"       [-lag|-spec|-LR] [-2D] [-nGauss <n>] [-hdf5]\n"
              <<"       [-vtf <format> [-nviz <nviz>] [-nu <nu>] [-nv <nv>]"
              <<" [-nw <nw>]]\n       [-adap] [-compatible] [-piola]"
              <<" [-stopTime <t>]\n";
    return 0;
  }

  if (args.adap)
    IFEM::getOptions().discretization = ASM::LRSpline;

  IFEM::cout <<"\nInput file: "<< infile;
  IFEM::getOptions().print(IFEM::cout);
  if (ASMmxBase::Type == ASMmxBase::DIV_COMPATIBLE)
    IFEM::cout <<"\nUsing a divergence-compatible Darcy formulation"
               << (args.usePiola ? " with Piola mapping." : ".");
  if (args.tracer || args.scheduled)
    IFEM::cout <<"\nIncluding a tracer field.";
  if (args.timeMethod == TimeIntegration::BE)
    IFEM::cout <<"\nUsing Backward-Euler time stepping.";
  else if (args.timeMethod == TimeIntegration::BDF2)
    IFEM::cout <<"\nUsing BDF2 time stepping.";
  if (args.scheduled)
    IFEM::cout <<"\nUpdating pressure according to a schedule.";
  IFEM::cout << std::endl;

  utl::profiler->stop("Initialization");

  if (args.dim == 3)
    return runSimulator1<SIM3D>(infile,args);
  else if (args.dim == 2)
    return runSimulator1<SIM2D>(infile,args);

  std::cerr <<" *** Sorry, no 1D implementation."<< std::endl;
  return 1;
}
