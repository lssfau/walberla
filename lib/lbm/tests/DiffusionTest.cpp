//======================================================================================================================
//
//  This file is part of waLBerla. waLBerla is free software: you can 
//  redistribute it and/or modify it under the terms of the GNU General Public
//  License as published by the Free Software Foundation, either version 3 of 
//  the License, or (at your option) any later version.
//  
//  waLBerla is distributed in the hope that it will be useful, but WITHOUT 
//  ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or 
//  FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License 
//  for more details.
//  
//  You should have received a copy of the GNU General Public License along
//  with waLBerla (see COPYING.txt). If not, see <http://www.gnu.org/licenses/>.
//
//! \file DiffusionTest.cpp
//! \ingroup lbm
//! \author Matthias Markl <matthias.markl@fau.de>
//! \brief Calculates temporal evolution of a temperature profile driven by a cosinus velocity profile over time
//!
//! Configuration:
//!  -d   physical diffusivity
//!  -dx  space discretization
//!  -dt  time discretization
//!  -dv  delta diffusive value
//!  -v   maximum velocity in dim direction
//!  -dim orientation of block setup, x = 0, y = 1, z = 2
//!  -err maximum mean error
//!  -c   corrected model = 1, normal model = 0
//! Setup:
//!  - periodic in x, y and z coordinate
//!  - no hydrodynamic computations
//!  - comparison with analytical solution in each timestep
//
// @see Chopard et.al.: The lattice Boltzmann advection-diffusion model revisited
//
//======================================================================================================================

#include "walberla/lbm/boundary/SimpleDiffusionDirichlet.h"
#include "walberla/lbm/field/Adaptors.h"
#include "walberla/lbm/field/Adaptors.h"
#include "walberla/lbm/field/AddToStorage.h"
#include "walberla/lbm/field/MacroscopicValueCalculation.h"
#include "walberla/lbm/field/PdfField.h"
#include "walberla/lbm/lattice_model/D3Q19.h"
#include "walberla/lbm/sweeps/CellwiseSweep.h"
#include "walberla/lbm/vtk/Density.h"

#include "walberla/blockforest/Initialization.h"
#include "walberla/blockforest/communication/UniformBufferedScheme.h"

#include "walberla/core/Abort.h"
#include "walberla/core/DataTypes.h"
#include "walberla/core/OpenMP.h"
#include "walberla/core/waLBerlaBuildInfo.h"
#include "walberla/core/cell/CellInterval.h"
#include "walberla/core/cell/CellSet.h"
#include "walberla/core/cell/CellVector.h"
#include "walberla/core/config/Config.h"
#include "walberla/core/debug/TestSubsystem.h"
#include "walberla/core/math/Constants.h"
#include "walberla/core/math/IntegerFactorization.h"
#include "walberla/core/mpi/Environment.h"
#include "walberla/core/stringToNum.h"

#include "walberla/domain_decomposition/SharedSweep.h"

#include "walberla/field/AddToStorage.h"
#include "walberla/field/FlagField.h"
#include "walberla/field/GhostLayerField.h"
#include "walberla/field/adaptors/AdaptorCreators.h"
#include "walberla/field/communication/PackInfo.h"
#include "walberla/field/iterators/FieldPointer.h"

#include "walberla/timeloop/SweepTimeloop.h"

#include "walberla/vtk/VTKOutput.h"

#include <functional>
#include <string>


namespace walberla {

using flag_t = uint8_t;
using vec3_t = Vector3<real_t>;

using ScalarField = GhostLayerField< real_t, 1 >;
using VectorField = GhostLayerField< vec3_t, 1 >;
using MyFlagField = FlagField<flag_t>;

using AdvDiffLatticeModel_Corr = lbm::D3Q19< lbm::collision_model::SRT, true, lbm::force_model::Correction<VectorField>, 1 >;
using AdvDiffLatticeModel_None = lbm::D3Q19< lbm::collision_model::SRT, true, lbm::force_model::None,                    1 >;

const FlagUID& getFluidFlag(){ static FlagUID uid( "Fluid" ); return uid; }


//********************************************************************************************************************************
// Create Adv Diff PDF Field
template< typename AdvDiffLatticeModel >
BlockDataID createAdvDiffPdfField( shared_ptr<StructuredBlockStorage> blockStorage, const BlockDataID & oldMomDensity, real_t omega );

template< >
BlockDataID createAdvDiffPdfField<AdvDiffLatticeModel_Corr>( shared_ptr<StructuredBlockStorage> blockStorage, const BlockDataID & oldMomDensity, real_t omega ){
   AdvDiffLatticeModel_Corr advDiffLatticeModel = AdvDiffLatticeModel_Corr( lbm::collision_model::SRT( omega ), lbm::force_model::Correction<VectorField>( oldMomDensity ) );
   return lbm::addPdfFieldToStorage( blockStorage, "PDF field", advDiffLatticeModel, vec3_t(), 0_r );
}

template< >
BlockDataID createAdvDiffPdfField<AdvDiffLatticeModel_None>( shared_ptr<StructuredBlockStorage> blockStorage, const BlockDataID &, real_t omega ){
   AdvDiffLatticeModel_None advDiffLatticeModel = AdvDiffLatticeModel_None( lbm::collision_model::SRT( omega ) );
   return lbm::addPdfFieldToStorage( blockStorage, "PDF field", advDiffLatticeModel, vec3_t(), 0_r );
}
//********************************************************************************************************************************


//********************************************************************************************************************************
// Create Flag Field
MyFlagField* flagFieldCreationFunction( IBlock * const block, StructuredBlockStorage * const storage )
{
   auto field = new MyFlagField(
            storage->getNumberOfXCells( *block ), // number of cells in x direction
            storage->getNumberOfYCells( *block ), // number of cells in y direction
            storage->getNumberOfZCells( *block ), // number of cells in z direction
            1);     // ghost layers

   auto flag = field->registerFlag( getFluidFlag() );
   field->set( flag );

   return field;
}
//********************************************************************************************************************************


//********************************************************************************************************************************
// Helper Functions
void incTimeFunc( uint_t& timestep ){ ++timestep; }

void hydroFunc( IBlock* block, BlockDataID velFieldID, const vec3_t& u, const real_t tperiod, const uint_t& timestep )
{
   block->getData<VectorField>( velFieldID )->set( u*cos( real_c(timestep) * tperiod ) ); 
}

void prepFunc( const real_t u, const real_t dv, const real_t D, const real_t cperiod, const real_t tperiod, const uint_t& timestep, real_t& cosi, real_t& sisi, real_t& sexp )
{
   const real_t argument = u * cperiod / tperiod * real_c( sin( tperiod*real_c(timestep) ) );
   cosi = real_c( cos( argument ) );
   sisi = real_c( sin( argument ) );
   sexp = dv * real_c( exp( - cperiod*cperiod*D*real_c(timestep) ) );
}

template< typename AdvDiffPDFField >
void testFunc( IBlock* block, BlockDataID srcFieldID, const uint_t dim, const real_t v, const real_t cperiod, const real_t& cosi, const real_t& sisi, const real_t& sexp, real_t& E_mean_ )
{
   auto srcField = block->getData<AdvDiffPDFField>( srcFieldID );

   for( auto it = srcField->beginXYZ(); it != srcField->end(); ++it )
   {
      const real_t arg = cperiod * ( real_c( it.cell()[dim] ) + real_c(0.5) );
      const real_t ana = v + sexp * ( real_c( cos(arg) )*cosi + real_c( sin(arg) )*sisi );
      const real_t num = lbm::getDensity( srcField->latticeModel(), it );
      E_mean_ += (ana-num) * (ana-num);
   }
}
//********************************************************************************************************************************

template< typename AdvDiffLatticeModel >
int run( int argc, char **argv )
{
   // typedefs
   using AdvDiffStencil = typename AdvDiffLatticeModel::Stencil;
   using AdvDiffPDFField = lbm::PdfField<AdvDiffLatticeModel>;

#ifdef _OPENMP
   omp_set_num_threads( std::max( omp_get_num_threads()>>1, 4 ) );
#endif

   // --- physical default values --- //
   const real_t size[] = { 1_r, 1_r, 1_r };
   const real_t v      = 1_r;

   real_t time = 0.2_r;
   real_t err  = 0_r;
   real_t d    = 1e-6_r;
   real_t dx   = 0.01_r;
   real_t dt   = 0.001_r;
   real_t dv   = 1.0_r;
   real_t u_in = 1_r;
   uint_t dim  = uint_t{ 2u    };

   bool useVTK = false;
   bool quiet  = false;

   // --- read arguments --- //
   if( argc > 1 ) {
      std::vector<std::string> args( argv, argv + argc );
      for( uint_t i = 1; i < uint_c(argc); ++i ) {
              if( std::string(argv[i]) == "-d"      )   d      = stringToNum<real_t>( args[++i] );
         else if( std::string(argv[i]) == "-dim"    )   dim    = stringToNum<uint_t>( args[++i] );
         else if( std::string(argv[i]) == "-dx"     )   dx     = stringToNum<real_t>( args[++i] );
         else if( std::string(argv[i]) == "-dt"     )   dt     = stringToNum<real_t>( args[++i] );
         else if( std::string(argv[i]) == "-dv"     )   dv     = stringToNum<real_t>( args[++i] );
         else if( std::string(argv[i]) == "-v"      )   u_in   = stringToNum<real_t>( args[++i] );
         else if( std::string(argv[i]) == "-t"      )   time   = stringToNum<real_t>( args[++i] );
         else if( std::string(argv[i]) == "-err"    )   err    = stringToNum<real_t>( args[++i] );
         else if( std::string(argv[i]) == "--quiet" )   quiet  = true;
         else if( std::string(argv[i]) == "--vtk"   )   useVTK = true;
         else if( std::string(argv[i]) == "-c"      )   ++i;
         else if( argv[i][0] != '-' ){
            WALBERLA_ABORT( "Usage: -option value" );
         } else
            WALBERLA_LOG_WARNING( "Ignore unknown option " << argv[i++] );
      }
   }

   // --- make dimensionless --- //
   const uint_t timesteps = uint_t( time / dt );

   uint_t cells[]   = { uint_t{1u}, uint_t{1u}, uint_t{1u} };
   cells[dim] = uint_c( size[dim] / dx );

   if(!quiet) WALBERLA_LOG_RESULT( "Simulate " << cells[dim] << " cells in " << timesteps << " timesteps " );

   const real_t D     = d * dt / dx / dx;
   const real_t tau   = 3_r * D + real_c(0.5);
   const real_t omega = 1_r / tau;

   vec3_t u;
   u[dim] = u_in;
   u = u / dx * dt;

   if(!quiet) WALBERLA_LOG_RESULT( " -> u   = " << u   );
   if(!quiet) WALBERLA_LOG_RESULT( " -> tau = " << tau );

   const real_t tperiod = 2_r * math::pi / real_c( timesteps  );
   const real_t cperiod = 2_r * math::pi / real_c( cells[dim] );

   // --- create blockstorage --- //
   auto blockStorage = blockforest::createUniformBlockGrid(
      1,        1,        1,             // blocks/processes in x/y/z direction
      cells[0], cells[1], cells[2],      // cells per block in x/y/z direction
      dx,                                // cell size
      true,                              // one block per process
      true,     true,    true,           // periodicity
      false );

   // --- create fields --- //
   BlockDataID oldMomDensity = field::addToStorage<VectorField>( blockStorage, "Old Momentum Density", vec3_t(), field::fzyx, uint_t{0u} );

   BlockDataID srcFieldID = createAdvDiffPdfField<AdvDiffLatticeModel>( blockStorage, oldMomDensity, omega );

   BlockDataID velFieldID  = field::addToStorage<VectorField>( blockStorage, "Velocity field", Vector3<real_t>() );
   BlockDataID flagFieldID = blockStorage->template addStructuredBlockData<MyFlagField>( &flagFieldCreationFunction, "Flag field" );

   // --- additional sweep variables --- //
   real_t E_mean_ ( 0_r  );
   uint_t timestep( uint_t{0u} );
   real_t cosi(0_r), sisi(0_r), sexp(0_r);

   // --- data init --- //
   for( auto block = blockStorage->begin(); block != blockStorage->end(); ++block ){
      auto srcField = block->template getData< AdvDiffPDFField >( srcFieldID    );
      auto oMDField = block->template getData< VectorField     >( oldMomDensity );
      for( auto it = srcField->beginXYZ(); it != srcField->end(); ++it ){
         lbm::setToEquilibrium<AdvDiffLatticeModel>( it, u, v + dv * real_c( cos( ( real_c( it.cell()[dim] ) + real_c(0.5) ) * cperiod ) ) );
         oMDField->get(it.x(),it.y(),it.z()) = u * lbm::getDensity( srcField->latticeModel(), it );
      }
   }

   blockforest::communication::UniformBufferedScheme< AdvDiffStencil > flagScheme( blockStorage );
   flagScheme.addPackInfo( make_shared< field::communication::PackInfo< MyFlagField > >( flagFieldID ) );
   flagScheme.communicate();

   // --- timeloop setup --- //
   SweepTimeloop timeloop( blockStorage->getBlockStorage(), timesteps );

   blockforest::communication::UniformBufferedScheme< AdvDiffStencil > scheme( blockStorage );
   scheme.addPackInfo( make_shared< field::communication::PackInfo<  AdvDiffPDFField > >( srcFieldID ) );
   timeloop.addFuncBeforeTimeStep( scheme, "Communication" );

   timeloop.add() << Sweep( [&] (IBlock* block) { hydroFunc(block, velFieldID, u, tperiod, timestep); }, "Hydro Func" );

   timeloop.add() << Sweep( makeSharedSweep( lbm::makeCellwiseAdvectionDiffusionSweep< AdvDiffLatticeModel, VectorField, MyFlagField >(
                                                srcFieldID, velFieldID, flagFieldID, getFluidFlag() ) ), "LBM_SRT" );

   timeloop.add() << BeforeFunction( [&] { prepFunc(u[dim], dv, D, cperiod, tperiod, timestep, cosi, sisi, sexp); }, "prepare test" )
                  << Sweep         ( [&] (IBlock* block) { testFunc<AdvDiffPDFField>(block, srcFieldID, dim, v, cperiod, cosi, sisi, sexp, E_mean_); }, "Test Func" )
                  << AfterFunction ( [&] { incTimeFunc(timestep); }, "increment time" );

   // --- run timeloop --- //

   if( !quiet )
   {
      WcTimingPool timeloopTiming;
      timeloop.run( timeloopTiming );
      timeloopTiming.logResultOnRoot();
   }
   else
   {
      timeloop.run( );
   }

   if( useVTK )
   {
      auto vtkOut = vtk::createVTKOutput_BlockData( *blockStorage, "fields", 1u, 0u, false, "vtk_out/DiffusionTest" );
      auto densityWriter  = make_shared<lbm::DensityVTKWriter<AdvDiffLatticeModel>>( srcFieldID, "E" );
      vtkOut->addCellDataWriter( densityWriter );
      vtkOut->write();
   }

   E_mean_ /= real_c(timesteps) * real_c(cells[dim]);
   if( err > 0_r && E_mean_ > err ){
      WALBERLA_ABORT( "E_mean = " << E_mean_ << " > " << err );
   } else {
      if(!quiet) WALBERLA_LOG_RESULT( "E^2 = " << E_mean_ << " E^1 = " << sqrt(E_mean_) );
   }

   return 0;
}

} // namespace walberla



int main(int argc, char **argv)
{
   using namespace walberla;

   debug::enterTestMode();
   mpi::Environment env( argc, argv );
   bool corr = true;
   for( int i=0; i<argc; ++i ){
      if( std::string(argv[i]) == "-c" ){
         corr = std::atoi( argv[++i] ) != 0;
         break;
      }
   }

   if( corr )
      return run< AdvDiffLatticeModel_Corr >( argc, argv );
   else
      return run< AdvDiffLatticeModel_None >( argc, argv );
}
