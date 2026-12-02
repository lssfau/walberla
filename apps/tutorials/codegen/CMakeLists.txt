# Code Generation Tutorials

if( WALBERLA_BUILD_WITH_CODEGEN AND WALBERLA_BUILD_LEGACY_LBM )

    #   Tutorial 1: Heat Equation with pystencils
    walberla_generate_target_from_python( NAME CodegenHeatEquationKernel
        FILE HeatEquationKernel.py
        OUT_FILES HeatEquationKernel.cpp HeatEquationKernel.h )

    add_executable( 01_CodegenHeatEquation 01_CodegenHeatEquation.cpp )
    target_link_libraries ( 01_CodegenHeatEquation PRIVATE walberla::walberla walberla::pde CodegenHeatEquationKernel
            walberla::compiler_flags )

    #   Tutorial 2: lbmpy Lattice Model Generation
    waLBerla_link_files_to_builddir( *.prm )
    
    walberla_generate_target_from_python( NAME 02_LBMLatticeModelGenerationPython
        FILE 02_LBMLatticeModelGeneration.py
        OUT_FILES   SRTLatticeModel.cpp SRTLatticeModel.h 
                    SRTPackInfo.cpp SRTPackInfo.h )

    add_executable ( 02_LBMLatticeModelGenerationApp 02_LBMLatticeModelGeneration.cpp )
    target_link_libraries( 02_LBMLatticeModelGenerationApp PRIVATE walberla::walberla walberla::lbm
            02_LBMLatticeModelGenerationPython walberla::compiler_flags )

    #   Tutorial 3: Advanced lbmpy Code Generation
    walberla_generate_target_from_python( NAME 03_AdvancedLBMCodegenPython
        FILE 03_AdvancedLBMCodegen.py
        OUT_FILES   CumulantMRTSweep.${WALBERLA_CODEGEN_FILE_SUFFIX} CumulantMRTSweep.h
                    CumulantMRTPackInfo.${WALBERLA_CODEGEN_FILE_SUFFIX} CumulantMRTPackInfo.h
                    InitialPDFsSetter.${WALBERLA_CODEGEN_FILE_SUFFIX} InitialPDFsSetter.h
                    CumulantMRTNoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX} CumulantMRTNoSlip.h)

    if(WALBERLA_BUILD_WITH_GPU_SUPPORT)
        add_executable ( 03_AdvancedLBMCodegenApp 03_AdvancedLBMCodegen.cpp )
        target_link_libraries ( 03_AdvancedLBMCodegenApp PRIVATE walberla::walberla walberla::gpu walberla::lbm
                03_AdvancedLBMCodegenPython walberla::compiler_flags )
    else()
        add_executable ( 03_AdvancedLBMCodegenApp 03_AdvancedLBMCodegen.cpp )
        target_link_libraries ( 03_AdvancedLBMCodegenApp PRIVATE walberla::walberla walberla::lbm
                03_AdvancedLBMCodegenPython walberla::compiler_flags )
    endif()

    #   Tutorial 4: Advanced lbmpy Code Generation with Complex geometry
    if ( WALBERLA_BUILD_WITH_OPENMESH )

        # Links obj files in PROJECT_ROOT_DIR/extra/mesh/data to build dir.
        waLBerla_link_geometry_to_builddir(cube.obj)
        waLBerla_link_geometry_to_builddir(bunny.obj)
        
        waLBerla_link_files_to_builddir( "04_LBComplexGeometryConfig.py" )

        set(TUT4_OUT_FILES)
        list(APPEND TUT4_OUT_FILES
            FreeSlipBC.h FreeSlipBC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            NoSlipBC.h NoSlipBC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            NoSlipQBBBC.h NoSlipQBBBC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            ObjNoSlipQBBBC.h ObjNoSlipQBBBC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            UBBBC.h UBBBC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            OutflowBC.h OutflowBC.${WALBERLA_CODEGEN_FILE_SUFFIX}
            LBComplexGeometryStorageSpecification.h LBComplexGeometryStorageSpecification.${WALBERLA_CODEGEN_FILE_SUFFIX}
            LBComplexGeometrySweepCollection.h LBComplexGeometrySweepCollection.${WALBERLA_CODEGEN_FILE_SUFFIX}
            LBComplexGeometryBoundaryCollection.h
            InfoHeader.h
        )

        set( TUT4_DEPENDENCIES walberla::walberla walberla::lbm walberla::lbm_generated walberla::mesh
                walberla::python_coupling 04_LBComplexGeometryPython )
        
        if(WALBERLA_BUILD_WITH_GPU_SUPPORT)
            list(APPEND TUT4_DEPENDENCIES walberla::gpu)
        endif()
        
        walberla_generate_target_from_python( 
                NAME 04_LBComplexGeometryPython
                FILE 04_LBComplexGeometry.py
                CODEGEN_CFG 04_codegen
                OUT_FILES  ${TUT4_OUT_FILES}
            )

        add_executable ( 04_LBComplexGeometryCodeGen 04_LBComplexGeometry.cpp )
        target_link_libraries( 04_LBComplexGeometryCodeGen PRIVATE ${TUT4_DEPENDENCIES} walberla::compiler_flags )
    endif()

endif()