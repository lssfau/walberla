waLBerla_link_files_to_builddir(*.prm)
waLBerla_link_files_to_builddir(*.py)

waLBerla_generate_target_from_python(NAME BenchmarkPhaseFieldCodeGen
        FILE multiphase_codegen.py
        OUT_FILES initialize_phase_field_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_phase_field_distributions.h
        initialize_velocity_based_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_velocity_based_distributions.h
        phase_field_LB_step.${WALBERLA_CODEGEN_FILE_SUFFIX} phase_field_LB_step.h
        hydro_LB_step.${WALBERLA_CODEGEN_FILE_SUFFIX} hydro_LB_step.h
        PackInfo_phase_field_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_phase_field_distributions.h
        PackInfo_phase_field.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_phase_field.h
        PackInfo_velocity_based_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_velocity_based_distributions.h
        GenDefines.h)

if (WALBERLA_BUILD_WITH_GPU_SUPPORT )
    add_executable ( benchmark_multiphase benchmark_multiphase.cpp InitializerFunctions.cpp multiphase_codegen.py )
    target_link_libraries ( benchmark_multiphase PRIVATE walberla::walberla walberla::gpu walberla::python_coupling
            walberla::lbm_generated BenchmarkPhaseFieldCodeGen walberla::compiler_flags )
else ()
    add_executable ( benchmark_multiphase benchmark_multiphase.cpp InitializerFunctions.cpp multiphase_codegen.py )
    target_link_libraries ( benchmark_multiphase PRIVATE walberla::walberla walberla::python_coupling
            walberla::lbm_generated BenchmarkPhaseFieldCodeGen walberla::compiler_flags )
endif (WALBERLA_BUILD_WITH_GPU_SUPPORT )

