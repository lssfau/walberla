waLBerla_link_files_to_builddir(*.prm)
waLBerla_link_files_to_builddir(*.py)
waLBerla_link_files_to_builddir(*.obj)

waLBerla_generate_target_from_python(NAME PhaseFieldCodeGenGPU
        FILE multiphase_codegen.py
        OUT_FILES initialize_phase_field_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_phase_field_distributions.h
        initialize_velocity_based_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_velocity_based_distributions.h
        phase_field_LB_step.${WALBERLA_CODEGEN_FILE_SUFFIX} phase_field_LB_step.h
        phase_field_LB_NoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX} phase_field_LB_NoSlip.h
        hydro_LB_step.${WALBERLA_CODEGEN_FILE_SUFFIX} hydro_LB_step.h
        hydro_LB_NoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX} hydro_LB_NoSlip.h
        PackInfo_phase_field_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_phase_field_distributions.h
        PackInfo_phase_field.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_phase_field.h
        PackInfo_velocity_based_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_velocity_based_distributions.h
        ContactAngle.${WALBERLA_CODEGEN_FILE_SUFFIX} ContactAngle.h
        GenDefines.h)

add_executable ( multiphaseGPU multiphase.cpp PythonExports.cpp InitializerFunctions.cpp util.cpp
        multiphase_codegen.py )
target_link_libraries (multiphaseGPU PRIVATE walberla::walberla walberla::gpu walberla::python_coupling walberla::lbm
        PhaseFieldCodeGenGPU walberla::compiler_flags )
