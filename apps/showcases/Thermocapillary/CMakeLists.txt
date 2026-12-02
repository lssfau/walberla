waLBerla_link_files_to_builddir(*.prm)
waLBerla_link_files_to_builddir(*.py)
waLBerla_link_files_to_builddir(*.obj)

waLBerla_generate_target_from_python(NAME ThermocapillaryGen
        FILE thermocapillary_codegen.py
        OUT_FILES initialize_phase_field_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_phase_field_distributions.h
        initialize_velocity_based_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_velocity_based_distributions.h
        initialize_thermal_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_thermal_distributions.h
        phase_field_LB_step.${WALBERLA_CODEGEN_FILE_SUFFIX} phase_field_LB_step.h
        phase_field_LB_NoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX} phase_field_LB_NoSlip.h
        hydro_LB_step.${WALBERLA_CODEGEN_FILE_SUFFIX} hydro_LB_step.h
        hydro_LB_NoSlip.${WALBERLA_CODEGEN_FILE_SUFFIX} hydro_LB_NoSlip.h
        hydro_LB_UBB.${WALBERLA_CODEGEN_FILE_SUFFIX} hydro_LB_UBB.h
        thermal_LB_step.${WALBERLA_CODEGEN_FILE_SUFFIX} thermal_LB_step.h
        thermal_LB_DiffusionDirichlet_static.${WALBERLA_CODEGEN_FILE_SUFFIX} thermal_LB_DiffusionDirichlet_static.h
        thermal_LB_DiffusionDirichlet_dynamic.${WALBERLA_CODEGEN_FILE_SUFFIX} thermal_LB_DiffusionDirichlet_dynamic.h
        thermal_LB_NeumannByCopy.${WALBERLA_CODEGEN_FILE_SUFFIX} thermal_LB_NeumannByCopy.h
        initialize_rk2.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_rk2.h
        rk2_first_stage.${WALBERLA_CODEGEN_FILE_SUFFIX} rk2_first_stage.h
        rk2_second_stage.${WALBERLA_CODEGEN_FILE_SUFFIX} rk2_second_stage.h
        initialize_rk4.${WALBERLA_CODEGEN_FILE_SUFFIX} initialize_rk4.h
        rk4_first_stage.${WALBERLA_CODEGEN_FILE_SUFFIX} rk4_first_stage.h
        rk4_second_stage.${WALBERLA_CODEGEN_FILE_SUFFIX} rk4_second_stage.h
        rk4_third_stage.${WALBERLA_CODEGEN_FILE_SUFFIX} rk4_third_stage.h
        rk4_fourth_stage.${WALBERLA_CODEGEN_FILE_SUFFIX} rk4_fourth_stage.h
        PackInfo_phase_field_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_phase_field_distributions.h
        PackInfo_velocity_based_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_velocity_based_distributions.h
        PackInfo_thermal_field_distributions.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_thermal_field_distributions.h
        PackInfo_phase_field.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_phase_field.h
        PackInfo_temperature_field.${WALBERLA_CODEGEN_FILE_SUFFIX} PackInfo_temperature_field.h
        ContactAngle.${WALBERLA_CODEGEN_FILE_SUFFIX} ContactAngle.h
        GenDefines.h)


set ( ThermoCapillary_DEPENDENCIES walberla::walberla walberla::lbm
        walberla::python_coupling ThermocapillaryGen )

if ( WALBERLA_BUILD_WITH_GPU_SUPPORT )
    list ( APPEND ThermoCapillary_DEPENDENCIES walberla::gpu )
endif ()

add_executable ( thermocapillary thermocapillary.cpp PythonExports.cpp InitializerFunctions.cpp
        thermocapillary_codegen.py )
target_link_libraries ( thermocapillary PRIVATE ${ThermoCapillary_DEPENDENCIES} walberla::compiler_flags )
