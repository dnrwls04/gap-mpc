cmake_minimum_required(VERSION 3.16)
project(gap_mpcc_node)
find_package(ament_cmake REQUIRED)
install(PROGRAMS scripts/gap_mpcc_node DESTINATION lib/${PROJECT_NAME})
set(runtime_modules acados_controller cached_scan_field complete_reference
    footprint global_reference local_reference mpcc_controller native_geometry
    release_config smooth_corridor unicorn_adapter unicorn_shadow_node vehicle_profile)
foreach(module IN LISTS runtime_modules)
  install(FILES gap_mpcc/${module}.py DESTINATION lib/${PROJECT_NAME}/python)
endforeach()
install(FILES gap_mpcc/native/geometry.cpp DESTINATION lib/${PROJECT_NAME}/python/native)
install(DIRECTORY launch DESTINATION share/${PROJECT_NAME})
ament_package()
