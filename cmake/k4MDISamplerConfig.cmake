include(CMakeFindDependencyMacro)
find_dependency(k4FWCore REQUIRED)
find_dependency(EDM4HEP REQUIRED)
find_dependency(podio REQUIRED)
find_dependency(ROOT REQUIRED COMPONENTS RIO Tree)

# - Include the targets file to create the imported targets that a client can
# link to (libraries) or execute (programs)
include("${CMAKE_CURRENT_LIST_DIR}/k4MDISamplerTargets.cmake")

include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(k4MDISampler DEFAULT_MSG CMAKE_CURRENT_LIST_FILE)
