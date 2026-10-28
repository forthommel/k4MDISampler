cmake_minimum_required(VERSION 3.15)
project(k4MDISampler LANGUAGES CXX)

include(GNUInstallDirs)
include(cmake/Key4hepConfig.cmake)

if(CMAKE_INSTALL_PREFIX_INITIALIZED_TO_DEFAULT)
  set(CMAKE_INSTALL_PREFIX ${CMAKE_SOURCE_DIR}/InstallArea/ CACHE PATH
    "Install path prefix, prepended onto install directories." FORCE )
endif()
set(CMAKE_MODULE_PATH ${CMAKE_CURRENT_SOURCE_DIR}/cmake ${CMAKE_MODULE_PATH})

find_package(ROOT COMPONENTS RIO Tree REQUIRED)
find_package(Gaudi REQUIRED)
find_package(k4FWCore 1.3.0 REQUIRED)
find_package(EDM4HEP REQUIRED)
find_package(podio REQUIRED)
find_package(HepMC3)  # optional: only HepEvtParticleGun needs it

set(GAUDI_GENCONF_DIR "genConfDir")

add_subdirectory(k4MDISampler)

install(EXPORT ${PROJECT_NAME}Targets
  NAMESPACE ${PROJECT_NAME}::
  FILE "${PROJECT_NAME}Targets.cmake"
  DESTINATION "${CMAKE_INSTALL_LIBDIR}/cmake/${PROJECT_NAME}/")

gaudi_install(CMAKE cmake/${PROJECT_NAME}Config.cmake)
