set(external_includes)
set(external_libs)
set(sources src/components/EDM4hepPoolSource.cc
            src/components/MDISampler.cc)

if(HepMC3_FOUND)
  list(APPEND sources src/components/HepEvtParticleGun.cc)
  list(APPEND external_libs HepMC3::HepMC3)
else()
  message(STATUS "HepMC3 not found: HepEvtParticleGun is not built")
endif()

find_package(BDSIM)
if(BDSIM_FOUND)
    #file(GLOB bdsim_pg_sources src/components/BDSIMParticleGun.cc)
    #list(APPEND sources ${bdsim_pg_sources})
    #list(APPEND external_includes ${BDSIM_INCLUDE_DIR})
    #list(APPEND external_libs ${BDSIM_LIBRARIES})
endif()

gaudi_add_module(k4MDISamplerPlugins SOURCES ${sources}
                 LINK k4FWCore::k4FWCore
                      k4FWCore::k4Interface
                      Gaudi::GaudiKernel
                      EDM4HEP::edm4hep
                      podio::podioIO
                      ROOT::Core
                      ${external_libs})
target_include_directories(k4MDISamplerPlugins
                           PRIVATE ${external_includes}
                           PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/include> $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

install(TARGETS k4MDISamplerPlugins
        EXPORT k4MDISamplerTargets
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT bin
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT shlib)

install(DIRECTORY include/k4MDISampler
        DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}"
        COMPONENT dev)

