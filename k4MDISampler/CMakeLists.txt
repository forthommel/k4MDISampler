set(external_includes)
set(external_libs)
set(sources src/components/EDM4hepPoolSource.cc
            src/components/HepEvtParticleGun.cc
            src/components/MDISampler.cc)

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
                      HepMC3::HepMC3
                      ${external_libs})
target_include_directories(k4MDISamplerPlugins
                           PRIVATE ${external_includes}
                           PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_LIST_DIR}/include> $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

install(TARGETS k4MDISamplerPlugins
        EXPORT k4MDISamplerTargets
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}" COMPONENT bin
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}" COMPONENT shlib
        COMPONENT dev)

