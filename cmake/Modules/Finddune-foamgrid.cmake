# - Find DUNE foamgrid library
#
# Sets HAVE_DUNE_FOAMGRID and makes the version number available in
# config.h.  Follows the pattern of the Finddune-* modules shipped with
# opm-common.
if(dune-foamgrid_FOUND)
  return()
endif()

if(dune-foamgrid_FIND_REQUIRED)
  find_package(dune-foamgrid CONFIG REQUIRED)
else()
  find_package(dune-foamgrid CONFIG)
endif()

if(dune-foamgrid_FOUND)
  # make version number available in config.h
  include (UseDuneVer)
  find_dune_version ("dune" "foamgrid")

  if(NOT TARGET Dune::FoamGrid)
    add_library(Dune::FoamGrid INTERFACE IMPORTED)
    target_link_libraries(Dune::FoamGrid INTERFACE dunecommon dunegeometry dunegrid)
    target_include_directories(Dune::FoamGrid INTERFACE ${dune-foamgrid_INCLUDE_DIRS})
  endif()

  target_compile_definitions(Dune::FoamGrid INTERFACE HAVE_DUNE_FOAMGRID=1)
endif()
