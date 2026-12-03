cmake_minimum_required(VERSION 3.16)
project(CATSSphericalFarm LANGUAGES CXX)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
get_filename_component(DLM_ROOT "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
option(FARM_REBUILD_CATS "Build today's shared core from repository sources" ON)
set(CATS_PREFIX "${DLM_ROOT}/install" CACHE PATH "Existing CATS prefix (validation only with rebuild OFF)")
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin" CACHE PATH "Farm executable output directory")
set(FARM_LIBRARY_OUTPUT_DIRECTORY "" CACHE PATH "Optional isolated shared-library output directory")
find_package(ROOT REQUIRED COMPONENTS Core RIO Hist Tree Graf Gpad MathCore Minuit)
find_package(GSL REQUIRED)
find_package(Threads REQUIRED)
if(FARM_REBUILD_CATS)
  find_package(OpenMP REQUIRED)
  add_library(CATS_farm SHARED

  ${DLM_ROOT}/CATS/CATS.cpp
  ${DLM_ROOT}/CATS/CATS3D.cpp
  ${DLM_ROOT}/CATS/CATS3D_Spherical.cpp
  ${DLM_ROOT}/CATS/CATS3D_LCMSBoost.cpp
  ${DLM_ROOT}/CATS/CATS3D_SphericalKernel.cpp
  ${DLM_ROOT}/CATS/CATStools.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_Ck.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_ResponseMatrix.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_CkDecomp.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_Source.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_StefanoPotentials.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_Potentials.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_CkModels.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_CkDecomposition.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_Fitters.cpp
  ${DLM_ROOT}/CATS_Extentions/DLM_WfModel.cpp
  ${DLM_ROOT}/DLM_CppTools/DLM_CppTools.cpp
  ${DLM_ROOT}/DLM_MathTools/DLM_Integration.cpp
  ${DLM_ROOT}/DLM_MathTools/DLM_Random.cpp
  ${DLM_ROOT}/DLM_MathTools/DLM_Bessel.cpp
  ${DLM_ROOT}/DLM_MathTools/DLM_MathFunctions.cpp
  ${DLM_ROOT}/DLM_MathTools/DLM_Fit.cpp
  ${DLM_ROOT}/DLM_MathTools/DLM_RootFinder.cpp
  ${DLM_ROOT}/DLM_MathTools/DLM_Unfold.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_CRAB_PM.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_SubPads.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_DrawingTools.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_FSI_Wrapper.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_HistoAnalysis.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_RootWrapper.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_MultiFit.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_DecayMatrix.cpp
  ${DLM_ROOT}/DLM_RootTools/DLM_RootFit.cpp
  )
  target_include_directories(CATS_farm PUBLIC ${DLM_ROOT}/CATS ${DLM_ROOT}/CATS_Extentions ${DLM_ROOT}/DLM_CppTools ${DLM_ROOT}/DLM_MathTools ${DLM_ROOT}/DLM_RootTools ${ROOT_INCLUDE_DIRS})
  foreach(gsl_include IN LISTS GSL_INCLUDE_DIRS)
    target_include_directories(CATS_farm PUBLIC "${gsl_include}/gsl")
  endforeach()
  # Apple Accelerate must precede GSL's reference CBLAS in the link order.
  # Otherwise cblas_dgemm silently binds to libgslcblas and ignores VECLIB threads.
  if(APPLE)
    find_library(ACCELERATE_FRAMEWORK Accelerate REQUIRED)
    target_link_libraries(CATS_farm PUBLIC ${ACCELERATE_FRAMEWORK})
  else()
    find_package(BLAS REQUIRED)
    target_link_libraries(CATS_farm PUBLIC ${BLAS_LIBRARIES} GSL::gslcblas)
  endif()
  target_link_libraries(CATS_farm PUBLIC ${ROOT_LIBRARIES} GSL::gsl OpenMP::OpenMP_CXX Threads::Threads)
  if(FARM_LIBRARY_OUTPUT_DIRECTORY)
    set_target_properties(CATS_farm PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${FARM_LIBRARY_OUTPUT_DIRECTORY}")
  endif()
else()
  find_library(EXISTING_CATS CATS REQUIRED PATHS ${CATS_PREFIX}/lib NO_DEFAULT_PATH)
  add_library(CATS_farm INTERFACE)
  target_include_directories(CATS_farm INTERFACE ${CATS_PREFIX}/include ${ROOT_INCLUDE_DIRS})
  target_link_libraries(CATS_farm INTERFACE ${EXISTING_CATS} ${ROOT_LIBRARIES} Threads::Threads)
endif()
add_executable(fit_CATS3D_Spherical ../fit/fit_CATS3D_Spherical.cpp)
target_compile_definitions(fit_CATS3D_Spherical PRIVATE CATS_REPOSITORY_ROOT="${DLM_ROOT}")
target_link_libraries(fit_CATS3D_Spherical PRIVATE CATS_farm)
