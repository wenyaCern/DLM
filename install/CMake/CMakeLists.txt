cmake_minimum_required(VERSION 3.16)
project(CATS3 LANGUAGES CXX)

get_filename_component(DLM_REPO_DEFAULT "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
set(DLM_REPO "${DLM_REPO_DEFAULT}" CACHE PATH "DLM source tree")
set(CATS_INSTALL "${DLM_REPO}/install" CACHE PATH "CATS installation prefix")
set(GSL_INCLUDE "/usr/local/opt/gsl/include")
set(GSL_LIB "/usr/local/opt/gsl/lib")
set(ROOT_PATH "/usr/local")
set(OMP_INCLUDE "/usr/local/opt/libomp/include")
set(OMP_LIB "/usr/local/opt/libomp/lib")

include_directories(/usr/local/opt/gsl/include /usr/local/opt/gsl/include/gsl)
include_directories(${DLM_REPO}/CATS)
include_directories(${DLM_REPO}/CATS_Extentions)
include_directories(${DLM_REPO}/DLM_CppTools)
include_directories(${DLM_REPO}/DLM_MathTools)
include_directories(${DLM_REPO}/DLM_RootTools)
include_directories(${OMP_INCLUDE})

add_library(CATS SHARED
  ${DLM_REPO}/CATS/CATS.cpp
  ${DLM_REPO}/CATS/CATS3D.cpp
  ${DLM_REPO}/CATS/CATS3D_Spherical.cpp
  ${DLM_REPO}/CATS/CATS3D_SphericalKernel.cpp
  ${DLM_REPO}/CATS/CATStools.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_Ck.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_ResponseMatrix.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_CkDecomp.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_Source.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_StefanoPotentials.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_Potentials.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_CkModels.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_CkDecomposition.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_Fitters.cpp
  ${DLM_REPO}/CATS_Extentions/DLM_WfModel.cpp
  ${DLM_REPO}/DLM_CppTools/DLM_CppTools.cpp
  ${DLM_REPO}/DLM_MathTools/DLM_Integration.cpp
  ${DLM_REPO}/DLM_MathTools/DLM_Random.cpp
  ${DLM_REPO}/DLM_MathTools/DLM_Bessel.cpp
  ${DLM_REPO}/DLM_MathTools/DLM_MathFunctions.cpp
  ${DLM_REPO}/DLM_MathTools/DLM_Fit.cpp
  ${DLM_REPO}/DLM_MathTools/DLM_RootFinder.cpp
  ${DLM_REPO}/DLM_MathTools/DLM_Unfold.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_CRAB_PM.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_SubPads.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_DrawingTools.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_FSI_Wrapper.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_HistoAnalysis.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_RootWrapper.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_MultiFit.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_DecayMatrix.cpp
  ${DLM_REPO}/DLM_RootTools/DLM_RootFit.cpp
)

target_compile_features(CATS PRIVATE cxx_std_17)
if(APPLE)
  find_library(CATS_ACCELERATE Accelerate REQUIRED)
  target_link_libraries(CATS PRIVATE ${CATS_ACCELERATE})
endif()
target_compile_options(CATS PRIVATE -O2 -Wno-vla-cxx-extension)
target_compile_options(CATS PRIVATE -Xpreprocessor -fopenmp)
target_link_directories(CATS PRIVATE ${OMP_LIB} ${GSL_LIB})
target_link_libraries(CATS PRIVATE gsl gslcblas omp)

# ===== ROOT (from root-config) =====
execute_process(
  COMMAND bash -c "source ${ROOT_PATH}/bin/thisroot.sh >/dev/null && root-config --cflags"
  OUTPUT_VARIABLE ROOT_CXXFLAGS_RAW
)
string(STRIP "${ROOT_CXXFLAGS_RAW}" ROOT_CXXFLAGS_RAW)
separate_arguments(ROOT_CXXFLAGS NATIVE_COMMAND "${ROOT_CXXFLAGS_RAW}")
target_compile_options(CATS PRIVATE ${ROOT_CXXFLAGS})
execute_process(
  COMMAND bash -c "source ${ROOT_PATH}/bin/thisroot.sh >/dev/null && root-config --libs"
  OUTPUT_VARIABLE ROOT_LIBS_RAW
)
string(STRIP "${ROOT_LIBS_RAW}" ROOT_LIBS_RAW)
separate_arguments(ROOT_LIBS NATIVE_COMMAND "${ROOT_LIBS_RAW}")
target_link_libraries(CATS PRIVATE ${ROOT_LIBS})

set_target_properties(CATS PROPERTIES
  ARCHIVE_OUTPUT_DIRECTORY "${CATS_INSTALL}/lib"
  LIBRARY_OUTPUT_DIRECTORY "${CATS_INSTALL}/lib"
  RUNTIME_OUTPUT_DIRECTORY "${CATS_INSTALL}/bin"
)

install(FILES ${DLM_REPO}/CATS/CATS.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS/CATS3D.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS/CATS3D_Spherical.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS/CATStools.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS/CATSconstants.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_Ck.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_ResponseMatrix.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_CkDecomp.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_Source.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_StefanoPotentials.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_Potentials.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_CkModels.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_CkDecomposition.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_Fitters.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/CATS_Extentions/DLM_WfModel.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_CppTools/DLM_CppTools.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_CppTools/DLM_Sort.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_Histo.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_Integration.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_Random.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_Bessel.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_MathFunctions.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_Fit.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_RootFinder.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_MathTools/DLM_Unfold.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_CRAB_PM.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_SubPads.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_DrawingTools.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_FSI_Wrapper.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_HistoAnalysis.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_RootWrapper.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_MultiFit.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_DecayMatrix.h DESTINATION ${CATS_INSTALL}/include)
install(FILES ${DLM_REPO}/DLM_RootTools/DLM_RootFit.h DESTINATION ${CATS_INSTALL}/include)
install(PROGRAMS ${DLM_REPO}/bin/cats-config DESTINATION ${CATS_INSTALL}/bin)
