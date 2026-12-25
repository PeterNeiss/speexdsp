# The resampler in fixed point, with the C kernels and with libq's. GCC 16.
cmake_minimum_required(VERSION 3.30)
project(speexdsp_libq C CXX)

include(FetchContent)
FetchContent_Declare(
    libq
    GIT_REPOSITORY https://github.com/PeterNeiss/libq.git
    GIT_TAG 3b77b12172943417bb89836c8271c8efdb0adda2 # after 0.15.0
)
FetchContent_MakeAvailable(libq)

set(root ${CMAKE_CURRENT_SOURCE_DIR}/..)
foreach(variant c libq)
    add_library(resample_${variant} OBJECT ${root}/libspeexdsp/resample.c)
    target_include_directories(resample_${variant} PRIVATE ${root}/include/speex ${root}/libspeexdsp)
    target_compile_definitions(resample_${variant} PRIVATE OUTSIDE_SPEEX FIXED_POINT RANDOM_PREFIX=${variant})
    target_compile_options(resample_${variant} PRIVATE -mavx2)
endforeach()
target_compile_definitions(resample_libq PRIVATE USE_LIBQ)
add_library(kernels OBJECT ${root}/libspeexdsp/resample_libq.cpp)
target_compile_options(kernels PRIVATE -mavx2)
target_link_libraries(kernels PRIVATE libq::libq)

add_executable(compare compare.c)
target_link_libraries(compare PRIVATE resample_c resample_libq kernels m)
set_target_properties(compare PROPERTIES LINKER_LANGUAGE CXX)

add_executable(coefficients coefficients.c)
target_include_directories(coefficients PRIVATE ${root}/include/speex ${root}/libspeexdsp)
target_link_libraries(coefficients PRIVATE m)

enable_testing()
add_test(NAME coefficients COMMAND coefficients)
add_test(NAME compare COMMAND compare)
