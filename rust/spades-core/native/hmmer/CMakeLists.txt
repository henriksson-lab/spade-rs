cmake_minimum_required(VERSION 3.18)
project(spades_rust_hmmer C)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib")
set(CMAKE_ARCHIVE_OUTPUT_DIRECTORY_RELEASE "${CMAKE_BINARY_DIR}/lib")
add_subdirectory("${SPADES_VENDOR_DIR}/easel" easel)
add_subdirectory("${SPADES_VENDOR_DIR}/hmmer" hmmer)

if (WIN32)
    target_include_directories(easel PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../windows")
    target_compile_options(easel PRIVATE "-std=gnu17")
    target_compile_options(hmmer PRIVATE
        "-std=gnu17" "-include" "${CMAKE_CURRENT_SOURCE_DIR}/../windows/hmmer_time.h")
    set_source_files_properties("${SPADES_VENDOR_DIR}/easel/esl_buffer.c"
        TARGET_DIRECTORY easel PROPERTIES COMPILE_OPTIONS
        "-include;${CMAKE_CURRENT_SOURCE_DIR}/../windows/sys/mman.h")
    # SPAdes does not use HMMER's network daemon.
    get_target_property(hmmer_sources hmmer SOURCES)
    list(FILTER hmmer_sources EXCLUDE REGEX "/(hmmd(mstr|wrkr|utils)|hmmpgmd2msa)\\.c$")
    set_property(TARGET hmmer PROPERTY SOURCES "${hmmer_sources}")

    function(replace_windows_source target source contents)
        set(original "${SPADES_VENDOR_DIR}/${target}/${source}")
        set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${original}")
        set(generated "${CMAKE_CURRENT_BINARY_DIR}/windows/${target}/${source}")
        if (EXISTS "${generated}")
            file(READ "${generated}" previous)
        endif()
        if (NOT "${previous}" STREQUAL "${contents}")
            file(WRITE "${generated}" "${contents}")
        endif()
        get_filename_component(source_dir "${original}" DIRECTORY)
        set_source_files_properties("${generated}" TARGET_DIRECTORY ${target}
            PROPERTIES INCLUDE_DIRECTORIES "${source_dir}")
        get_target_property(sources ${target} SOURCES)
        list(FIND sources "${source}" index)
        if (index LESS 0)
            message(FATAL_ERROR "Missing vendored source ${target}/${source}")
        endif()
        list(REMOVE_AT sources ${index})
        list(INSERT sources ${index} "${generated}")
        set_property(TARGET ${target} PROPERTY SOURCES "${sources}")
    endfunction()

    # Windows is LLP64. Keep full addresses in the SIMD alignment casts.
    foreach(source src/impl_sse/p7_omx.c src/impl_sse/p7_oprofile.c src/fm_sse.c src/fm_general.c)
        get_target_property(sources hmmer SOURCES)
        if (source IN_LIST sources)
            file(READ "${SPADES_VENDOR_DIR}/hmmer/${source}" original)
            string(REPLACE "(unsigned long int)" "(uintptr_t)" contents "${original}")
            replace_windows_source(hmmer "${source}" "${contents}")
        endif()
    endforeach()

    file(READ "${SPADES_VENDOR_DIR}/easel/easel.c" original)
    string(FIND "${original}" "\nint\nesl_tmpfile(" start)
    string(FIND "${original}" "\n/* Function:  esl_tmpfile_named()" end)
    if (start LESS 0 OR end LESS start)
        message(FATAL_ERROR "Could not locate the vendored Easel temporary file implementation")
    endif()
    string(SUBSTRING "${original}" 0 ${start} prefix)
    string(SUBSTRING "${original}" ${end} -1 suffix)
    replace_windows_source(easel easel.c "${prefix}\n#include \"esl_tmpfile.inc\"\n${suffix}")
endif()

# Retain the vendored implementations behind a scoped dispatch for PathRacer.
set_property(SOURCE "${SPADES_VENDOR_DIR}/hmmer/src/logsum.c"
    TARGET_DIRECTORY hmmer APPEND PROPERTY COMPILE_DEFINITIONS
    p7_FLogsum=spades_vendor_flogsum
    p7_FLogsumInit=spades_vendor_flogsum_init)
find_package(Threads REQUIRED)
target_sources(hmmer PRIVATE pathracer_logsum.c)
target_compile_features(hmmer PRIVATE c_std_11)
target_link_libraries(hmmer Threads::Threads)

add_library(spades_hmmer_bridge STATIC bridge.c)
target_link_libraries(spades_hmmer_bridge PRIVATE hmmer)
