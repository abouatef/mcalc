# The two programs built on the library.

# matcalc: command-line matrix calculator (no dependencies).
add_library(matcalc_core STATIC matcalc/interpreter.cpp matcalc/lineedit.cpp)
target_include_directories(matcalc_core PUBLIC matcalc)
target_link_libraries(matcalc_core PUBLIC mcalc::mcalc PRIVATE mcalc_dev_options)
add_executable(matcalc matcalc/main.cpp)
target_link_libraries(matcalc PRIVATE matcalc_core mcalc_dev_options)
install(TARGETS matcalc)

# curvefit: polynomial fitting from the command line (no dependencies).
add_executable(curvefit curvefit/main.cpp)
target_include_directories(curvefit PRIVATE curvefit)
target_link_libraries(curvefit PRIVATE mcalc::mcalc mcalc_dev_options)
install(TARGETS curvefit)

if(MCALC_BUILD_TESTS)
  add_executable(apps_tests matcalc/test_interpreter.cpp matcalc/test_lineedit.cpp curvefit/test_curvefit.cpp
    ${PROJECT_SOURCE_DIR}/tests/test_main.cpp)
  target_include_directories(apps_tests PRIVATE ${PROJECT_SOURCE_DIR}/tests curvefit)
  target_link_libraries(apps_tests PRIVATE matcalc_core mcalc_dev_options)
  add_test(NAME apps_tests COMMAND apps_tests)
  # The programs themselves, end to end.
  add_test(NAME matcalc_script COMMAND matcalc -e "x = [5 7; 9 4] \\ [6; 9]")
  set_tests_properties(matcalc_script PROPERTIES PASS_REGULAR_EXPRESSION "0\\.90698")
  add_test(NAME curvefit_file COMMAND curvefit -d 1 ${CMAKE_CURRENT_SOURCE_DIR}/curvefit/example.csv)
  set_tests_properties(curvefit_file PROPERTIES PASS_REGULAR_EXPRESSION "y = 1\\.98x \\+ 1\\.04")
  # Symmetric points: degree 3 is really degree 2, said in a note, and no stray root near 1e16.
  add_test(NAME curvefit_lower_degree COMMAND curvefit -d 3 ${CMAKE_CURRENT_SOURCE_DIR}/curvefit/symmetric.csv)
  set_tests_properties(curvefit_lower_degree PROPERTIES
    PASS_REGULAR_EXPRESSION "same as degree 2.*crosses y = 0 at x = -4\\.15578 5\\.46828\n"
    FAIL_REGULAR_EXPRESSION "e\\+1")
endif()

# curvefit-gui: the window. Off by default because it downloads Dear ImGui, ImPlot and (if GLFW
# is not installed) GLFW at configure time. On Debian/Ubuntu: sudo apt install libglfw3-dev
option(MCALC_BUILD_GUI "Build curvefit-gui (downloads Dear ImGui and ImPlot)" OFF)
if(MCALC_BUILD_GUI)
  include(FetchContent)
  FetchContent_Declare(imgui
    URL https://github.com/ocornut/imgui/archive/refs/tags/v1.93.1.tar.gz
    URL_HASH SHA256=ab054563b427b32d3096a1bd975813d355aaabecfeb537f13cfda9d1dedfe2af
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
  FetchContent_Declare(implot
    URL https://github.com/epezent/implot/archive/refs/tags/v1.1.tar.gz
    URL_HASH SHA256=f13e1e111db2df1687e1568644429c2184eb5115867dc76bb0a8bd17a2e72ae8
    DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
  FetchContent_MakeAvailable(imgui implot)

  find_package(glfw3 3.3 CONFIG QUIET)
  if(NOT glfw3_FOUND)
    message(STATUS "GLFW not installed: downloading and building it")
    set(GLFW_BUILD_DOCS OFF CACHE BOOL "" FORCE)
    set(GLFW_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    set(GLFW_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(GLFW_INSTALL OFF CACHE BOOL "" FORCE)
    FetchContent_Declare(glfw
      URL https://github.com/glfw/glfw/archive/refs/tags/3.4.tar.gz
      URL_HASH SHA256=c038d34200234d071fae9345bc455e4a8f2f544ab60150765d7704e08f3dac01
      DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    FetchContent_MakeAvailable(glfw)
  endif()
  find_package(OpenGL REQUIRED)

  add_library(imgui_gui STATIC
    ${imgui_SOURCE_DIR}/imgui.cpp ${imgui_SOURCE_DIR}/imgui_draw.cpp ${imgui_SOURCE_DIR}/imgui_tables.cpp
    ${imgui_SOURCE_DIR}/imgui_widgets.cpp
    ${imgui_SOURCE_DIR}/backends/imgui_impl_glfw.cpp ${imgui_SOURCE_DIR}/backends/imgui_impl_opengl3.cpp
    ${implot_SOURCE_DIR}/implot.cpp ${implot_SOURCE_DIR}/implot_items.cpp)
  target_include_directories(imgui_gui PUBLIC ${imgui_SOURCE_DIR} ${imgui_SOURCE_DIR}/backends ${implot_SOURCE_DIR})
  target_compile_definitions(imgui_gui PUBLIC IMGUI_DISABLE_OBSOLETE_FUNCTIONS IMPLOT_DISABLE_OBSOLETE_FUNCTIONS)
  target_compile_features(imgui_gui PUBLIC cxx_std_17)
  target_link_libraries(imgui_gui PUBLIC glfw OpenGL::GL)

  add_executable(curvefit-gui WIN32 curvefit/gui.cpp)
  target_include_directories(curvefit-gui PRIVATE curvefit)
  target_link_libraries(curvefit-gui PRIVATE imgui_gui mcalc::mcalc mcalc_dev_options)
  if(WIN32)
    set_target_properties(curvefit-gui PROPERTIES LINK_FLAGS "/ENTRY:mainCRTStartup")
  endif()
  install(TARGETS curvefit-gui)
endif()
